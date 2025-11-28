
library(tidyverse)
library(ggdendro)
library(viridis)
library(pheatmap)
library(RColorBrewer)

setwd("/Users/hanbo/Desktop/Cornell_Assessment/RA_AlphaFold_Application")

## Plot 1
ani_distance <- read.csv("biological_check_082525/ani_cluster_196/distances.csv")
hdb_result <- read.csv("complete_alphafold_pipeline/result_5_0_5_20250908_cluster_summary.csv")
load("complete_alphafold_pipeline/combined_data_updated.Rdata")
load("complete_alphafold_pipeline/presence_absence_matrix_new.Rdata")

# If you see "maximum 50000px" warnings when saving very large figures:
options(ragg.max_dim = 100000)

# 1) Build a symmetric distance matrix (rows/cols = sample IDs)
#    Normalize IDs: remove .fna suffix; convert dots to hyphens for consistency.
clean_ids <- function(x) {
  x %>%
    str_replace("\\.fna$", "") %>%
    str_replace_all("\\.", "-")
}

# Row IDs from 'query'
row_ids <- clean_ids(ani_distance$query)

# Column IDs (skip the 'query' column)
col_ids_raw <- colnames(ani_distance)[-1]
col_ids     <- clean_ids(col_ids_raw)

# Extract numeric matrix and set dimnames
mat <- as.matrix(ani_distance[ , -1, drop = FALSE])
mode(mat) <- "numeric"
rownames(mat) <- row_ids
colnames(mat) <- col_ids

# Ensure matrix is square and ordered the same (some tools emit columns with dots)
# Keep only intersecting IDs and reindex to identical order for rows & cols
ids <- intersect(rownames(mat), colnames(mat))
mat <- mat[ids, ids, drop = FALSE]

# Enforce symmetry (average with transpose) and zero diagonal for safety
mat <- (mat + t(mat)) / 2
diag(mat) <- 0

# 2) Average-linkage clustering (UPGMA) on the ANI distances
dist_obj <- as.dist(mat)                 # (ANI distance: 0 = identical, 1 = distant)
hc       <- hclust(dist_obj, method = "average")

# Use dendrogram order to reorder matrix (rows & cols identically)
ord <- hc$order
mat_ord <- mat[ord, ord]

ord <- hc$order
leaf_ids <- rownames(mat)[ord]

# 2) Write CSV in the same format as before
leaf_df <- tibble(
  position  = seq_along(leaf_ids),
  sample_id = leaf_ids
)

# choose your output path/name to match previous convention
# e.g., "leaf_orders/cluster_39_leaf_order.csv"
out_csv <- "biological_check_082525/leaf_orders/cluster_196_leaf_order.csv"
readr::write_csv(leaf_df, out_csv)

# number of leaves
n_leaves <- length(hc$order)

gg_dend <- ggdendrogram(hc, rotate = TRUE, size = 0.3, theme_dendro = FALSE)

p_dend <- gg_dend +
  labs(x = NULL, y = "Height (1 − ANI)") +
  scale_x_continuous(
    breaks = 1:n_leaves,
    labels = 1:n_leaves,
    expand = expansion(mult = c(0.01, 0.02))
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(size = 8),
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank(),
    axis.ticks.x= element_line()
  )

p_dend


ggsave("complete_alphafold_pipeline/ani_dendrogram_196.png", p_dend, width = 3, height = 8, dpi = 1200)









generate_pim_heatmap <- function(
    superfamily = "0252050_49",
    aas = NULL,                 # desired fixed order; disables clustering if provided
    search_dir = ".",
    outdir = ".",
    nbin = 100L,
    base_width = 8000,
    base_height = 8000,
    base_res = 800,
    save_order = TRUE,
    save_matrix = TRUE,         # <<< NEW
    matrix_path = NULL          # <<< NEW (optional custom path)
) {
  stopifnot(is.character(superfamily), length(superfamily) == 1)
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  
  # --- locate and load RData ---
  pats <- c(
    file.path(search_dir, paste0("*", superfamily, "*.RData")),
    file.path(search_dir, paste0(superfamily, ".RData"))
  )
  cand <- unique(unlist(lapply(pats, Sys.glob)))
  if (length(cand) == 0) stop("No .RData found for superfamily pattern: ", superfamily)
  if (length(cand) > 1)  message("Multiple matches; using first: ", cand[1])
  rdata_path <- cand[1]
  load(rdata_path)  # must define pim_raw
  if (!exists("pim_raw")) stop("Loaded file does not contain `pim_raw`.")
  
  # --- matrix + labels ---
  labs_raw <- sub("^\\s*\\d+:\\s+", "", pim_raw$V2)
  labs     <- sub("^MGV[-\\.]?GENOME[-\\.]?", "", labs_raw)
  
  mat <- pim_raw |>
    dplyr::select(c(-V1, -V2)) |>
    as.matrix()
  mode(mat) <- "numeric"
  rownames(mat) <- labs
  colnames(mat) <- labs
  
  nr <- nrow(mat); nc <- ncol(mat)
  cw <- max(6, floor(280 / nc))
  ch <- max(6, floor(280 / nr))
  
  # --- fixed 0..100 legend ---
  brks <- seq(0, 100, length.out = nbin + 1)
  cols <- colorRampPalette(c("#313695", "#74add1", "#fdae61", "#d73027"))(nbin)
  
  # --- enforce order if provided ---
  cluster_rows <- TRUE
  cluster_cols <- TRUE
  if (!is.null(aas)) {
    aas <- unique(as.character(aas))
    present <- intersect(aas, rownames(mat))
    missing <- setdiff(aas, rownames(mat))
    if (length(missing) > 0) {
      warning("IDs in `aas` not found and skipped: ", paste(missing, collapse = ", "))
    }
    if (length(present) == 0) stop("None of the provided `aas` are present.")
    mat <- mat[present, present, drop = FALSE]
    nr <- nrow(mat); nc <- ncol(mat)
    cw <- max(6, floor(280 / nc))
    ch <- max(6, floor(280 / nr))
    cluster_rows <- FALSE
    cluster_cols <- FALSE
  }
  
  # --- output names ---
  sf_tag <- gsub("[^A-Za-z0-9._-]", "_", superfamily)
  outfile_img        <- file.path(outdir, paste0("pim_heatmap_", sf_tag, ".png"))
  outfile_order_tsv  <- file.path(outdir, paste0("pim_heatmap_", sf_tag, "_order.tsv"))
  outfile_matrix_tsv <- if (is.null(matrix_path)) file.path(outdir, paste0("pim_heatmap_", sf_tag, "_matrix.tsv")) else matrix_path
  
  # --- draw & save ---
  png(outfile_img, width = base_width, height = base_height, res = base_res, bg = "white")
  ph <- pheatmap::pheatmap(
    mat,
    color          = cols,
    breaks         = brks,
    cluster_rows   = cluster_rows,
    cluster_cols   = cluster_cols,
    cellwidth      = cw,
    cellheight     = ch,
    fontsize       = 6,
    fontsize_row   = 5,
    fontsize_col   = 5,
    angle_col      = 45,
    treeheight_row = 10,
    treeheight_col = 10,
    border_color   = NA,
    legend         = TRUE,
    legend_breaks  = c(0, 25, 50, 75, 100),
    legend_labels  = c("0", "25", "50", "75", "100")
  )
  dev.off()
  message("Saved heatmap: ", outfile_img)
  
  # --- extract final order (rows & cols) actually used in the plot ---
  if (cluster_rows && !is.null(ph$tree_row)) {
    row_order <- rownames(mat)[ph$tree_row$order]
  } else {
    row_order <- rownames(mat)
  }
  if (cluster_cols && !is.null(ph$tree_col)) {
    col_order <- colnames(mat)[ph$tree_col$order]
  } else {
    col_order <- colnames(mat)
  }
  
  # --- reorder the matrix exactly as rendered and save it ---
  if (save_matrix) {
    mat_final <- mat[row_order, col_order, drop = FALSE]
    readr::write_tsv(tibble::as_tibble(mat_final, rownames = "id"), outfile_matrix_tsv)
    message("Saved matrix TSV: ", outfile_matrix_tsv)
  }
  
  # --- save order to files ---
  if (save_order) {
    order_df <- rbind(
      data.frame(axis = "row", position = seq_along(row_order), id = row_order,  stringsAsFactors = FALSE),
      data.frame(axis = "col", position = seq_along(col_order), id = col_order, stringsAsFactors = FALSE)
    )
    utils::write.table(order_df, file = outfile_order_tsv, sep = "\t",
                       quote = FALSE, row.names = FALSE)
    message("Saved order TSV: ", outfile_order_tsv)
  }
  
  invisible(list(
    pheatmap_object = ph,
    image = outfile_img,
    order_tsv = if (save_order) outfile_order_tsv else NULL,
    matrix_tsv = if (save_matrix) outfile_matrix_tsv else NULL,
    row_order = row_order,
    col_order = col_order
  ))
}
generate_pim_heatmap("0379549_221")
generate_pim_heatmap("0252050_49")
generate_pim_heatmap("0369602_75")







make_jaccard_heatmap <- function(cid = 39,
                                 pa = presence_absence_matrix,
                                 leaf_dir = "biological_check_082525/leaf_orders",
                                 out_dir  = "biological_check_082525/jaccard_heatmaps") {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  
  # 1) genomes in this HDBSCAN cluster
  genomes <- hdb_result %>%
    filter(cluster == cid) %>%
    pull(AllSampleIDs) %>%
    str_split(",\\s*") %>%
    unlist()
  
  ids <- intersect(genomes, rownames(pa))

  # 2) subset & binarize; keep columns (superfamilies) present ≥1
  submat <- pa[ids, , drop = FALSE]
  submat <- submat[, colSums(submat) > 0, drop = FALSE]
  bin    <- (submat > 0) * 1L
  
  # 3) Jaccard (pairwise) using fast matrix ops
  inter <- tcrossprod(bin)                 # |A∩B|
  n1    <- rowSums(bin)
  uni   <- outer(n1, n1, "+") - inter     # |A∪B|
  jm    <- inter / uni
  diag(jm) <- 1
  jm[!is.finite(jm)] <- 0
  
  order_csv <- file.path(leaf_dir, paste0("cluster_", cid, "_leaf_order.csv"))
  if (file.exists(order_csv)) {
    ord <- readr::read_csv(order_csv, show_col_types = FALSE) |>
      arrange(position) |>
      pull(sample_id)
    ord <- ord[ord %in% rownames(jm)]                            # reverse the genome order
    if (length(ord) >= 2) {
      jm <- jm[ord, ord, drop = FALSE]
    }
  }
  
  # cache the display order to use as factor levels
  row_lvls <- rownames(jm)
  col_lvls <- colnames(jm)   # same as row_lvls for a symmetric matrix
  
  # 5) long form with factors that preserve order
  heat <- as.data.frame(jm) |>
    tibble::rownames_to_column("g1") |>
    tidyr::pivot_longer(-g1, names_to = "g2", values_to = "jaccard") |>
    dplyr::mutate(
      g1 = factor(g1, levels = row_lvls, ordered = TRUE),
      g2 = factor(g2, levels = col_lvls, ordered = TRUE)
    )
  
  # 6) plot
  p <- ggplot(heat, aes(x = g2, y = g1, fill = jaccard)) +
    geom_tile() +
    scale_fill_gradientn(
      colours = c("white", "#fdae61", "#d73027"),
      limits  = c(0, 1),
      name    = "Jaccard"
    ) +
    scale_x_discrete(drop = FALSE) +   # keep all columns in order
    scale_y_discrete(drop = FALSE) +   # keep all rows in order
    coord_fixed() +
    labs(
      x = NULL, y = NULL
    ) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "bottom",
      legend.direction = "horizontal",
      axis.text.y       = element_blank(),
      axis.ticks.y      = element_blank(),
      axis.text.x       = element_blank(),
      panel.grid  = element_blank(),
      plot.title  = element_text(hjust = 0.5, face = "bold")
    )
  # 7) save
  outfile <- file.path(out_dir, paste0("cluster_", cid, "_jaccard_heatmap.png"))
  ggsave(outfile, p, width = 20, height = 20, dpi = 800, bg = "white")
  message("✅ Saved: ", outfile)
  
  invisible(list(matrix = jm, plot = p))
}

# Run for the clusters you want (uses their leaf-order CSVs if present)
make_jaccard_heatmap(cid = 196)







# =========================
# Inputs & basic prep
# =========================
contig_info <- read_tsv("mgv_contig_info.tsv", show_col_types = FALSE)

# hdb_result, combined_data_updated are assumed to exist.
# If you want to enforce, uncomment:
# stopifnot(exists("hdb_result"), exists("combined_data_updated"))

# Keep valid clusters; expand member IDs
hdb_long <- hdb_result %>%
  dplyr::filter(cluster >= 0) %>%                     # only clusters with ValidityScore ≥ 0
  dplyr::select(cluster, AllSampleIDs, Size) %>%     
  mutate(AllSampleIDs = str_split(AllSampleIDs, ",\\s*")) %>%  
  unnest(AllSampleIDs) %>%                            # one row per genome
  dplyr::rename(genome_id = AllSampleIDs)

# Join ICTV taxonomy
hdb_tax <- hdb_long %>%
  left_join(contig_info, by = c("genome_id" = "contig_id")) %>%
  mutate(
    Order  = ifelse(is.na(ictv_order)  | ictv_order  == "NULL", "Unspecified Order", ictv_order),
    Family = case_when(
      is.na(ictv_family) | ictv_family == "NULL" ~ paste0(Order, "-Unspecified Family"),
      TRUE                                       ~ ictv_family
    ),
    Genus  = case_when(
      is.na(ictv_genus)  | ictv_genus  == "NULL" ~ paste0(Family, "-Unspecified Genus"),
      TRUE                                       ~ ictv_genus
    )
  )

# ---------- Pick the cluster (39 in your example) ----------
best_cluster_id <- 196
best <- hdb_result %>% filter(cluster == best_cluster_id) 
message("Best cluster: ", best_cluster_id,
        " (size=", best$Size, ", validity=", round(best$ValidityScore, 3), ")")

# Get its member genome IDs
members <- str_split(best$AllSampleIDs, ",\\s*")[[1]]

# Filter contig_info to just this cluster’s members and rebuild taxonomy columns
df <- contig_info %>%
  filter(contig_id %in% members) %>%
  mutate(
    Order  = ifelse(is.na(ictv_order)  | ictv_order  == "NULL", "Unspecified Order", ictv_order),
    Family = case_when(
      is.na(ictv_family) | ictv_family == "NULL" ~ paste0(Order, "-Unspecified Family"),
      TRUE                                       ~ ictv_family
    ),
    Genus  = case_when(
      is.na(ictv_genus)  | ictv_genus  == "NULL" ~ paste0(Family, "-Unspecified Genus"),
      TRUE                                       ~ ictv_genus
    )
  )

# =========================
# Heatmap-style taxonomy strip
# =========================
# Use CSV-defined row order:

cid <- best_cluster_id  # or set cid <- 39 explicitly

order_csv <- file.path(
  "biological_check_082525/leaf_orders",
  paste0("cluster_", cid, "_leaf_order.csv")
)

ord_df <- readr::read_csv(order_csv, show_col_types = FALSE)

# Build the order vector from CSV (unique, ordered by 'position')
ord_vec <- ord_df %>%
  arrange(position) %>%
  distinct(sample_id, .keep_all = TRUE) %>%
  pull(sample_id)

# Keep only contigs that exist in df; append any df-only contigs at the end
present  <- intersect(ord_vec, df$contig_id)
missing  <- setdiff(df$contig_id, ord_vec)
row_order <- c(present, sort(missing))  # <- final y-axis order

# If you want a warning when some CSV IDs aren’t in df:
extra_in_csv <- setdiff(ord_vec, df$contig_id)
if (length(extra_in_csv) > 0) {
  message("Note: ", length(extra_in_csv),
          " IDs from order CSV not found in this cluster and were ignored.")
}

# ---- Apply to your heatmap code ----
df_long <- df %>%
  select(contig_id, Order, Family, Genus) %>%
  tidyr::pivot_longer(cols = c(Order, Family, Genus),
                      names_to = "level", values_to = "value") %>%
  mutate(
    level     = factor(level, levels = c("Order", "Family", "Genus")),
    contig_id = factor(contig_id, levels = row_order)
  )

# Build plot with separate palettes per level to match your tree
p_heat <- ggplot() +
  # ----- Order layer (Set3) -----
geom_tile(
  data = df_long %>% filter(level == "Order"),
  aes(x = level, y = contig_id, fill = value),
  color = NA, width = 0.95, height = 0.95
) +
  scale_fill_brewer(name = "ICTV Order", palette = "Set3") +
  ggnewscale::new_scale_fill() +
  
  # ----- Family layer (Set1) -----
geom_tile(
  data = df_long %>% filter(level == "Family"),
  aes(x = level, y = contig_id, fill = value),
  color = NA, width = 0.95, height = 0.95
) +
  scale_fill_brewer(name = "ICTV Family", palette = "Set1") +
  ggnewscale::new_scale_fill() +
  
  # ----- Genus layer (Set2) -----
geom_tile( data = df_long %>% filter(level == "Genus"), aes(x = level, y = contig_id, fill = value), color = NA, width = 0.95, height = 0.95 ) + scale_fill_brewer(name = "ICTV Genus", palette = "Set2") + scale_x_discrete(position = "top") + labs( x = NULL, y = NULL) + theme_minimal(base_size = 12) + theme( axis.text.x = element_text(face = "bold"), axis.text.y = element_text(size = 8), panel.grid = element_blank(), legend.background = element_rect(fill = "white", color = "grey80"), legend.key.size = unit(0.4, "cm"), legend.box = "vertical", plot.title = element_text(hjust = 0.5, face = "bold"), plot.margin = margin(10, 10, 10, 10) )

# Print to device
print(p_heat)

# =========================
# Save compact figure with dynamic height (so labels fit)
# =========================
# Height heuristic: ~0.18 inches per genome + 1.5 inches for title/legends
fig_h <- ggsave(
  filename = paste0("cluster_", best_cluster_id, "_taxonomy_heatmap.png"),
  plot     = p_heat,
  width    = 8,
  height   = 8,
  dpi      = 1200
)


