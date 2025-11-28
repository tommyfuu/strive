

library(tidyverse)
library(ggdendro)
library(viridis)
library(pheatmap)
library(RColorBrewer)
library(Biostrings)


setwd("/Users/hanbo/Desktop/Cornell_Assessment/RA_AlphaFold_Application/complete_alphafold_pipeline")

proteins <- readAAStringSet("ref_database.fasta")


load("combined_data_updated.RData")  

load("cluster_high_sf.Rdata")

hdb_result <- read.csv("result_5_0_5_20250908_cluster_summary.csv")


hdb_long <- hdb_result %>%
  filter(cluster >= 0) %>%                            
  mutate(genome_id = str_split(AllSampleIDs, ",\\s*")) %>%
  unnest(genome_id)

top10 <- cluster_high_sf

top10 <- top10 %>%
  mutate(
    superfamily = gsub("\\.", "-", superfamily)
  )


cluster_id   <- 103
superfam_rep <- "MGV-GENOME-0379549_221"


genomes_in_cluster <- hdb_long %>%
  filter(cluster == cluster_id) %>%
  pull(genome_id)


prot_ids <- combined_data_updated %>%
  filter(
    representative == superfam_rep,
    genome_id     %in% genomes_in_cluster
  ) 

prot_ids$subject_uniprot_id





# --- Inputs ---
in_tsv <- "complete_alphafold_pipeline/cluster406_sf0252050.tsv"  # <-- set to your OUT_TSV
# ------------------------------------------------------------

df <- readr::read_tsv(
  in_tsv,
  col_names = c("query","target","alntmscore","qtmscore","ttmscore","lddt","evalue","bits"),
  col_types = "ccdddddd"
)

# Keep only needed columns
df <- df %>% select(query, target, alntmscore, lddt)

# Normalize names (drop extensions if you want cleaner labels)
strip_ext <- function(x) sub("\\.(pdb|pdb\\.gz|cif|cif\\.gz)$", "", x, ignore.case = TRUE)
df <- df %>%
  mutate(query  = strip_ext(basename(query)),
         target = strip_ext(basename(target)))

# Ensure we have all unique IDs
ids <- sort(unique(c(df$query, df$target)))

# Make square matrices initialized with NA
TM_mat   <- matrix(NA_real_, nrow = length(ids), ncol = length(ids), dimnames = list(ids, ids))
LDDT_mat <- matrix(NA_real_, nrow = length(ids), ncol = length(ids), dimnames = list(ids, ids))

# Fill from edges
for (i in seq_len(nrow(df))) {
  q <- df$query[i]; t <- df$target[i]
  TM_mat[q, t]   <- df$alntmscore[i]
  LDDT_mat[q, t] <- df$lddt[i]
}

# Symmetrize (use max of q→t and t→q; diagonal := 1)
symmetrize_max <- function(M) {
  M_sym <- pmax(M, t(M), na.rm = TRUE)
  diag(M_sym) <- 1
  M_sym
}

TM_sym   <- symmetrize_max(TM_mat)
LDDT_sym <- symmetrize_max(LDDT_mat)

# Optionally replace remaining NA (unobserved pairs) with 0
TM_sym[is.na(TM_sym)]     <- 0
LDDT_sym[is.na(LDDT_sym)] <- 0







setwd("/Users/hanbo/Desktop/Cornell_Assessment/RA_AlphaFold_Application")

# ---------- User inputs ----------
foldseek_tsv <- "complete_alphafold_pipeline/cluster196_sf0369602.tsv"   # path to your Foldseek output (from easy-search/convertalis)
metric       <- "alntmscore"                 # choose: "alntmscore" or "lddt"
order <- read_tsv("complete_alphafold_pipeline/pim_heatmap_0369602_75_order.tsv")
order <- order[1:(nrow(order)/2),]
# ----------------------------------

# A) Load your order for query IDs
load("196__MGV-GENOME-0369602_75.RData")
labs_raw <- sub("^\\s*\\d+:\\s+", "", pim_raw$V2)
labs     <- sub("^MGV[-\\.]?GENOME[-\\.]?", "", labs_raw)


load("complete_alphafold_pipeline/combined_data_updated.RData")
hdb_result <- read.csv("complete_alphafold_pipeline/result_5_0_5_20250908_cluster_summary.csv")
hdb_long <- hdb_result %>% filter(cluster >= 0) %>%
  mutate(genome_id = str_split(AllSampleIDs, ",\\s*")) %>% unnest(genome_id)
cluster_id   <- 196
superfam_rep <- "MGV-GENOME-0369602_75"

genomes_in_cluster <- hdb_long %>%
  filter(cluster == cluster_id) %>%
  pull(genome_id)

prot_ids <- combined_data_updated %>%
  filter(representative == superfam_rep,
         genome_id %in% genomes_in_cluster) 

# Clean to match labels and structure file basenames
clean_genome <- function(x) sub("^MGV[-\\.]?GENOME[-\\.]?", "", x)
strip_ext <- function(x) sub("\\.(pdb|pdb\\.gz|cif|cif\\.gz|fa(sta)?|faa|fna|gz)$", "", x, ignore.case = TRUE)

map_q2s <- prot_ids %>%
  mutate(query_id   = clean_genome(query_id),
         struct_id  = strip_ext(basename(subject_uniprot_id))) %>%
  distinct(query_id, struct_id)

# C) Read Foldseek results and build structure–structure matrix
df <- read_tsv(
  foldseek_tsv,
  col_names = c("query","target","alntmscore","qtmscore","ttmscore","lddt","evalue","bits"),
  col_types = "ccdddddd"
) %>%
  mutate(query  = strip_ext(basename(query)),
         target = strip_ext(basename(target))) %>%
  select(query, target, all_of(metric))

s_ids <- sort(unique(c(df$query, df$target)))

S <- matrix(NA_real_, nrow = length(s_ids), ncol = length(s_ids),
            dimnames = list(s_ids, s_ids))

# fill S[query, target] with metric
S[cbind(match(df$query, s_ids), match(df$target, s_ids))] <- df[[metric]]
# symmetrize by max and set diagonal to 1
S <- pmax(S, t(S), na.rm = TRUE)

# D) Expand to query–query by mapping each query to its structure (duplicates by design)

# Ensure every lab has a mapped structure (if not, leave as NA → 0 after fill)
struct_of_q <- setNames(map_q2s$struct_id, map_q2s$query_id)
struct_idx  <- match(struct_of_q[labs], s_ids)   # vector aligned to labs

# Build expanded matrix by indexing S with the struct indices
Q <- matrix(NA_real_, nrow = length(labs), ncol = length(labs),
            dimnames = list(labs, labs))

# Vectorized expansion: S[idx_i, idx_j] for all i,j
Q[,] <- S[struct_idx, struct_idx]

Q_new <- Q[order$id, order$id]
# E) Save and plot
# write_tsv(as_tibble(Q_new, rownames = "id"),
#           paste0("pairwise_", metric, "_query_expanded.tsv"))

# Heatmap (compact)
nr <- nrow(Q_new); nc <- ncol(Q_new)
cw <- max(6, floor(280 / nc))
ch <- max(6, floor(280 / nr))

outfile_img <- "196__MGV-GENOME-0369602_75_foldseek_score.png"
png(outfile_img, width = 8000, height = 8000, res = 800)
pheatmap::pheatmap(
  Q_new,
  color  = colorRampPalette(c("#313695", "#74add1", "#fdae61", "#d73027"))(100),
  breaks = seq(0, 1, length.out = 101),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  legend = TRUE,
  cellwidth  = cw,
  cellheight = ch,
  fontsize       = 6,
  fontsize_row   = 5,
  fontsize_col   = 5,
  angle_col      = 45,
  treeheight_row = 10,
  treeheight_col = 10,
  border_color = NA
)
dev.off()






# deps: tidyverse, readr, pheatmap
make_foldseek_query_heatmap <- function(
    cluster_id,
    superfam_rep,                           # e.g. "MGV-GENOME-0369602_75"
    foldseek_tsv,                           # e.g. "complete_alphafold_pipeline/cluster196_sf0369602.tsv"
    order_tsv,                              # e.g. "complete_alphafold_pipeline/pim_heatmap_0369602_75_order.tsv"
    pim_rdata,                              # e.g. "196__MGV-GENOME-0369602_75.RData" (provides pim_raw)
    combined_rdata   = "complete_alphafold_pipeline/combined_data_updated.RData",
    hdb_csv          = "complete_alphafold_pipeline/result_5_0_5_20250908_cluster_summary.csv",
    metric           = c("alntmscore","lddt"),
    out_png          = NULL,                # default auto-names
    out_tsv          = NULL,                # set to write matrix
    img_width_px     = 8000,
    img_height_px    = 8000,
    img_res          = 800
) {
  metric <- match.arg(metric)
  
  cluster_id   = 406
  superfam_rep = "MGV-GENOME-0252050_49"
  foldseek_tsv = "complete_alphafold_pipeline/cluster406_sf0252050.tsv"
  order_tsv    = "complete_alphafold_pipeline/pim_heatmap_0252050_49_order.tsv"
  pim_rdata    = "406__MGV-GENOME-0252050_49.RData"
  metric       = "alntmscore"
  out_png      = "406__MGV-GENOME-0252050_49_foldseek_alntmscore.png"
  out_tsv      = "406__MGV-GENOME-0252050_49_foldseek_alntmscore.tsv"
  
  
  # --- A) Load order (first half)
  order <- read_tsv(order_tsv, show_col_types = FALSE)
  order <- order[1:(nrow(order)/2), , drop = FALSE]
  
  # --- B) Load PIM RData to get label order "labs"
  load(pim_rdata)  # must define pim_raw
  labs_raw <- sub("^\\s*\\d+:\\s+", "", pim_raw$V2)
  labs     <- sub("^MGV[-\\.]?GENOME[-\\.]?", "", labs_raw)
  
  # --- C) Cluster membership + map query -> structure
  load(combined_rdata)  # provides combined_data_updated
  hdb_result <- read.csv(hdb_csv)
  hdb_long <- hdb_result %>%
    dplyr::filter(cluster >= 0) %>%
    dplyr::mutate(genome_id = stringr::str_split(AllSampleIDs, ",\\s*")) %>%
    tidyr::unnest(genome_id)
  
  genomes_in_cluster <- hdb_long %>%
    dplyr::filter(cluster == cluster_id) %>%
    dplyr::pull(genome_id)
  
  prot_ids <- combined_data_updated %>%
    dplyr::filter(representative == superfam_rep,
                  genome_id %in% genomes_in_cluster)
  
  clean_genome <- function(x) sub("^MGV[-\\.]?GENOME[-\\.]?", "", x)
  strip_ext    <- function(x) sub("\\.(pdb|pdb\\.gz|cif|cif\\.gz|fa(sta)?|faa|fna|gz)$", "", x, ignore.case = TRUE)
  
  map_q2s <- prot_ids %>%
    dplyr::mutate(
      query_id  = clean_genome(query_id),
      struct_id = strip_ext(basename(subject_uniprot_id))
    ) %>%
    dplyr::distinct(query_id, struct_id)
  
  # --- D) Foldseek TSV -> structure-structure matrix S
  df <- read_tsv(
    foldseek_tsv,
    col_names = c("query","target","alntmscore","qtmscore","ttmscore","lddt","evalue","bits"),
    col_types = "ccdddddd",
    show_col_types = FALSE
  ) %>%
    dplyr::mutate(
      query  = strip_ext(basename(query)),
      target = strip_ext(basename(target))
    ) %>%
    dplyr::select(query, target, all_of(metric))
  
  s_ids <- sort(unique(c(df$query, df$target)))
  S <- matrix(NA_real_, nrow = length(s_ids), ncol = length(s_ids),
              dimnames = list(s_ids, s_ids))
  S[cbind(match(df$query, s_ids), match(df$target, s_ids))] <- df[[metric]]
  S <- pmax(S, t(S), na.rm = TRUE)
  diag(S) <- 1
  S[is.na(S)] <- 0
  
  # --- E) Expand to query–query by assigning each query its structure
  struct_of_q <- setNames(map_q2s$struct_id, map_q2s$query_id)
  struct_idx  <- match(struct_of_q[labs], s_ids)  # vector aligned to labs
  
  Q <- matrix(NA_real_, nrow = length(labs), ncol = length(labs),
              dimnames = list(labs, labs))
  Q[,] <- S[struct_idx, struct_idx]
  Q[is.na(Q)] <- 0
  diag(Q) <- 1
  
  # --- F) Apply order from PIM order file
  Q_new <- Q[order$id, order$id, drop = FALSE]
  
  # --- G) Save heatmap
  if (is.null(out_png)) {
    out_png <- paste0(cluster_id, "__", superfam_rep, "_foldseek_", metric, "_score.png")
  }
  png(out_png, width = img_width_px, height = img_height_px, res = img_res)
  pheatmap::pheatmap(
    Q_new,
    color         = colorRampPalette(c("#313695", "#74add1", "#fdae61", "#d73027"))(100),
    breaks        = seq(0, 1, length.out = 101),
    cluster_rows  = FALSE,
    cluster_cols  = FALSE,
    legend        = TRUE,
    cellwidth     = max(6, floor(280 / ncol(Q_new))),
    cellheight    = max(6, floor(280 / nrow(Q_new))),
    fontsize      = 6,
    fontsize_row  = 5,
    fontsize_col  = 5,
    angle_col     = 45,
    treeheight_row = 10,
    treeheight_col = 10,
    border_color  = NA
  )
  dev.off()
  
  if (!is.null(out_tsv)) {
    readr::write_tsv(as_tibble(Q_new, rownames = "id"), out_tsv)
  }
  
  message("✅ Saved: ", out_png, "  (", nrow(Q_new), "×", ncol(Q_new), ")")
  invisible(list(matrix = Q_new, png = out_png))
}


make_foldseek_query_heatmap(
  cluster_id   = 196,
  superfam_rep = "MGV-GENOME-0369602_75",
  foldseek_tsv = "complete_alphafold_pipeline/cluster196_sf0369602.tsv",
  order_tsv    = "complete_alphafold_pipeline/pim_heatmap_0369602_75_order.tsv",
  pim_rdata    = "196__MGV-GENOME-0369602_75.RData",
  metric       = "alntmscore",
  out_png      = "196__MGV-GENOME-0369602_75_foldseek_alntmscore.png",
  out_tsv      = "196__MGV-GENOME-0369602_75_foldseek_alntmscore.tsv"
)

# 406
make_foldseek_query_heatmap(
  cluster_id   = 406,
  superfam_rep = "MGV-GENOME-0252050_49",
  foldseek_tsv = "complete_alphafold_pipeline/cluster406_sf0252050.tsv",
  order_tsv    = "complete_alphafold_pipeline/pim_heatmap_0252050_49_order.tsv",
  pim_rdata    = "406__MGV-GENOME-0252050_49.RData",
  metric       = "alntmscore",
  out_png      = "406__MGV-GENOME-0252050_49_foldseek_alntmscore.png",
  out_tsv      = "406__MGV-GENOME-0252050_49_foldseek_alntmscore.tsv"
)

# 103
make_foldseek_query_heatmap(
  cluster_id   = 103,
  superfam_rep = "MGV-GENOME-0379549_221",
  foldseek_tsv = "complete_alphafold_pipeline/cluster103_sf0379549.tsv",
  order_tsv    = "complete_alphafold_pipeline/pim_heatmap_0379549_221_order.tsv",
  pim_rdata    = "103__MGV-GENOME-0379549_221.RData",
  metric       = "alntmscore",
  out_png      = "103__MGV-GENOME-0379549_221_foldseek_alntmscore.png",
  out_tsv      = "103__MGV-GENOME-0379549_221_foldseek_alntmscore.tsv"
)









make_joint_ordered_heatmaps <- function(
    cluster_id,
    superfam_rep,
    foldseek_tsv,
    pim_rdata,
    combined_rdata = "complete_alphafold_pipeline/combined_data_updated.RData",
    hdb_csv = "complete_alphafold_pipeline/result_5_0_5_20250908_cluster_summary.csv",
    metric = c("alntmscore","lddt"),
    pim_weight = 1.0,      # Weight for PIM in clustering
    foldseek_weight = 1.0, # Weight for Foldseek in clustering
    out_png_pim = NULL,
    out_png_foldseek = NULL,
    out_tsv_order = NULL,
    img_width_px = 8000,
    img_height_px = 8000,
    img_res = 800
) {
  metric <- match.arg(metric)
  
  # --- Load PIM matrix ---
  load(pim_rdata)  # provides pim_raw
  labs_raw <- sub("^\\s*\\d+:\\s+", "", pim_raw$V2)
  labs <- sub("^MGV[-\\.]?GENOME[-\\.]?", "", labs_raw)
  
  pim_matrix <- pim_raw %>%
    dplyr::select(c(-V1, -V2)) %>%
    as.matrix()
  mode(pim_matrix) <- "numeric"
  rownames(pim_matrix) <- labs
  colnames(pim_matrix) <- labs
  
  # --- Build Foldseek Q matrix (same as your original code) ---
  load(combined_rdata)
  hdb_result <- read.csv(hdb_csv)
  hdb_long <- hdb_result %>%
    dplyr::filter(cluster >= 0) %>%
    dplyr::mutate(genome_id = stringr::str_split(AllSampleIDs, ",\\s*")) %>%
    tidyr::unnest(genome_id)
  
  genomes_in_cluster <- hdb_long %>%
    dplyr::filter(cluster == cluster_id) %>%
    dplyr::pull(genome_id)
  
  prot_ids <- combined_data_updated %>%
    dplyr::filter(representative == superfam_rep,
                  genome_id %in% genomes_in_cluster)
  
  clean_genome <- function(x) sub("^MGV[-\\.]?GENOME[-\\.]?", "", x)
  strip_ext <- function(x) sub("\\.(pdb|pdb\\.gz|cif|cif\\.gz|fa(sta)?|faa|fna|gz)$", "", x, ignore.case = TRUE)
  
  map_q2s <- prot_ids %>%
    dplyr::mutate(
      query_id = clean_genome(query_id),
      struct_id = strip_ext(basename(subject_uniprot_id))
    ) %>%
    dplyr::distinct(query_id, struct_id)
  
  df <- read_tsv(
    foldseek_tsv,
    col_names = c("query","target","alntmscore","qtmscore","ttmscore","lddt","evalue","bits"),
    col_types = "ccdddddd",
    show_col_types = FALSE
  ) %>%
    dplyr::mutate(
      query = strip_ext(basename(query)),
      target = strip_ext(basename(target))
    ) %>%
    dplyr::select(query, target, all_of(metric))
  
  s_ids <- sort(unique(c(df$query, df$target)))
  S <- matrix(NA_real_, nrow = length(s_ids), ncol = length(s_ids),
              dimnames = list(s_ids, s_ids))
  S[cbind(match(df$query, s_ids), match(df$target, s_ids))] <- df[[metric]]
  S <- pmax(S, t(S), na.rm = TRUE)
  diag(S) <- 1
  S[is.na(S)] <- 0
  
  struct_of_q <- setNames(map_q2s$struct_id, map_q2s$query_id)
  struct_idx <- match(struct_of_q[labs], s_ids)
  
  Q <- matrix(NA_real_, nrow = length(labs), ncol = length(labs),
              dimnames = list(labs, labs))
  Q[,] <- S[struct_idx, struct_idx]
  Q[is.na(Q)] <- 0
  diag(Q) <- 1
  
  # --- CONCATENATE THE TWO MATRICES ---
  # Normalize PIM to 0-1 range to match Foldseek scale
  pim_normalized <- pim_matrix / 100
  
  # Apply weights
  pim_weighted <- pim_normalized * pim_weight
  foldseek_weighted <- Q * foldseek_weight
  
  # Concatenate horizontally: each row now has [PIM features | Foldseek features]
  combined_matrix <- cbind(pim_weighted, foldseek_weighted)
  
  message("Combined matrix dimensions: ", nrow(combined_matrix), " x ", ncol(combined_matrix))
  message("  (First ", ncol(pim_weighted), " cols = PIM, Next ", ncol(foldseek_weighted), " cols = Foldseek)")
  
  # --- Cluster on the concatenated matrix ---
  d <- dist(combined_matrix, method = "euclidean")
  hc <- hclust(d, method = "average")  # or "ward.D2", "complete"
  new_order <- hc$order
  
  ordered_ids <- labs[new_order]
  
  message("✅ Computed joint order based on concatenated PIM + Foldseek")
  
  # --- Apply the same order to BOTH matrices ---
  pim_ordered <- pim_matrix[new_order, new_order, drop = FALSE]
  foldseek_ordered <- Q[new_order, new_order, drop = FALSE]
  
  # --- Save PIM heatmap ---
  if (is.null(out_png_pim)) {
    out_png_pim <- paste0(cluster_id, "__", superfam_rep, "_pim_joint_order.png")
  }
  
  png(out_png_pim, width = img_width_px, height = img_height_px, res = img_res)
  pheatmap::pheatmap(
    pim_ordered,
    color = colorRampPalette(c("#313695", "#74add1", "#fdae61", "#d73027"))(100),
    breaks = seq(0, 100, length.out = 101),
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    legend = TRUE,
    cellwidth = max(6, floor(280 / ncol(pim_ordered))),
    cellheight = max(6, floor(280 / nrow(pim_ordered))),
    fontsize = 6,
    fontsize_row = 5,
    fontsize_col = 5,
    angle_col = 45,
    border_color = NA,
    main = "PIM (Joint Order)"
  )
  dev.off()
  message("✅ Saved PIM heatmap: ", out_png_pim)
  
  # --- Save Foldseek heatmap ---
  if (is.null(out_png_foldseek)) {
    out_png_foldseek <- paste0(cluster_id, "__", superfam_rep, "_foldseek_", metric, "_joint_order.png")
  }
  
  png(out_png_foldseek, width = img_width_px, height = img_height_px, res = img_res)
  pheatmap::pheatmap(
    foldseek_ordered,
    color = colorRampPalette(c("#313695", "#74add1", "#fdae61", "#d73027"))(100),
    breaks = seq(0, 1, length.out = 101),
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    legend = TRUE,
    cellwidth = max(6, floor(280 / ncol(foldseek_ordered))),
    cellheight = max(6, floor(280 / nrow(foldseek_ordered))),
    fontsize = 6,
    fontsize_row = 5,
    fontsize_col = 5,
    angle_col = 45,
    border_color = NA,
    main = paste0("Foldseek ", toupper(metric), " (Joint Order)")
  )
  dev.off()
  message("✅ Saved Foldseek heatmap: ", out_png_foldseek)
  
  # --- Save order file ---
  if (!is.null(out_tsv_order)) {
    order_df <- data.frame(
      position = seq_along(ordered_ids),
      id = ordered_ids,
      stringsAsFactors = FALSE
    )
    write_tsv(order_df, out_tsv_order)
    message("✅ Saved order: ", out_tsv_order)
  }
  
  invisible(list(
    pim_matrix = pim_ordered,
    foldseek_matrix = foldseek_ordered,
    order = ordered_ids,
    dendrogram = hc
  ))
}



result <- make_joint_ordered_heatmaps(
  cluster_id = 406,
  superfam_rep = "MGV-GENOME-0252050_49",
  foldseek_tsv = "complete_alphafold_pipeline/cluster406_sf0252050.tsv",
  pim_rdata = "406__MGV-GENOME-0252050_49.RData",
  metric = "alntmscore",
  pim_weight = 1.0,      # Adjust if needed
  foldseek_weight = 1.0  # Adjust if needed
)



result <- make_joint_ordered_heatmaps(
  cluster_id = 103,
  superfam_rep = "MGV-GENOME-0379549_221",
  foldseek_tsv = "complete_alphafold_pipeline/cluster103_sf0379549.tsv",
  pim_rdata = "103__MGV-GENOME-0379549_221.RData",
  metric = "alntmscore",
  pim_weight = 1.0,      # Adjust if needed
  foldseek_weight = 1.0  # Adjust if needed
)



result <- make_joint_ordered_heatmaps(
  cluster_id   = 196,
  superfam_rep = "MGV-GENOME-0369602_75",
  foldseek_tsv = "complete_alphafold_pipeline/cluster196_sf0369602.tsv",
  pim_rdata    = "196__MGV-GENOME-0369602_75.RData",
  metric = "alntmscore",
  pim_weight = 1.0,      # Adjust if needed
  foldseek_weight = 1.0  # Adjust if needed
)


