

library(tidyverse)
library(ggdendro)
library(viridis)
library(pheatmap)
library(RColorBrewer)
library(Biostrings)




setwd("/Users/hanbo/Desktop/Cornell_Assessment/RA_AlphaFold_Application")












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
    pim_output_dir = "biological_significance/panel_2/pim_heatmaps",
    foldseek_output_dir = "biological_significance/panel_2/foldseek_heatmaps",
    order_output_dir = "biological_significance/panel_2/orders",
    save_file = TRUE,
    out_png_pim = NULL,
    out_png_foldseek = NULL,
    out_tsv_order = NULL,
    img_width_px = 8000,
    img_height_px = 8000,
    img_res = 800
) {
  metric <- match.arg(metric)

  # Create output directories
  if (save_file) {
    dir.create(pim_output_dir, showWarnings = FALSE, recursive = TRUE)
    dir.create(foldseek_output_dir, showWarnings = FALSE, recursive = TRUE)
    dir.create(order_output_dir, showWarnings = FALSE, recursive = TRUE)
  }
  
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
  if (save_file) {
    if (is.null(out_png_pim)) {
      out_png_pim <- file.path(pim_output_dir,
                               paste0("cluster_", cluster_id, "_", superfam_rep, "_pim_joint_order.png"))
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
  }
  
  # --- Save Foldseek heatmap ---
  if (save_file) {
    if (is.null(out_png_foldseek)) {
      out_png_foldseek <- file.path(foldseek_output_dir,
                                    paste0("cluster_", cluster_id, "_", superfam_rep,
                                           "_foldseek_", metric, "_joint_order.png"))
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
  }

  # --- Save order file ---
  if (save_file) {
    if (is.null(out_tsv_order)) {
      out_tsv_order <- file.path(order_output_dir,
                                  paste0("cluster_", cluster_id, "_", superfam_rep, "_order.tsv"))
    }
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



# =============================================================================
# Run heatmap generation for all clusters
# =============================================================================

# Define cluster configurations
cluster_configs <- list(
  list(
    cluster_id = 406,
    superfam_rep = "MGV-GENOME-0252050_49",
    foldseek_tsv = "complete_alphafold_pipeline/cluster406_sf0252050.tsv",
    pim_rdata = "406__MGV-GENOME-0252050_49.RData"
  ),
  list(
    cluster_id = 103,
    superfam_rep = "MGV-GENOME-0379549_221",
    foldseek_tsv = "complete_alphafold_pipeline/cluster103_sf0379549.tsv",
    pim_rdata = "103__MGV-GENOME-0379549_221.RData"
  ),
  list(
    cluster_id = 196,
    superfam_rep = "MGV-GENOME-0369602_75",
    foldseek_tsv = "complete_alphafold_pipeline/cluster196_sf0369602.tsv",
    pim_rdata = "196__MGV-GENOME-0369602_75.RData"
  )
)

# Generate heatmaps for all clusters
message("=== Generating Panel 2: PIM and Foldseek Heatmaps ===\n")

results <- list()
for (config in cluster_configs) {
  message("--- Processing cluster ", config$cluster_id, " (", config$superfam_rep, ") ---")

  result <- make_joint_ordered_heatmaps(
    cluster_id = config$cluster_id,
    superfam_rep = config$superfam_rep,
    foldseek_tsv = config$foldseek_tsv,
    pim_rdata = config$pim_rdata,
    metric = "alntmscore",
    pim_weight = 1.0,
    foldseek_weight = 1.0
  )

  results[[as.character(config$cluster_id)]] <- result
  message("")
}

message("=== All heatmaps generated successfully! ===")
message("Output directory: biological_significance/panel_2/")


