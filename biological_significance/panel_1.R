
library(tidyverse)
library(ggdendro)
library(viridis)
library(pheatmap)
library(RColorBrewer)


setwd("/Users/hanbo/Desktop/Cornell_Assessment/RA_AlphaFold_Application")

hdb_result <- read.csv("complete_alphafold_pipeline/result_5_0_5_20250908_cluster_summary.csv")
load("complete_alphafold_pipeline/combined_data_updated.Rdata")
load("complete_alphafold_pipeline/presence_absence_matrix_new.Rdata")
contig_info <- read_tsv("mgv_contig_info.tsv", show_col_types = FALSE)

options(ragg.max_dim = 100000)

# Function 1: Create ICTV Taxonomy Heatmap
create_taxonomy_heatmap <- function(cluster_id,
                                    hdb_result,
                                    contig_info,
                                    leaf_order_dir = "biological_significance/panel_1/orders",
                                    output_dir = "biological_significance/panel_1/plot1_taxonomy",
                                    save_file = TRUE,
                                    output_path = NULL,
                                    width = 8,
                                    height = 8,
                                    dpi = 1200) {

  if (save_file) {
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  }

  # Get cluster information
  best <- hdb_result %>% filter(cluster == cluster_id)
  message("Cluster: ", cluster_id,
          " (size=", best$Size, ", validity=", round(best$ValidityScore, 3), ")")

  # Get member genome IDs
  members <- str_split(best$AllSampleIDs, ",\\s*")[[1]]

  # Filter contig_info to cluster members and rebuild taxonomy columns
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

  # Load CSV-defined row order
  order_csv <- file.path(leaf_order_dir, paste0("cluster_", cluster_id, "_leaf_order.csv"))
  ord_df <- readr::read_csv(order_csv, show_col_types = FALSE)

  # Build the order vector from CSV
  ord_vec <- ord_df %>%
    arrange(position) %>%
    distinct(sample_id, .keep_all = TRUE) %>%
    pull(sample_id)

  # Keep only contigs that exist in df; append any df-only contigs at the end
  present  <- intersect(ord_vec, df$contig_id)
  missing  <- setdiff(df$contig_id, ord_vec)
  row_order <- c(present, sort(missing))

  # Warning for IDs in CSV but not in cluster
  extra_in_csv <- setdiff(ord_vec, df$contig_id)
  if (length(extra_in_csv) > 0) {
    message("Note: ", length(extra_in_csv),
            " IDs from order CSV not found in this cluster and were ignored.")
  }

  # Prepare data for heatmap
  df_long <- df %>%
    select(contig_id, Order, Family, Genus) %>%
    tidyr::pivot_longer(cols = c(Order, Family, Genus),
                        names_to = "level", values_to = "value") %>%
    mutate(
      level     = factor(level, levels = c("Order", "Family", "Genus")),
      contig_id = factor(contig_id, levels = row_order)
    )

  # Build plot with separate palettes per level
  p_heat <- ggplot() +
    # Order layer (Set3)
    geom_tile(
      data = df_long %>% filter(level == "Order"),
      aes(x = level, y = contig_id, fill = value),
      color = NA, width = 0.95, height = 0.95
    ) +
    scale_fill_brewer(name = "ICTV Order", palette = "Set3") +
    ggnewscale::new_scale_fill() +

    # Family layer (Set1)
    geom_tile(
      data = df_long %>% filter(level == "Family"),
      aes(x = level, y = contig_id, fill = value),
      color = NA, width = 0.95, height = 0.95
    ) +
    scale_fill_brewer(name = "ICTV Family", palette = "Set1") +
    ggnewscale::new_scale_fill() +

    # Genus layer (Set2)
    geom_tile(
      data = df_long %>% filter(level == "Genus"),
      aes(x = level, y = contig_id, fill = value),
      color = NA, width = 0.95, height = 0.95
    ) +
    scale_fill_brewer(name = "ICTV Genus", palette = "Set2") +
    scale_x_discrete(position = "top") +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x = element_text(face = "bold"),
      axis.text.y = element_text(size = 8),
      panel.grid = element_blank(),
      legend.background = element_rect(fill = "white", color = "grey80"),
      legend.key.size = unit(0.4, "cm"),
      legend.box = "vertical",
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.margin = margin(10, 10, 10, 10)
    )

  # Save if requested
  if (save_file) {
    if (is.null(output_path)) {
      output_path <- file.path(output_dir,
                               paste0("cluster_", cluster_id, "_taxonomy_heatmap.png"))
    }
    ggsave(
      filename = output_path,
      plot     = p_heat,
      width    = width,
      height   = height,
      dpi      = dpi
    )
    message("Saved heatmap to: ", output_path)
  }

  return(p_heat)
}


# =============================================================================
# Run all plots for clusters 196, 103, and 406
# =============================================================================

clusters_to_analyze <- c(196, 103, 406)

# Plot 1: ICTV Taxonomy Heatmaps
message("=== Generating Plot 1: Taxonomy Heatmaps ===")
for (cid in clusters_to_analyze) {
  message("\n--- Processing cluster ", cid, " ---")
  p_heat <- create_taxonomy_heatmap(
    cluster_id = cid,
    hdb_result = hdb_result,
    contig_info = contig_info
  )
  print(p_heat)
}


# Function 2: Create ANI Dendrogram
create_ani_dendrogram <- function(cluster_id,
                                  ani_base_dir = "biological_check_082525",
                                  leaf_order_dir = "biological_significance/panel_1/orders",
                                  output_dir = "biological_significance/panel_1/plot2_dendrogram",
                                  save_file = TRUE,
                                  output_path = NULL,
                                  width = 3,
                                  height = 8,
                                  dpi = 1200) {

  if (save_file) {
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    dir.create(leaf_order_dir, showWarnings = FALSE, recursive = TRUE)
  }

  # Load ANI distance data for this cluster
  ani_file <- file.path(ani_base_dir, paste0("ani_cluster_", cluster_id), "distances.csv")
  if (!file.exists(ani_file)) {
    stop("ANI distance file not found: ", ani_file)
  }
  ani_distance <- read.csv(ani_file)
  message("Loaded ANI distance from: ", ani_file)

  # Helper function to normalize IDs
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

  # Ensure matrix is square and ordered the same
  ids <- intersect(rownames(mat), colnames(mat))
  mat <- mat[ids, ids, drop = FALSE]

  # Enforce symmetry (average with transpose) and zero diagonal
  mat <- (mat + t(mat)) / 2
  diag(mat) <- 0

  # Average-linkage clustering (UPGMA) on the ANI distances
  dist_obj <- as.dist(mat)
  hc       <- hclust(dist_obj, method = "average")

  # Get dendrogram order
  ord <- hc$order
  leaf_ids <- rownames(mat)[ord]

  # Write leaf order CSV
  leaf_df <- tibble(
    position  = seq_along(leaf_ids),
    sample_id = leaf_ids
  )

  out_csv <- file.path(leaf_order_dir,
                       paste0("cluster_", cluster_id, "_leaf_order.csv"))
  readr::write_csv(leaf_df, out_csv)
  message("Saved leaf order to: ", out_csv)

  # Create dendrogram plot
  n_leaves <- length(hc$order)
  gg_dend <- ggdendrogram(hc, rotate = TRUE, size = 0.3,
                          theme_dendro = FALSE)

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
      axis.ticks.x = element_line()
    )

  # Save if requested
  if (save_file) {
    if (is.null(output_path)) {
      output_path <- file.path(output_dir,
                               paste0("cluster_", cluster_id, "_ani_dendrogram.png"))
    }
    ggsave(output_path, p_dend, width = width, height = height, dpi = dpi)
    message("Saved dendrogram to: ", output_path)
  }

  return(p_dend)
}


# Plot 2: ANI Dendrograms
message("\n=== Generating Plot 2: ANI Dendrograms ===")
for (cid in clusters_to_analyze) {
  message("\n--- Processing cluster ", cid, " ---")
  p_dend <- create_ani_dendrogram(cluster_id = cid)
  print(p_dend)
}





# Helper function: Read leaf order from CSV
read_leaf_order <- function(order_csv) {
  if (!file.exists(order_csv)) {
    return(NULL)
  }
  tryCatch({
    ord_df <- readr::read_csv(order_csv, show_col_types = FALSE)
    ord_df %>%
      arrange(position) %>%
      distinct(sample_id, .keep_all = TRUE) %>%
      pull(sample_id)
  }, error = function(e) {
    warning("Could not read leaf order from ", order_csv, ": ", e$message)
    return(NULL)
  })
}


# Function 4: Create Superfamily Presence/Absence Heatmap
make_heatmap_from_binary <- function(
    cluster_id,
    hdb_result,
    pa_matrix,
    output_dir = "biological_significance/panel_1/plot4_superfamily",
    leaf_order_dir = "biological_significance/panel_1/orders",
    drop_zero_cols = TRUE,
    save_file = TRUE,
    output_path = NULL,
    width = 6,
    height = 12,
    dpi = 1000
) {
  if (save_file) {
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  }

  # 1) genomes in this HDBSCAN cluster
  row <- dplyr::filter(hdb_result, cluster == cluster_id)
  if (nrow(row) == 0L) {
    message("⚠️  cluster ", cluster_id, " not found; skipping.")
    return(invisible(NULL))
  }
  genomes <- str_split(row$AllSampleIDs, ",\\s*")[[1]]

  # intersect with matrix rows
  genomes_in_mat <- genomes[genomes %in% rownames(pa_matrix)]
  if (length(genomes_in_mat) == 0L) {
    message("⚠️  no genomes from cluster ", cluster_id, " found in matrix; skipping.")
    return(invisible(NULL))
  }

  # 2) subset matrix to these genomes
  sub <- pa_matrix[genomes_in_mat, , drop = FALSE]
  sub <- sub[, colMeans(sub) >= 0.2]
  # optional: keep only superfamilies present at least once
  if (drop_zero_cols) {
    keep <- colSums(sub) > 0
    sub  <- sub[, keep, drop = FALSE]
  }

  # 3) row order: use leaf_orders/cluster_<cluster_id>_leaf_order.csv if present
  order_csv  <- file.path(leaf_order_dir, paste0("cluster_", cluster_id, "_leaf_order.csv"))
  leaf_order <- read_leaf_order(order_csv)
  
  if (!is.null(leaf_order)) {
    row_levels <- leaf_order[leaf_order %in% rownames(sub)]
  } else {
    row_levels <- rev(genomes_in_mat)             # ← reverse the fallback, too
  }
  # reindex rows to desired order
  sub <- sub[row_levels, , drop = FALSE]
  
  # 4) column order by Jaccard (binary) + single linkage; rotate to put common cols at right
  if (ncol(sub) >= 2) {
    D  <- vegan::vegdist(t(sub), method = "jaccard", binary = TRUE)
    hc <- hclust(D, method = "single")
    w  <- colSums(sub)                 # prevalence per superfamily
    hc <- stats::reorder(hc, w = w)    # rotate by weights
    ord <- hc$order
    # ensure heavier on the right (reverse if necessary)
    left_mean  <- mean(w[ord[seq_len(max(1, floor(length(ord)/5)))]])
    right_mean <- mean(w[ord[(length(ord)-max(1, floor(length(ord)/5))+1):length(ord)]])
    if (left_mean > right_mean) ord <- rev(ord)
    col_levels <- colnames(sub)[ord]
  } else {
    col_levels <- colnames(sub)
  }
  sub <- sub[, col_levels, drop = FALSE]
  
  # 5) long form for ggplot
  heat <- as_tibble(sub, rownames = "genome") |>
    pivot_longer(-genome, names_to = "superfamily", values_to = "hit") |>
    mutate(
      genome      = factor(genome, levels = row_levels),
      superfamily = factor(superfamily, levels = col_levels)
    )
  
  # 6) plot
  p <- ggplot(heat, aes(x = superfamily, y = genome, fill = hit)) +
    geom_tile() +
    scale_fill_gradient(limits = c(0,1), breaks = c(0,1),
                        labels = c("absent","present"),
                        low = "white", high = "#004488", name = "") +
    labs(
      title = paste0("Superfamily presence (binary) — HDBSCAN cluster ", cluster_id),
      x = "Protein superfamilies (common at right)",
      y = "Genomes"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.y       = element_blank(),
      axis.ticks.y      = element_blank(),
      axis.title.x    = element_text(size = 16, margin = margin(t = 8)),
      axis.text.x       = element_blank(),
      legend.position = "bottom",
      legend.text     = element_text(size = 14),
      panel.grid = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )

  # 7) save figure & reordered matrix
  if (save_file) {
    if (is.null(output_path)) {
      output_path <- file.path(output_dir,
                               paste0("cluster_", cluster_id, "_superfamily_heatmap.png"))
    }
    ggsave(output_path, p, width = width, height = height, dpi = dpi, bg = "white")

    # save the exact reordered submatrix for reproducibility
    readr::write_csv(
      as_tibble(sub, rownames = "genome"),
      file.path(output_dir, paste0("cluster_", cluster_id, "_superfamily_matrix_reordered.csv"))
    )

    message("✅ cluster ", cluster_id, ": ",
            nrow(sub), " genomes × ",
            ncol(sub), " superfamilies → ",
            output_path)
  }

  return(p)
}

# Plot 4: Superfamily Presence/Absence Heatmaps
message("\n=== Generating Plot 4: Superfamily Heatmaps ===")
for (cid in clusters_to_analyze) {
  message("\n--- Processing cluster ", cid, " ---")
  p_superfamily <- make_heatmap_from_binary(
    cluster_id = cid,
    hdb_result = hdb_result,
    pa_matrix = presence_absence_matrix
  )
  if (!is.null(p_superfamily)) {
    print(p_superfamily)
  }
}


# Function 5: Create Jaccard Similarity Heatmap
make_jaccard_heatmap <- function(cluster_id,
                                 hdb_result,
                                 pa_matrix = presence_absence_matrix,
                                 leaf_order_dir = "biological_significance/panel_1/orders",
                                 output_dir = "biological_significance/panel_1/plot5_jaccard",
                                 save_file = TRUE,
                                 output_path = NULL,
                                 width = 20,
                                 height = 20,
                                 dpi = 800) {

  if (save_file) {
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  }

  # 1) genomes in this HDBSCAN cluster
  genomes <- hdb_result %>%
    filter(cluster == cluster_id) %>%
    pull(AllSampleIDs) %>%
    str_split(",\\s*") %>%
    unlist()

  ids <- intersect(genomes, rownames(pa_matrix))

  # 2) subset & binarize; keep columns (superfamilies) present ≥1
  submat <- pa_matrix[ids, , drop = FALSE]
  submat <- submat[, colSums(submat) > 0, drop = FALSE]
  bin    <- (submat > 0) * 1L

  # 3) Jaccard (pairwise) using fast matrix ops
  inter <- tcrossprod(bin)                 # |A∩B|
  n1    <- rowSums(bin)
  uni   <- outer(n1, n1, "+") - inter     # |A∪B|
  jm    <- inter / uni
  diag(jm) <- 1
  jm[!is.finite(jm)] <- 0

  # 4) Apply leaf order if CSV exists
  order_csv <- file.path(leaf_order_dir, paste0("cluster_", cluster_id, "_leaf_order.csv"))
  if (file.exists(order_csv)) {
    ord <- readr::read_csv(order_csv, show_col_types = FALSE) |>
      arrange(position) |>
      pull(sample_id)
    ord <- ord[ord %in% rownames(jm)]
    if (length(ord) >= 2) {
      jm <- jm[ord, ord, drop = FALSE]
    }
  }

  # Cache the display order to use as factor levels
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
    scale_x_discrete(drop = FALSE) +
    scale_y_discrete(drop = FALSE) +
    coord_fixed() +
    labs(x = NULL, y = NULL) +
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

  # 7) save if requested
  if (save_file) {
    if (is.null(output_path)) {
      output_path <- file.path(output_dir,
                               paste0("cluster_", cluster_id, "_jaccard_heatmap.png"))
    }
    ggsave(output_path, p, width = width, height = height, dpi = dpi, bg = "white")
    message("✅ Saved: ", output_path)
  }

  return(p)
}

# Plot 5: Jaccard Similarity Heatmaps
message("\n=== Generating Plot 5: Jaccard Similarity Heatmaps ===")
for (cid in clusters_to_analyze) {
  message("\n--- Processing cluster ", cid, " ---")
  p_jaccard <- make_jaccard_heatmap(
    cluster_id = cid,
    hdb_result = hdb_result,
    pa_matrix = presence_absence_matrix
  )
  print(p_jaccard)
}

message("\n=== All plots generated successfully! ===")
message("Output directory: biological_significance/panel_1/")


