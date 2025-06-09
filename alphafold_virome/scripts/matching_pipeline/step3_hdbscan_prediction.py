"""script for prediction using hsdbscan"""

import argparse
import numpy as np
import pandas as pd
import pickle
import hdbscan
from sklearn.manifold import TSNE
import matplotlib.pyplot as plt
import joblib
import matplotlib.patheffects as PathEffects
from datetime import datetime
import os

import logging
logger = logging.getLogger(__name__)

# Fixed model parameters
MIN_CLUSTER_SIZE = 10
EPS = 0.1
MIN_SAMPLES = 5


def load_hdbscan_model(model_path):
    """Load the trained HDBSCAN model from pickle file."""
    return joblib.load(model_path)


def process_new_points(new_profile_path, clusterer, original_data):
    """
    Process new points from new_profile.csv and predict their clusters.

    Args:
        new_profile_path: path to the new_profile.csv
        clusterer: trained HDBSCAN model
        original_data: original DataFrame used for training
    Returns:
        valid_data: array of points assigned to clusters
        valid_labels: array of cluster labels
        noise_data: array of points classified as noise
        valid_indices: index of valid points in the original new_profile.csv
    """
    # Read new points
    new_points = pd.read_parquet(new_profile_path)
    # Get feature columns (assuming they match the original data)
    feat_cols = [c for c in original_data.columns if c != "cluster"]
    X_new = new_points[feat_cols].values.astype(
        bool
    )  # Convert to boolean for Jaccard distance
    # Only use approximate_predict
    _, labels = hdbscan.approximate_predict(clusterer, X_new)
    # Separate valid and noise points
    valid_mask = labels != -1
    valid_data = X_new[valid_mask]
    valid_labels = labels[valid_mask]
    noise_data = X_new[~valid_mask]
    valid_indices = new_points.index[valid_mask]

    logger.info("\nDetailed clustering results for new points:")
    logger.info("----------------------------------------")
    for i, (idx, label) in enumerate(zip(new_points.index, labels)):
        sample_id = (
            new_points.iloc[i].name
            if isinstance(new_points.index, pd.RangeIndex)
            else idx
        )
        status = "CLUSTERED" if label != -1 else "NOISE"
        logger.info(f"Sample {i+1}: ID={sample_id}, Status={status}, Cluster={label}")

    if len(valid_labels) == 0:
        logger.info("\nAll new points are labeled as noise (-1). No valid clusters assigned.")
    if len(noise_data) > 0:
        logger.info(f"\nNoise points (label=-1): {len(noise_data)}")
        logger.info(f"Noise point indices: {[i for i, l in enumerate(labels) if l == -1]}")

    return valid_data, valid_labels, noise_data, valid_indices


# -----------------------------------------------------------------------------
# 6. Single CSV summary for new valid points with per-cluster validity
# -----------------------------------------------------------------------------
def summarize_new_points_to_csv(
    clusterer,
    df,
    valid_data,
    valid_labels,
    csv_path="new_points_summary.csv",
    new_points_index=None,
):
    """
    Build DataFrame: ID, cluster_label, members, validity_score, then save to csv_path.
    ID is the row number of the new points in the original new_profile.csv.
    """
    rows = []
    valid_labels = valid_labels.astype(int)
    for i, (pt, lbl) in enumerate(zip(valid_data, valid_labels)):
        feat_cols = [c for c in df.columns if c != "cluster"]
        members = df.index[df["cluster"] == lbl].tolist()
        if new_points_index is not None:
            sample_id = new_points_index[i]
        else:
            sample_id = i  # fallback
        rows.append(
            {
                "ID": sample_id,
                "cluster_label": lbl,
                "members": ", ".join(map(str, members)),
                "validity_score": clusterer.per_cluster_scores_[lbl],
            }
        )
    summary_df = pd.DataFrame(rows)
    summary_df.to_csv(csv_path, index=False)
    logger.info(f"Saved new points summary to {csv_path}")
    return summary_df


# -----------------------------------------------------------------------------
# t-SNE with new valid points and cluster centroid labels
# -----------------------------------------------------------------------------
def plot_default_tsne(
    df,
    min_cluster_size,
    eps,
    min_samples,
    valid_data=None,
    valid_labels=None,
    threshold=50,
    perplexity=5,
    random_state=42,
    out_prefix="tsne_cluster_plot",
):
    """
    Plot t-SNE for all non-noise samples, color-coded by cluster size (coolwarm_r).
    Only label clusters that new points are assigned to. New points shown as purple X.
    Only clusters with size >= threshold are shown, but all clusters assigned to new points are also shown.
    """
    # 1) Select feature cols and exclude noise
    feat_cols = [c for c in df.columns if c != "cluster"]
    df_clustered = df[df["cluster"] != -1]
    # 2) Compute cluster sizes for coloring
    cluster_sizes = df_clustered["cluster"].value_counts().to_dict()
    # 3) Determine clusters to keep: size >= threshold or assigned to new points
    keep_clusters = set([k for k, v in cluster_sizes.items() if v >= threshold])
    if valid_labels is not None and len(valid_labels) > 0:
        keep_clusters.update(valid_labels)
    df_kept = df_clustered[df_clustered["cluster"].isin(keep_clusters)]
    X = df_kept[feat_cols].astype(int).values
    cluster_labels = df_kept["cluster"].values
    cluster_size_arr = df_kept["cluster"].map(cluster_sizes).values
    # 4) Combine with valid new points if provided
    if valid_data is not None and len(valid_data) > 0:
        X_all = np.vstack([X, valid_data])
    else:
        X_all = X
    # 5) Compute valid perplexity
    n_samples = X_all.shape[0]
    perp = min(perplexity, n_samples - 1)
    # 6) Run t-SNE
    tsne = TSNE(n_components=2, random_state=random_state, perplexity=perp)
    coords = tsne.fit_transform(X_all)
    # 7) Plot scatter, colored by cluster size
    from matplotlib.colors import Normalize

    plt.figure(figsize=(10, 8))
    n_orig = X.shape[0]
    norm = Normalize(vmin=min(cluster_size_arr), vmax=max(cluster_size_arr))
    scatter = plt.scatter(
        coords[:n_orig, 0],
        coords[:n_orig, 1],
        c=cluster_size_arr,
        cmap="coolwarm_r",
        norm=norm,
        alpha=0.75,
    )
    cbar = plt.colorbar(scatter, label="Cluster Size")
    # 8) Overlay valid new points (purple X)
    if valid_data is not None and len(valid_data) > 0:
        v_coords = coords[n_orig:]
        logger.info(f"New valid points t-SNE coords: {v_coords}")
        logger.info(f"New valid points features: {valid_data}")
        plt.scatter(
            v_coords[:, 0],
            v_coords[:, 1],
            c="#7B1FA2",
            edgecolor="white",
            marker="X",
            s=200,
            linewidths=3,
            label="New valid",
            zorder=10,
        )
    # 9) Mark cluster centroids with label (only for clusters shown)
    unique_labels = np.unique(cluster_labels)
    for lbl in unique_labels:
        pts = coords[:n_orig][cluster_labels == lbl]
        if len(pts) == 0:
            continue
        centroid = pts.mean(axis=0)
        plt.text(
            centroid[0],
            centroid[1],
            str(lbl),
            fontsize=14,
            color="black",
            ha="center",
            va="center",
            weight="bold",
            path_effects=[PathEffects.withStroke(linewidth=3, foreground="white")],
        )
    plt.title(f"Cluster Visualization with t-SNE (size≥{threshold})")
    plt.xlabel("t-SNE Component 1")
    plt.ylabel("t-SNE Component 2")
    plt.legend(loc="best")
    plt.tight_layout()
    # 10) Save figure
    current_date = datetime.now().strftime("%Y%m%d")
    filename = f"{out_prefix}_{min_cluster_size}_{eps}_{min_samples}_thr{threshold}_{current_date}.png"
    plt.savefig(filename, dpi=300)
    plt.show()
    logger.info(f"Saved t-SNE plot to {filename}")


def step3_hdbscan_prediction(
    model_path: str,
    presence_absence_matrix_path: str,
    new_profile: str,
    output: str,
    tsne_threshold: str,
    visualize: bool,
):
    """runner code for step 3 of matching piepline"""
    ## make output directory if it does not already exist
    os.makedirs(output, exist_ok=True)
    # Load the trained model
    logger.info(f"Loading HDBSCAN model from {model_path}...")
    clusterer = load_hdbscan_model(model_path)
    # Load original data
    logger.info("Loading original data...")
    original_df = pd.read_parquet(presence_absence_matrix_path)
    # Add cluster labels to original_df
    feat_cols = [c for c in original_df.columns if c != "cluster"]
    original_df["cluster"] = clusterer.labels_
    # Process new points
    logger.info("Processing new points...")
    valid_data, valid_labels, noise_data, valid_indices = process_new_points(
        new_profile, clusterer, original_df
    )
    # Generate summary
    logger.info("Generating summary...")
    summary_df = summarize_new_points_to_csv(
        clusterer,
        original_df,
        valid_data,
        valid_labels,
        csv_path=os.path.join(output, "new_points_summary.csv"),
        new_points_index=valid_indices,
    )
    if visualize:
        # Plot visualizations
        logger.info("Generating visualizations...")
        if len(valid_data) == 0:
            logger.info("All new points are noise. Skipping t-SNE visualization.")
        else:
            plot_default_tsne(
                original_df,
                MIN_CLUSTER_SIZE,
                EPS,
                MIN_SAMPLES,
                valid_data=valid_data,
                valid_labels=valid_labels,
                threshold=tsne_threshold,
                out_prefix=os.path.join(output, "tsne_cluster_plot"),
            )
    logger.info("Done! Check the output files for results.")


# ------------------- MAIN -------------------
if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Predict clusters for new viral profiles"
    )
    parser.add_argument(
        "--model_path",
        default="/workspace/source_data/hdbscan/hdbscan_model_10_0.1_5.pkl",
        help="Path to HDBSCAN model",
    )
    parser.add_argument(
        "--presence_absence_matrix_path",
        default="/workspace/source_data/presence_absence_matrix_new.fixed.parquet",
        help="Path to viral presence absence matrix (output of matching pipeline step 2)",
    )
    parser.add_argument(
        "--new_profile",
        default="/workspace/pipeline_products/step2_viral_profile/virus_id_new_virus_001.parquet",
        help="Path to new profile parquet file",
    )
    parser.add_argument(
        "--output",
        default="/workspace/pipeline_products/step3_hdbscan_prediction/",
        help="Path of directory to save results",
    )
    parser.add_argument(
        "--visualize",
        action="store_true",
        help="If you would like a TSNE plot of cluster membership made",
    )
    parser.add_argument(
        "--tsne_threshold",
        type=int,
        default=50,
        help="Cluster size threshold for t-SNE plot",
    )
    args = parser.parse_args()
    step3_hdbscan_prediction(
        model_path=args.model_path,
        presence_absence_matrix_path=args.presence_absence_matrix_path,
        new_profile=args.new_profile,
        output=args.output,
        tsne_threshold=args.tsne_threshold,
        visualize=args.visualize,
    )
