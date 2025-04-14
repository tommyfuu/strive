import sys
import numpy as np
import pandas as pd
from sklearn.datasets import make_blobs
import hdbscan
import matplotlib.pyplot as plt
from sklearn.manifold import TSNE
from hdbscan import validity
from collections import Counter
import tracemalloc
from joblib import Memory, dump
import os

"""
Script Description:
This script loads a binary presence-absence matrix from a CSV file ('presence_absence_matrix.csv'),
performs clustering with HDBSCAN using parameters supplied from the command line, computes the DBCV
and per-cluster validity scores, and visualizes the clustered data via t-SNE. In addition, it saves:
  - The cluster validity scores and cluster statistics in a CSV file.
  - The final clustering results (DataFrame with cluster labels) in a CSV file.
  - The t-SNE visualization as a PNG image.
  - The overall parameters and DBCV score into an output text file.
  - The HDBSCAN model (cached model) as a pickle file for future usage.

Usage:
    python this_script.py <min_cluster_size> <eps_candidate> <min_samples>
Example:
    python this_script.py 10 0.1 10

Notes:
  - Candidate values for tuning:
      min_cluster_size: e.g. 10, 20, 50
      eps_candidate: e.g. 0.1, 0.25, 0.5
      min_samples: e.g. 5, 10, 15
      The clustering method is fixed to "eom".
"""

# Start memory tracking
tracemalloc.start()
print("Import packages complete!")

# -------------------------
# Parameter Parsing (via command-line arguments)
# -------------------------
min_clus_candidate = int(sys.argv[1])
eps_candidate = float(sys.argv[2])
min_samples = int(sys.argv[3])
# Set clustering method to 'eom'
method_candidate = 'eom'

print(min_clus_candidate, eps_candidate, min_samples)
print(type(min_clus_candidate), type(eps_candidate), type(min_samples))

# -------------------------
# Step 1: Load Data
# -------------------------
csv_file_path = 'presence_absence_matrix.csv'

print("Reading CSV header...")
df_header = pd.read_csv(csv_file_path, nrows=0)
all_columns = df_header.columns.tolist()
print(f"Total columns found: {len(all_columns)}")

# Assume the first column is an identifier; the rest are feature columns
non_feature_col = all_columns[0]
feature_columns = all_columns[1:]
print(f"Non-feature column: {non_feature_col}")
print(f"Number of feature columns: {len(feature_columns)}")

# Define data types for feature columns (using 'uint8' is sufficient for binary data)
dtype_dict = {col: 'uint8' for col in feature_columns}

print("Loading the full dataset with specified data types for feature columns...")
try:
    df = pd.read_csv(csv_file_path, dtype=dtype_dict, usecols=all_columns)
    print(f"DataFrame shape: {df.shape}")
    memory_usage_gb = df.memory_usage(deep=True).sum() / (1024**3)
    print(f"Memory usage: {memory_usage_gb:.2f} GB")
except ValueError as ve:
    print(f"ValueError encountered while loading data: {ve}")
    raise SystemExit(1)

# Verify binary data integrity in feature columns
print("Verifying binary data integrity in feature columns...")
non_binary_cols = []
for col in feature_columns:
    unique_vals = df[col].unique()
    if not set(unique_vals).issubset({0, 1}):
        non_binary_cols.append(col)

if non_binary_cols:
    print(f"Non-binary values found in columns: {non_binary_cols}")
    for col in non_binary_cols:
        df[col] = df[col].apply(lambda x: 1 if x >= 1 else 0)
    print("Binarization of non-binary columns completed.")
else:
    print("All feature columns are binary.")

# Convert feature columns to boolean
print("Converting feature columns to boolean...")
df[feature_columns] = df[feature_columns].astype(bool)
print("Conversion to boolean completed.")

print("Extracting feature data as a NumPy array...")
feature_data = df[feature_columns].values
print(f"Feature data shape: {feature_data.shape}")
print(f"Data type: {feature_data.dtype}")

# -------------------------
# Step 2: Clustering with HDBSCAN (with caching enabled)
# -------------------------
# Create a joblib Memory object to cache intermediate computations.
memory = Memory("./hdbscan_cache", verbose=0)

print("Initializing HDBSCAN with caching...")
clusterer = hdbscan.HDBSCAN(
    min_cluster_size=min_clus_candidate,
    min_samples=min_samples,
    metric='jaccard',
    cluster_selection_epsilon=eps_candidate,
    cluster_selection_method='eom',
    algorithm='best',
    core_dist_n_jobs=-1,
    prediction_data=True,
    memory=memory  # Enable caching for expensive computations
)

print("Starting HDBSCAN clustering...")
cluster_labels = clusterer.fit_predict(feature_data)
print("HDBSCAN clustering completed.")

# Add cluster labels to the DataFrame
df['cluster'] = cluster_labels
print("Cluster distribution:")
print(df['cluster'].value_counts())

# Count noise points (label -1)
noise_count = df['cluster'].value_counts().get(-1, 0)
print("Noise count:", noise_count)

# -------------------------
# Step 3: Calculate DBCV and Per-cluster Validity Scores, then Save Results
# -------------------------
print("Calculating DBCV and per-cluster validity scores...")
dbcv_score, per_cluster_scores = validity.validity_index(
    feature_data, cluster_labels, metric='jaccard', per_cluster_scores=True
)

# Calculate cluster sizes
cluster_counts = Counter(cluster_labels)
results = pd.DataFrame({
    'Cluster': list(cluster_counts.keys()),
    'Size': [cluster_counts[c] for c in cluster_counts.keys()],
    'Validity Score': [per_cluster_scores[i] if i >= 0 else None for i in cluster_counts.keys()]
})

# Save cluster validity scores and statistics to a CSV file
output_csv_path = f"DBCV_{min_clus_candidate}_{eps_candidate}_{min_samples}.csv"
results.to_csv(output_csv_path, index=False)
print(f"Cluster validity scores saved to {output_csv_path}.")
print(f"Overall DBCV Score: {dbcv_score:.4f}")

# -------------------------
# Step 3b: Generate Cluster Summary File
# -------------------------
print("Generating cluster summary file...")
cluster_summary = df.groupby("cluster").agg(
    Size=(non_feature_col, 'count'),
    All_Sample_IDs=(non_feature_col, lambda x: ", ".join(x.astype(str)))
).reset_index()

# For non-noise clusters, add the DBCV score; for noise clusters (label -1) set as None.
cluster_summary["DBCV_Score"] = cluster_summary["cluster"].apply(
    lambda x: per_cluster_scores[x] if x >= 0 else None
)

cluster_summary_csv = f"cluster_summary_{min_clus_candidate}_{eps_candidate}_{min_samples}.csv"
cluster_summary.to_csv(cluster_summary_csv, index=False)
print(f"Cluster summary file saved to {cluster_summary_csv}.")

# -------------------------
# Step 4: Filter Out Noise and Prepare Data for t-SNE Visualization
# -------------------------
print("Loading clustered data for visualization...")
# Filter out noise (cluster label -1)
df_clustered = df[df['cluster'] != -1]

print("Reducing data to 2D using t-SNE...")
# Drop non-feature columns (like 'cluster'). If an 'Unnamed: 0' column exists, drop it too.
columns_to_drop = ['cluster']
if 'Unnamed: 0' in df_clustered.columns:
    columns_to_drop.append('Unnamed: 0')
feature_matrix = df_clustered.drop(columns=columns_to_drop).astype(int).values

tsne = TSNE(n_components=2, random_state=42)
df_tsne = tsne.fit_transform(feature_matrix)

# -------------------------
# Step 5: Plot and Save t-SNE Visualization
# -------------------------
plt.figure(figsize=(10, 8))
plt.scatter(df_tsne[:, 0], df_tsne[:, 1], c=df_clustered['cluster'], cmap='viridis', alpha=0.6)
plt.colorbar(label='Cluster Label')
plt.title('Cluster Visualization with t-SNE')
plt.xlabel('t-SNE Component 1')
plt.ylabel('t-SNE Component 2')

plot_output_path = f"tsne_cluster_plot_{min_clus_candidate}_{eps_candidate}_{min_samples}.png"
plt.savefig(plot_output_path, dpi=300)
print(f"t-SNE plot saved to {plot_output_path}.")

current, peak = tracemalloc.get_traced_memory()
print(f"Current memory usage: {current / 1024**2:.2f} MB")
print(f"Peak memory usage: {peak / 1024**2:.2f} MB")
tracemalloc.stop()

# -------------------------
# Step 6: Write Parameters and Overall DBCV Score to File
# -------------------------
line = [min_clus_candidate, eps_candidate, min_samples, noise_count, dbcv_score]
with open("output.txt", "a") as file:
    file.write("\t".join(map(str, line)) + "\n")
print("Parameters and overall DBCV score appended to output.txt")

# -------------------------
# Step 7: Save Model Cache and Final Model
# -------------------------
# Save the HDBSCAN model object as a pickle file for future use.
model_cache_path = f"hdbscan_model_{min_clus_candidate}_{eps_candidate}_{min_samples}.pkl"
dump(clusterer, model_cache_path)
print(f"HDBSCAN model cache saved to {model_cache_path}.")
