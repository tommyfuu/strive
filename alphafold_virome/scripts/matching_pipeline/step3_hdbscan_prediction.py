import numpy as np
import pandas as pd
import hdbscan
import joblib
import matplotlib.patheffects as PathEffects
import matplotlib.pyplot as plt
from sklearn.manifold import TSNE
from datetime import datetime
import os
import warnings
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import squareform

# filter out all warnings
warnings.filterwarnings("ignore", category=RuntimeWarning, module="pyarrow")
warnings.filterwarnings("ignore", "DataFrame is highly fragmented")

# -----------------------------------------------------------------------------
# Fixed model parameters
# -----------------------------------------------------------------------------
# MODEL_FILENAME = "hdbscan_model_5_0_5_dedup_0623.pkl"
# MIN_CLUSTER_SIZE = 5
# EPS = 0
# MIN_SAMPLES = 5

def load_hdbscan_model(model_path):
    """
    Load the trained HDBSCAN model and print some attribute checks.
    Returns the loaded HDBSCAN clusterer.
    """
    print(f"Loading HDBSCAN model from {model_path}...")
    clusterer = joblib.load(model_path)
    
    print("\nChecking model attributes:")
    print("Has prediction_data_:", hasattr(clusterer, 'prediction_data_'))
    pd_data = clusterer.prediction_data_
    if hasattr(pd_data, 'raw_data'):
        print("raw_data shape:", pd_data.raw_data.shape)
    if hasattr(pd_data, 'core_distances'):
        print("core_distances shape:", pd_data.core_distances.shape)
    if hasattr(pd_data, 'cluster_tree'):
        print("cluster_tree shape:", pd_data.cluster_tree.shape)
    
    return clusterer

def preprocess_original_data(parquet_path, clusterer):
    """
    1) Read the Parquet file and identify/handle the ID column.
    2) Apply the same thresholding logic used during training: for any column not in {0,1}, convert values >= 1 to 1.
    3) Cast features to boolean, then to float64.
    4) Add back the original model labels as a 'cluster' column.
    
    Returns:
        df: a DataFrame whose feature columns are float64 (matching training raw_data) plus the 'cluster' column
        feat_cols: list of feature column names (the boolean→float64 columns)
        id_col: name of the identified ID column
    """
    print(f"Loading original data from {parquet_path}...")
    df = pd.read_parquet(parquet_path)
    cols = df.columns.tolist()

    # Step 1: Identify and handle ID column
    id_col = None
    if df.index.name and df.index.name != 'index':
        # If index has a meaningful name, use it
        id_col = df.index.name
        df = df.reset_index()
    elif 'Unnamed: 0' in cols:
        # Use 'Unnamed: 0' as ID if present
        id_col = 'Unnamed: 0'
        cols.remove('Unnamed: 0')
    else:
        # Create a new ID column from index
        id_col = 'sample_id'
        df = df.reset_index()
        df = df.rename(columns={'index': 'sample_id'})
        
    print(f"Using '{id_col}' as ID column")
    
    # Now cols contains only feature columns
    feat_cols = [c for c in df.columns if c != id_col]

    # Convert features to binary
    df[feat_cols] = (df[feat_cols] >= 1).astype(bool)
    X = df[feat_cols].astype(np.float64)
    df[feat_cols] = X

    # Add cluster labels
    df['cluster'] = clusterer.labels_

    print(f"Finished preprocessing original data. Shape: {df.shape}, feature dtype: {X.dtypes[0]}")
    return df, feat_cols, id_col

def process_new_points(new_profile_path, clusterer, feat_cols):
    """
    1) Read new_profile.csv and handle ID column.
    2) Ensure new_points has exactly the same feature columns as feat_cols; fill missing with 0, drop extras.
    3) Threshold non-{0,1} values, cast to boolean, then to float64.
    4) Run approximate_predict on new points.
    5) Map the returned indices to actual cluster labels using np.unique(clusterer.labels_[clusterer.labels_ != -1]).
    
    Returns:
        valid_data: ndarray of new points assigned to existing clusters (float64)
        valid_labels: array of assigned cluster labels (>= 0)
        noise_data: ndarray of new points predicted as noise (label == -1)
        valid_indices: index positions of valid new points in the CSV
        valid_names: actual names/IDs of valid new points
    """
    print(f"Loading new points from {new_profile_path}...")
    # new_points = pd.read_csv(new_profile_path)
    new_points = pd.read_parquet(new_profile_path)
    
    # Handle ID column
    id_col = None
    if 'Unnamed: 0' in new_points.columns:
        id_col = 'Unnamed: 0'
        sample_names = new_points['Unnamed: 0'].values
        new_points = new_points.drop(columns=['Unnamed: 0'])
    else:
        id_col = 'sample_id'
        sample_names = new_points.index.values
        
    if 'virus_id' in new_points.columns:
        id_col = 'virus_id'
        sample_names = new_points['virus_id'].values
        new_points = new_points.drop(columns=['virus_id'])
    
    # Step 2: Ensure we have all feat_cols; fill missing columns with 0
    for c in feat_cols:
        if c not in new_points.columns:
            new_points[c] = 0
    # Drop any extra columns not in feat_cols
    new_points = new_points[feat_cols]

    # Step 3: Threshold non-{0,1} columns, cast to bool, then to float64
    non_binary_new = [c for c in feat_cols if not set(new_points[c].dropna().unique()).issubset({0,1})]
    if non_binary_new:
        print("Thresholding non-binary new feature columns to {0,1}:", non_binary_new[:5], "...")
    for c in non_binary_new:
        new_points[c] = (new_points[c] >= 1).astype('uint8')

    new_points[feat_cols] = new_points[feat_cols].astype(bool)
    X_new = new_points[feat_cols].astype(np.float64).values

    # Build a mapping array: idx → actual cluster label
    unique_labels = np.unique(clusterer.labels_[clusterer.labels_ != -1])
    
    # Predict on new data
    print("\nPredicting on new data...")
    pred_idxs_new, new_strengths = hdbscan.approximate_predict(clusterer, X_new)

    mapped_new = np.array([
        unique_labels[i] if i != -1 and i < len(unique_labels) else -1
        for i in pred_idxs_new
    ])

    print("Predicted labels (mapped):", mapped_new)
    print("Prediction strengths:", new_strengths)

    # Split into valid vs noise based on mapped_new
    mask_valid = (mapped_new != -1)
    valid_data = X_new[mask_valid]
    valid_labels = mapped_new[mask_valid]
    noise_data = X_new[~mask_valid]
    valid_indices = new_points.index[mask_valid]
    valid_names = sample_names[mask_valid]

    return valid_data, valid_labels, noise_data, valid_indices, valid_names

def summarize_new_points_to_csv(clusterer, df, valid_data, valid_labels, csv_path, valid_indices, valid_names):
    """
    Build a DataFrame where each row corresponds to a unique cluster:
      - cluster: cluster ID
      - protein_super_families: comma-separated list of original-data sample names in that cluster
      - newly_matched_virus: comma-separated list of newly predicted sample names in that cluster
    Each cluster will appear only once in the output.
    
    Returns:
        dict: Dictionary containing:
            - cluster_info: Dictionary mapping cluster ID to (original_members, new_members) 
                           *** IMPORTANT: This structure is unchanged for Jaccard analysis compatibility ***
            - new_samples_data: Dictionary mapping cluster ID to new samples' feature data
    """
    # Create dictionaries to store cluster information
    cluster_info = {}
    new_samples_data = {}
    summary_data = []
    
    # Group members by cluster
    for lbl in np.unique(valid_labels):
        # Get original members
        original_members = df[df['cluster'] == lbl][df.columns[0]].tolist()
        # Get new members that matched to this cluster
        new_members_mask = valid_labels == lbl
        new_members = valid_names[new_members_mask].tolist()
        # Store new samples' feature data
        new_samples_data[lbl] = valid_data[new_members_mask]
        
        # *** CRITICAL: Keep this structure unchanged for Jaccard analysis compatibility ***
        # Store both lists separately for later use (used by jaccard_analysis_integrated)
        cluster_info[lbl] = (original_members, new_members)
        
        # Create separate columns for existing and new members (CSV output only)
        summary_data.append({
            'cluster': lbl,
            'protein_super_families': ", ".join(map(str, original_members)),
            'newly_matched_virus': ", ".join(map(str, new_members))
        })
    
    # Convert to DataFrame for CSV output
    summary_df = pd.DataFrame(summary_data)
    
    # Sort by cluster ID for better readability
    summary_df = summary_df.sort_values('cluster').reset_index(drop=True)
    
    summary_df.to_csv(csv_path, index=False)
    print(f"Saved cluster summary to {csv_path} ({len(summary_df)} unique clusters)")
    print(f"Format: cluster | protein_super_families | newly_matched_virus")
    
    # *** VERIFICATION: Print structure for debugging ***
    print(f"cluster_info structure (for Jaccard compatibility):")
    for cluster_id, (orig, new) in list(cluster_info.items())[:2]:  # Show first 2 clusters
        print(f"  Cluster {cluster_id}: ({len(orig)} original, {len(new)} new)")
    
    return {
        'cluster_info': cluster_info,  # *** Structure unchanged - Jaccard analysis will work ***
        'new_samples_data': new_samples_data
    }

def extract_nonzero_features(new_profile_path, output_path=None):
    """
    Extract non-zero features for each sample in the new_profile.csv
    
    Parameters:
    -----------
    new_profile_path : str
        Path to the new_profile.csv file
    output_path : str, optional
        Path to save the non-zero features summary. If None, saves as 'nonzero_features_summary.csv'
        
    Returns:
    --------
    pd.DataFrame: DataFrame with columns ['sample_name', 'non_zero_features']
    """
    print(f"Loading new profile data from {new_profile_path}...")
    # new_points = pd.read_csv(new_profile_path)
    # read in parquet file
    new_points = pd.read_parquet(new_profile_path)
    
    # Handle ID column
    if 'Unnamed: 0' in new_points.columns:
        sample_names = new_points['Unnamed: 0'].values
        feature_data = new_points.drop(columns=['Unnamed: 0'])
    else:
        sample_names = new_points.index.values
        feature_data = new_points

    if 'virus_id' in feature_data.columns:
        sample_names = feature_data['virus_id'].values
        feature_data = feature_data.drop(columns=['virus_id'])
    
    print(f"Processing {len(sample_names)} samples with {feature_data.shape[1]} features...")
    
    # Extract non-zero features for each sample
    nonzero_summary = []
    
    for i, sample_name in enumerate(sample_names):
        # Get the row data
        row_data = feature_data.iloc[i]
        # Find columns where value is non-zero (> 0)
        nonzero_cols = row_data[row_data > 0].index.tolist()
        
        # Join column names with commas
        nonzero_features_str = ",".join(nonzero_cols)
        
        
        nonzero_summary.append({
            'sample_name': sample_name,
            # change column name
            #'non_zero_features': nonzero_features_str,
            'protein_super_families': nonzero_features_str,
            #'feature_count': len(nonzero_cols)
            'num_of_protein': len(nonzero_cols)
        })
        
        
        # Print progress for every 100 samples
        if (i + 1) % 100 == 0 or (i + 1) == len(sample_names):
            print(f"Processed {i + 1}/{len(sample_names)} samples...")
    
    # Create DataFrame
    summary_df = pd.DataFrame(nonzero_summary)
    
    # Save to file
    if output_path is None:
        output_path = new_profile_path.replace('.csv', '_encoded_protein_superfamilies.csv')
    
    summary_df.to_csv(output_path, index=False)
    print(f"Saved non-zero features summary to {output_path}")
    print(f"Summary: {len(summary_df)} samples processed")
    
    return summary_df

def plot_default_tsne(df, feat_cols, min_cluster_size, eps, min_samples,
                      valid_data=None, valid_labels=None,
                      threshold=50, perplexity=5, random_state=42,
                      out_prefix="tsne_cluster_plot"):
    """
    Plot 2D t-SNE for non-noise original samples (colored by cluster size).
    Overlay valid new points as purple X. 
    Only shows clusters of size ≥ threshold plus any cluster that a new point belongs to.
    """
    df_clustered = df[df['cluster'] != -1]
    cluster_sizes = df_clustered['cluster'].value_counts().to_dict()
    keep_clusters = set(k for k, v in cluster_sizes.items() if v >= threshold)
    if valid_labels is not None and len(valid_labels) > 0:
        keep_clusters.update(valid_labels)
    df_kept = df_clustered[df_clustered['cluster'].isin(keep_clusters)]

    # X for t-SNE (dtype=float64)
    X = df_kept[feat_cols].values
    cluster_labels = df_kept['cluster'].values
    cluster_size_arr = df_kept['cluster'].map(cluster_sizes).values

    if valid_data is not None and len(valid_data) > 0:
        X_all = np.vstack([X, valid_data])
    else:
        X_all = X

    n_samples = X_all.shape[0]
    perp = min(perplexity, n_samples - 1)
    tsne = TSNE(n_components=2, random_state=random_state, perplexity=perp)
    coords = tsne.fit_transform(X_all)

    from matplotlib.colors import Normalize
    plt.figure(figsize=(10, 8))
    n_orig = X.shape[0]
    norm = Normalize(vmin=min(cluster_size_arr), vmax=max(cluster_size_arr))
    scatter = plt.scatter(
        coords[:n_orig, 0], coords[:n_orig, 1],
        c=cluster_size_arr,
        cmap='coolwarm_r',
        norm=norm,
        alpha=0.75
    )
    plt.colorbar(scatter, label='Cluster Size')

    if valid_data is not None and len(valid_data) > 0:
        v_coords = coords[n_orig:]
        plt.scatter(
            v_coords[:, 0], v_coords[:, 1],
            ## First change from color purple to green
            #c='#7B1FA2',
            c='#1fa246',
            marker='+', s=150, linewidths=3,
            label='New valid', alpha=0.9
        )
    
    # Get clusters that have new samples for highlighting
    clusters_with_new_samples = set(valid_labels) if valid_labels is not None and len(valid_labels) > 0 else set()
    
    unique_labels_tsne = np.unique(cluster_labels)
    for lbl in unique_labels_tsne:
        pts = coords[:n_orig][cluster_labels == lbl]
        if len(pts) == 0:
            continue
        centroid = pts.mean(axis=0)
        # Use green color for clusters with new samples, black otherwise
        label_color = '#1fa246' if lbl in clusters_with_new_samples else 'black'
        plt.text(
            centroid[0], centroid[1], str(lbl),
            fontsize=14, color=label_color,
            ha='center', va='center', weight='bold',
            path_effects=[PathEffects.withStroke(linewidth=3, foreground='white')],
            zorder=1
        )

    plt.title(f'Cluster Visualization with t-SNE (size ≥ {threshold})')
    plt.xlabel('t-SNE Component 1')
    plt.ylabel('t-SNE Component 2')
    plt.legend(loc='best')
    plt.tight_layout()

    current_date = datetime.now().strftime("%Y%m%d")
    filename = f"{out_prefix}_{min_cluster_size}_{eps}_{min_samples}_thr{threshold}_{current_date}.png"
    plt.savefig(filename, dpi=300)
    plt.show()
    print(f"Saved t-SNE plot to {filename}")

def jaccard_analysis_integrated(df, feat_cols, id_col, cluster_id, 
                               min_cluster_size, eps, min_samples,
                               new_samples=None, output_dir="./", figure_size=(12, 8)):
    """
    Integrated Jaccard similarity analysis for HDBSCAN pipeline
    
    Parameters:
    -----------
    df : pd.DataFrame
        Main dataframe with clustering results (must have 'cluster' column)
    feat_cols : list
        List of feature column names
    id_col : str  
        Name of the ID column
    cluster_id : int
        Cluster ID to analyze
    min_cluster_size, eps, min_samples : int
        Clustering parameters for output naming
    new_samples : tuple, optional
        Tuple of (new_sample_names, new_sample_data) for highlighting in dendrogram
    output_dir : str, default "./"
        Directory to save outputs
    figure_size : tuple, default (12, 8)
        Figure size for the dendrogram
        
    Returns:
    --------
    dict : Dictionary containing results or None if cluster not found
    """
    
    print(f"\n=== Starting Jaccard Analysis for Cluster {cluster_id} ===")
    
    # Create output directory if it doesn't exist
    os.makedirs(output_dir, exist_ok=True)
    
    # 1. Filter for specific cluster
    cluster_data = df[df['cluster'] == cluster_id]
    
    if cluster_data.empty:
        print(f"No data found for cluster {cluster_id}")
        return None
    
    print(f"Found {len(cluster_data)} samples in cluster {cluster_id}")
    
    # 2. Get IDs and create subset matrix
    ids = cluster_data[id_col].tolist()
    submat = cluster_data[feat_cols]
    
    # If we have new samples, add them to the analysis
    new_sample_names = []
    if new_samples is not None:
        new_names, new_data = new_samples
        # Add new samples to the data
        submat = pd.concat([
            submat,
            pd.DataFrame(new_data, columns=feat_cols, index=new_names)
        ])
        ids.extend(new_names)
        new_sample_names = new_names
        print(f"Added {len(new_names)} new samples to the analysis")
    
    print(f"Creating binary matrix with {len(ids)} samples and {len(feat_cols)} features...")
    
    # 3. Convert to binary matrix (should already be boolean from main script)
    bin_mat = submat.astype(int)
    
    # 4. Calculate Jaccard similarity matrix
    print("Calculating Jaccard similarity matrix...")
    
    # Calculate intersection (dot product)
    intersection = np.dot(bin_mat.values, bin_mat.values.T)
    
    # Calculate row sums (number of 1s in each row)
    row_sums = np.sum(bin_mat.values, axis=1)
    
    # Calculate union using inclusion-exclusion principle
    union = row_sums[:, np.newaxis] + row_sums[np.newaxis, :] - intersection
    
    # Calculate Jaccard similarity
    jaccard_mat = np.divide(intersection, union, 
                           out=np.zeros_like(intersection, dtype=float), 
                           where=union!=0)
    
    # Set diagonal to 1 (self-similarity)
    np.fill_diagonal(jaccard_mat, 1)
    
    # Handle NaN values (set to 0)
    jaccard_mat = np.nan_to_num(jaccard_mat, nan=0.0)
    
    # 5. Create pairwise comparisons DataFrame
    print("Creating pairwise comparisons...")
    pairs_data = []
    n = len(ids)
    
    for i in range(n):
        for j in range(i + 1, n):  # Only upper triangle (i < j)
            pairs_data.append({
                'genome1': ids[i],
                'genome2': ids[j],
                'jaccard': jaccard_mat[i, j],
                'comparison_type': 'existing-existing' if ids[i] not in new_sample_names and ids[j] not in new_sample_names else
                                 'new-new' if ids[i] in new_sample_names and ids[j] in new_sample_names else
                                 'existing-new'
            })
    
    jaccard_pairs = pd.DataFrame(pairs_data)
    print(f"Created {len(jaccard_pairs)} pairwise comparisons")
    
    # Show summary statistics by comparison type
    if not jaccard_pairs.empty:
        for comp_type in jaccard_pairs['comparison_type'].unique():
            subset = jaccard_pairs[jaccard_pairs['comparison_type'] == comp_type]
            print(f"\n{comp_type} comparisons:")
            print(f"  Range: {subset['jaccard'].min():.3f} - {subset['jaccard'].max():.3f}")
            print(f"  Mean: {subset['jaccard'].mean():.3f}")
    
    # 6. Hierarchical clustering and dendrogram
    print("Performing hierarchical clustering...")
    
    # Convert similarity to distance
    distance_matrix = 1 - jaccard_mat
    
    # Convert to condensed distance matrix for scipy
    condensed_dist = squareform(distance_matrix, checks=False)
    
    # Perform hierarchical clustering (average linkage)
    linkage_matrix = linkage(condensed_dist, method='average')
    
    # 7. Create dendrogram
    print("Creating dendrogram...")
    
    # Determine appropriate figure size based on number of samples
    n_samples = len(ids)
    if n_samples > 50:
        fig_width = max(12, n_samples * 0.2)
        fig_height = 8
    else:
        fig_width, fig_height = figure_size
    
    plt.figure(figsize=(fig_width, fig_height))
    
    # Adjust font size based on number of samples
    label_font_size = max(6, min(10, 200 // n_samples))
    
    # Create color list for labels - purple for new samples, black for existing
    label_colors = ['#7B1FA2' if id in new_sample_names else 'black' for id in ids]
    
    # Plot dendrogram with all branches visible
    dendro_result = dendrogram(linkage_matrix, 
               labels=ids,
               orientation='left',
               leaf_rotation=0,
               leaf_font_size=label_font_size,
               color_threshold=0,  # This ensures all branches are colored
               above_threshold_color='#0053D6',
               leaf_label_func=lambda x: '{}'.format(ids[x]),
               no_labels=False,  # Show all labels
               show_leaf_counts=False)  # Don't show leaf counts
    
    # Color the labels after plotting
    ax = plt.gca()
    labels = ax.get_yticklabels()
    for i, label in enumerate(labels):
        label.set_color(label_colors[dendro_result['leaves'][i]])
    
    plt.title(f"Cluster {cluster_id}: Genome-Genome Jaccard Dendrogram", fontsize=14)
    plt.xlabel('1 - Jaccard Similarity', fontsize=12)
    plt.ylabel('Genome', fontsize=12)
    
    # Add legend for new samples if any exist
    if new_sample_names:
        from matplotlib.lines import Line2D
        legend_elements = [
            Line2D([0], [0], color='black', label='Existing samples', marker='|'),
            Line2D([0], [0], color='#7B1FA2', label='New samples', marker='|')
        ]
        plt.legend(handles=legend_elements, loc='lower right')
    
    plt.tight_layout()
    
    # 8. Save outputs with consistent naming
    current_date = datetime.now().strftime("%Y%m%d")
    base_name = f"cluster{cluster_id}_jaccard_{min_cluster_size}_{eps}_{min_samples}_{current_date}"
    
    # Save dendrogram
    dendrogram_path = f"{output_dir}/{base_name}_dendrogram.png"
    plt.savefig(dendrogram_path, dpi=300, bbox_inches='tight')
    print(f"Dendrogram saved to {dendrogram_path}")
    plt.close()

    # Save leaf node order (from top to bottom in the dendrogram)
    leaf_order = dendro_result['leaves']
    ordered_ids = [ids[i] for i in leaf_order[::-1]]
    
    # Create DataFrame with leaf order and sample type
    leaf_order_df = pd.DataFrame({
        'position': range(1, len(ordered_ids) + 1),
        'sample_id': ordered_ids,
        'sample_type': ['new' if id in new_sample_names else 'existing' for id in ordered_ids]
    })
    
    leaf_order_path = f"{output_dir}/{base_name}_leaf_order.csv"
    leaf_order_df.to_csv(leaf_order_path, index=False)
    print(f"Leaf node order saved to {leaf_order_path}")

    # Save pairwise comparisons
    pairs_path = f"{output_dir}/{base_name}_pairwise.csv"
    jaccard_pairs.to_csv(pairs_path, index=False)
    print(f"Pairwise comparisons saved to {pairs_path}")
    
    # Save Jaccard matrix
    jaccard_df = pd.DataFrame(jaccard_mat, index=ids, columns=ids)
    matrix_path = f"{output_dir}/{base_name}_matrix.csv"
    jaccard_df.to_csv(matrix_path)
    print(f"Jaccard matrix saved to {matrix_path}")
    
    # Return results
    results = {
        'jaccard_matrix': jaccard_mat,
        'jaccard_pairs': jaccard_pairs,
        'linkage_matrix': linkage_matrix,
        'ids': ids,
        'new_samples': new_sample_names,
        'files': {
            'dendrogram': dendrogram_path,
            'pairwise': pairs_path,
            'matrix': matrix_path,
            'leaf_order': leaf_order_path
        }
    }
    
    print(f"=== Jaccard Analysis Complete for Cluster {cluster_id} ===\n")
    return results

def load_data_for_jaccard_analysis(matrix_path, cluster_summary_path, target_cluster):
    """
    Load data specifically for Jaccard analysis from separate files
    
    Parameters:
    -----------
    matrix_path : str
        Path to presence_absence_matrix.parquet
    cluster_summary_path : str  
        Path to cluster summary CSV
    target_cluster : int
        Target cluster ID to analyze
        
    Returns:
    --------
    tuple : (filtered_df, feat_cols, id_col) or (None, None, None) if cluster not found
    """
    print(f"Loading presence-absence matrix from {matrix_path}...")
    df_matrix = pd.read_parquet(matrix_path)
    print(f"Matrix loaded. Shape: {df_matrix.shape}")
    
    print(f"Loading cluster summary from {cluster_summary_path}...")
    cluster_summary = pd.read_csv(cluster_summary_path)
    print(f"Cluster summary loaded. Shape: {cluster_summary.shape}")
    
    # Extract target cluster sample IDs
    target_row = cluster_summary[cluster_summary['cluster'] == target_cluster]
    if target_row.empty:
        print(f"No data found for cluster {target_cluster} in summary file")
        return None, None, None
    
    sample_ids_str = target_row['AllSampleIDs'].iloc[0]
    sample_ids = [id.strip() for id in sample_ids_str.split(',')]
    print(f"Found {len(sample_ids)} sample IDs for cluster {target_cluster}")
    
    # Check ID column name (should be 'Unnamed: 0' based on your data structure)
    id_col = 'Unnamed: 0'
    if id_col not in df_matrix.columns:
        print(f"Warning: Expected ID column '{id_col}' not found")
        print(f"Available columns: {list(df_matrix.columns[:5])}...")
        # Try to find the ID column  
        possible_id_cols = [col for col in df_matrix.columns if 'unnamed' in col.lower() or 'id' in col.lower()]
        if possible_id_cols:
            id_col = possible_id_cols[0]
            print(f"Using '{id_col}' as ID column")
        else:
            print("No suitable ID column found")
            return None, None, None
    
    # Get available IDs and find matches
    available_ids = df_matrix[id_col].tolist()
    matched_ids = [id for id in sample_ids if id in available_ids]
    
    print(f"Matched {len(matched_ids)} out of {len(sample_ids)} sample IDs")
    if len(matched_ids) == 0:
        print("No matching sample IDs found between cluster summary and matrix")
        return None, None, None
    
    # Filter matrix for these samples
    filtered_df = df_matrix[df_matrix[id_col].isin(matched_ids)].copy()
    feat_cols = [col for col in df_matrix.columns if col != id_col]
    
    print(f"Filtered matrix shape: {filtered_df.shape}")
    print(f"Number of feature columns: {len(feat_cols)}")
    
    filtered_df['cluster'] = target_cluster

    
    # Verify all samples got cluster assignments
    unassigned = filtered_df['cluster'].isna().sum()
    if unassigned > 0:
        print(f"Warning: {unassigned} samples couldn't be assigned to clusters")
    else:
        print(f"Successfully assigned cluster information to all {len(filtered_df)} samples")
    
    # Show cluster distribution
    cluster_counts = filtered_df['cluster'].value_counts()
    print(f"Cluster distribution: {dict(cluster_counts)}")
    
    # Convert to boolean for Jaccard distance (like the original code)
    filtered_df[feat_cols] = (filtered_df[feat_cols] >= 1).astype(bool)
    print("Converted feature columns to boolean for Jaccard distance.")
    
    return filtered_df, feat_cols, id_col


def step3_hdbscan_prediction(model_path, new_profile, original_data, min_cluster_size, eps, min_samples, tsne_threshold,
                            run_jaccard='false', extract_nonzero='false'):
    """
    Main function to run HDBSCAN prediction and analysis
    """
    
    # Optional: Extract non-zero features first if requested
    os.makedirs("./pipeline_products/step3_hdbscan_prediction", exist_ok=True)
    if extract_nonzero.lower() == 'true':
        print("=== Extracting Non-Zero Features ===")
        # nonzero_output_path = args.nonzero_output
        # if nonzero_output_path is None:
        #     nonzero_output_path = args.new_profile.replace('.csv', '_nonzero_features.csv')
        
        # nonzero_summary = extract_nonzero_features(args.new_profile, f'{args.output_dir}/nonzero_features_summary.csv')
        nonzero_summary = extract_nonzero_features(new_profile, 'nonzero_features_summary.csv')
        print("Non-zero features extraction completed.\n")

    # 1) Load the HDBSCAN model
    # model_path = os.path.join(args.model_dir, MODEL_FILENAME)
    clusterer = load_hdbscan_model(model_path)

    # 2) Preprocess the original dataset so features align exactly as during training
    original_df, feat_cols, id_col = preprocess_original_data(original_data, clusterer)

    # 3) Process new points using the same feat_cols
    print("\nProcessing new points...")
    valid_data, valid_labels, noise_data, valid_indices, valid_names = process_new_points(
        new_profile, clusterer, feat_cols
    )

    # 4) Save summary CSV for valid new points (ONLY CALL ONCE)
    # summary_output_path = f'{args.output_dir}/new_points_summary.csv'
    summary_output_path = f'new_points_summary.csv'
    summary_results = None  # Initialize
    
    if valid_data is not None and len(valid_data) > 0:
        summary_results = summarize_new_points_to_csv(
            clusterer, original_df,
            valid_data, valid_labels,
            csv_path=summary_output_path,
            valid_indices=valid_indices,
            valid_names=valid_names
        )
    else:
        print("No valid new points to summarize (all predicted as noise).")

    # 5) Generate t-SNE visualization if there are valid points
    if valid_data is None or len(valid_data) == 0:
        print("All new points are predicted as noise. Skipping t-SNE visualization.")
    else:
        plot_default_tsne(
            original_df,
            feat_cols,
            min_cluster_size, eps, min_samples,
            valid_data=valid_data,
            valid_labels=valid_labels,
            threshold=tsne_threshold,
            out_prefix= "tsne_cluster_plot"
        )

    # 6) Run Jaccard analysis if requested
    if run_jaccard.lower() == 'true':
        if summary_results is not None:  # Reuse results from step 4
            
            # Process each cluster that has new samples
            for cluster_id, (original_members, new_members) in summary_results['cluster_info'].items():
                print(f"\n=== Processing Cluster {cluster_id} ===")
                print(f"Original members: {len(original_members)}")
                print(f"New members: {len(new_members)}")
                
                # Get new samples data for this cluster
                new_samples_data = summary_results['new_samples_data'][cluster_id]
                
                # Run Jaccard analysis with new samples highlighted
                jaccard_results = jaccard_analysis_integrated(
                    original_df, 
                    feat_cols,
                    id_col,
                    cluster_id,
                    # MIN_CLUSTER_SIZE,
                    # EPS,
                    # MIN_SAMPLES,
                    min_cluster_size,
                    eps,
                    min_samples,
                    new_samples=(new_members, new_samples_data),
                    # output_dir=args.output_dir
                    output_dir="./",
                )
                
                if jaccard_results:
                    print(f"Completed Jaccard analysis for cluster {cluster_id}")
                    # print(f"Files saved in: {args.output_dir}")
                else:
                    print(f"Jaccard analysis failed for cluster {cluster_id}")
        else:
            print("\nNo valid new points to analyze. Skipping Jaccard analysis.")

    print("Done! Check the output CSV and any generated plots.")

# -----------------------------------------------------------------------------
# MAIN SCRIPT
# -----------------------------------------------------------------------------
if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description='Predict clusters for new samples using HDBSCAN approximate_predict')
    parser.add_argument('--new_profile', default='/home2/cf497/Alphafold_virome/pipeline_products/step2_viral_profile/virus_id_new_virus_001.parquet',
                        help='Path to new virome profile file (Parquet format)')
    # parser.add_argument('--new_profile', default='/home2/cf497/Alphafold_virome/source_data/cluster_164_159_samples_epi0.csv',
    #                     help='Path to new virome profile file (Parquet format)')
    parser.add_argument('--model_path', default='/home2/cf497/Alphafold_virome/source_data/hdbscan_model_5_0_5_dedup_0623.pkl',
                        help='the HDBSCAN model file path')
    # parser.add_argument('--output_summary', default='new_points_summary.csv',
    #                     help='Filename to save prediction summary (CSV)')
    # parser.add_argument('--output_dir', default='/home2/cf497/Alphafold_virome/pipeline_products/step3_hdbscan_prediction',
    #                     help='Directory to save output files')
    parser.add_argument('--tsne_threshold', type=int, default=50,
                        help='Cluster size threshold for t-SNE visualization')
    parser.add_argument('--min_cluster_size', type=int, default=5, help='Minimum cluster size for HDBSCAN')
    parser.add_argument('--eps', type=float, default=0, help='Epsilon parameter for HDBSCAN')
    parser.add_argument('--min_samples', type=int, default=5, help='Minimum samples parameter for HDBSCAN')
    parser.add_argument('--original_data', default='/home2/chl4034/0609_parquetfile/presence_absence_dedup_oneliner.parquet',
                        help='Path to the original Parquet file used for training')
    
    # Add new arguments for Jaccard analysis
    parser.add_argument('--run_jaccard', type=str, default='True',
                        help='Run Jaccard similarity analysis')
    parser.add_argument('--jaccard_clusters', type=str, default=None,
                        help='Cluster ID to analyze (e.g., "196")')
    # parser.add_argument('--jaccard_output_dir', default='./jaccard_analysis',
    #                     help='Directory to save Jaccard analysis outputs')
    
    # Add new arguments for alternative Jaccard analysis method
    # parser.add_argument('--matrix_path', default='/home2/chl4034/0609_parquetfile/presence_absence_matrix_new.fixed.parquet',
    #                     help='Path to presence_absence_matrix.parquet for Jaccard analysis')
    # parser.add_argument('--cluster_summary_path', default='/home2/cf497/Alphafold_virome/pipeline_products/step3_hdbscan_prediction/cluster_summary.csv',
    #                     help='Path to cluster summary CSV for Jaccard analysis')
    
    # Add argument for extracting non-zero features
    parser.add_argument('--extract_nonzero', type=str, default='False',
                        help='Extract non-zero features from new_profile.csv')
    # parser.add_argument('--nonzero_output', default='/home2/cf497/Alphafold_virome/pipeline_products/step3_hdbscan_prediction/nonzero_features_summary.csv',
    #                     help='Output path for non-zero features summary')
    
    args = parser.parse_args()
    step3_hdbscan_prediction(args.model_path, args.new_profile, args.original_data,
                            args.min_cluster_size, args.eps, args.min_samples,
                            args.tsne_threshold,
                            run_jaccard=args.run_jaccard,
                            extract_nonzero=args.extract_nonzero)
                            

# def step3_hdbscan_prediction(args):
#     """
#     Main function to run HDBSCAN prediction and analysis
#     """
    
#     # Optional: Extract non-zero features first if requested
#     if args.extract_nonzero.lower() == 'true':
#         print("=== Extracting Non-Zero Features ===")
#         # nonzero_output_path = args.nonzero_output
#         # if nonzero_output_path is None:
#         #     nonzero_output_path = args.new_profile.replace('.csv', '_nonzero_features.csv')
        
#         nonzero_summary = extract_nonzero_features(args.new_profile, f'{args.output_dir}/nonzero_features_summary.csv')
#         print("Non-zero features extraction completed.\n")

#     # 1) Load the HDBSCAN model
#     # model_path = os.path.join(args.model_dir, MODEL_FILENAME)
#     clusterer = load_hdbscan_model(args.model_path)

#     # 2) Preprocess the original dataset so features align exactly as during training
#     original_df, feat_cols, id_col = preprocess_original_data(args.original_data, clusterer)

#     # 3) Process new points using the same feat_cols
#     print("\nProcessing new points...")
#     valid_data, valid_labels, noise_data, valid_indices, valid_names = process_new_points(
#         args.new_profile, clusterer, feat_cols
#     )

#     # 4) Save summary CSV for valid new points (ONLY CALL ONCE)
#     summary_output_path = f'{args.output_dir}/new_points_summary.csv'
#     summary_results = None  # Initialize
    
#     if valid_data is not None and len(valid_data) > 0:
#         summary_results = summarize_new_points_to_csv(
#             clusterer, original_df,
#             valid_data, valid_labels,
#             csv_path=summary_output_path,
#             valid_indices=valid_indices,
#             valid_names=valid_names
#         )
#     else:
#         print("No valid new points to summarize (all predicted as noise).")

#     # 5) Generate t-SNE visualization if there are valid points
#     if valid_data is None or len(valid_data) == 0:
#         print("All new points are predicted as noise. Skipping t-SNE visualization.")
#     else:
#         plot_default_tsne(
#             original_df,
#             feat_cols,
#             # MIN_CLUSTER_SIZE, EPS, MIN_SAMPLES,
#             args.min_cluster_size, args.eps, args.min_samples,
#             valid_data=valid_data,
#             valid_labels=valid_labels,
#             threshold=args.tsne_threshold,
#             out_prefix=os.path.join(args.output_dir, "tsne_cluster_plot")
#         )

#     # 6) Run Jaccard analysis if requested
#     if args.run_jaccard.lower() == 'true':
#         if summary_results is not None:  # Reuse results from step 4
            
#             # Process each cluster that has new samples
#             for cluster_id, (original_members, new_members) in summary_results['cluster_info'].items():
#                 print(f"\n=== Processing Cluster {cluster_id} ===")
#                 print(f"Original members: {len(original_members)}")
#                 print(f"New members: {len(new_members)}")
                
#                 # Get new samples data for this cluster
#                 new_samples_data = summary_results['new_samples_data'][cluster_id]
                
#                 # Run Jaccard analysis with new samples highlighted
#                 jaccard_results = jaccard_analysis_integrated(
#                     original_df, 
#                     feat_cols,
#                     id_col,
#                     cluster_id,
#                     # MIN_CLUSTER_SIZE,
#                     # EPS,
#                     # MIN_SAMPLES,
#                     args.min_cluster_size,
#                     args.eps,
#                     args.min_samples,
#                     new_samples=(new_members, new_samples_data),
#                     output_dir=args.output_dir
#                 )
                
#                 if jaccard_results:
#                     print(f"Completed Jaccard analysis for cluster {cluster_id}")
#                     print(f"Files saved in: {args.output_dir}")
#                 else:
#                     print(f"Jaccard analysis failed for cluster {cluster_id}")
#         else:
#             print("\nNo valid new points to analyze. Skipping Jaccard analysis.")

#     print("Done! Check the output CSV and any generated plots.")