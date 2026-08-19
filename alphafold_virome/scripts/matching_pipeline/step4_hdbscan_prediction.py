"""
================================================================================
HDBSCAN PREDICTION SCRIPT - FINAL VERSION (ANNOTATED FOR CODE REVIEW)
================================================================================

MAJOR CHANGES FROM step3_hdbscan_prediction_0201.py:

    [CHANGE-1] CLI block 1559-1588; subs at 682, 722, 836, 961, 1268,
               1643, 1782, 1845
                          Cluster-name support end-to-end.
                          New --cluster_name_csv arg; cluster_id_to_name
                          plumbed through every plotting / CSV function;
                          new "cluster_name" column in summary CSV.
                          (consolidates legacy ADD 1, 2, 3, 5, 7, 9, 10, 12,
                           14, 15, 17, 22)

    [CHANGE-2] Lines 1608-1619
                          Date-suffixed output base directory.
                          Outputs now land in {output_dir}_{YYYYMMDD}/.
                          (legacy ADD 11)

    [CHANGE-3] CLI block 1566-1575; use site 1658-1666
                          New --skip_default_tsne CLI flag.
                          Lets the pipeline skip the slow global t-SNE step.
                          (legacy ADD 9, 13)

    [CHANGE-4] Function banner 945-961; sub-marks at 1026, 1087, 1144, 1156
                          New-virus t-SNE plot polish in
                          plot_individual_virus_tsne().
                          Figsize (9,6) landscape, tight margins, perplexity
                          20 / seed 123, legend moved below plot (ncol=2),
                          centroid uses short cluster name with va='bottom'
                          (font 12), axis font 13 + labelpad, tick_params,
                          pad_inches=0.05, switched to fig/ax API.
                          (legacy ADD 6, 16, 17, 18, 20, 21, 22, 23, 24, 25,
                           26, 27, 28, 30)

    [CHANGE-5] Function banner 831-836; sub-mark at 924
                          Default t-SNE plot polish in plot_default_tsne().
                          Removed cluster-ID number labels on plot, removed
                          title, frameon=False, axis font 16.
                          (legacy ADD 4, 27, 29)

    [CHANGE-6] Block 1414-1468 (inside jaccard_analysis_integrated)
                          Jaccard dendrogram polish.
                          Filenames use cluster name, no title, bigger leaf
                          font, frameon=False, legend at 'upper left'.
                          (legacy ADD 8, 19)

KEY DIFFERENCES FROM 0201:
    [check] Cluster names everywhere (needs cluster_majority_name.csv)
    [check] Per-run output directories with date suffix
    [check] Optional default t-SNE (saves ~8 min per run)
    [check] Publication-ready figure styling for both default and
            per-virus t-SNE plots and for Jaccard dendrograms

QUICK START:
    python step3_hdbscan_prediction_final_annotated.py \\
        --new_profile data.parquet \\
        --cluster_name_csv cluster_majority_name.csv \\
        --max_jaccard_distance 0.75 \\
        [--skip_default_tsne]

NEW REQUIRED INPUT (vs 0201):
    - cluster_majority_name.csv     must be packaged with the model release.
                                    Maps HDBSCAN cluster IDs to
                                    "Order . Family . Genus" style names
                                    (e.g. "Caudovirales . Myoviridae .
                                    Tequatrovirus" or "Caudovirales-21" for
                                    Unspecified taxa).

TESTING CHECKLIST:
    [ ] Confirm cluster_majority_name.csv is present at --cluster_name_csv
    [ ] Verify outputs land in {output_dir}_{date}/
    [ ] Per-virus t-SNE plots show named clusters in legend
    [ ] --skip_default_tsne short-circuits the slow global t-SNE step
    [ ] new_points_summary.csv contains a cluster_name column

================================================================================
NOTE: Inline annotations below use the banner format
    # ====================================================================
    # [CHANGE-N] short title
    # Purpose: ...
    # ====================================================================
    ... code ...
    # ========== END [CHANGE-N] ==========

When a single CHANGE touches many scattered lines (typical for figure-style
tweaks), each individual touch keeps a lighter inline marker:
    # [CHANGE-N / sub: ...]
================================================================================
"""

from pathlib import Path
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
MIN_CLUSTER_SIZE = 5
EPS = 0
MIN_SAMPLES = 5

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
    
    # ========== DEBUG: Print cluster tree lambda thresholds ==========
    print("\n" + "="*60)
    print("[DEBUG] CLUSTER TREE LAMBDA THRESHOLDS")
    print("="*60)
    
    # condensed_tree_ is a CondensedTree object, use .to_pandas() or ._data
    condensed_tree = clusterer.condensed_tree_
    print(f"condensed_tree_ type: {type(condensed_tree)}")
    
    # Try to get the underlying data
    if hasattr(condensed_tree, 'to_pandas'):
        tree_df = condensed_tree.to_pandas()
    elif hasattr(condensed_tree, '_data'):
        tree_df = pd.DataFrame(condensed_tree._data)
    else:
        print("Cannot access condensed tree data, skipping...")
        tree_df = None
    
    if tree_df is not None:
        print(f"Columns: {list(tree_df.columns)}")
        print(f"First few rows:\n{tree_df.head()}")
        
        # Find cluster birth lambdas (when a cluster first appears as a child)
        # Clusters have child >= n_samples (points are 0 to n_samples-1)
        n_samples = pd_data.raw_data.shape[0]
        
        # Use correct column names (may be 'child' or 'child_id' etc)
        child_col = 'child' if 'child' in tree_df.columns else tree_df.columns[1]
        lambda_col = 'lambda_val' if 'lambda_val' in tree_df.columns else tree_df.columns[2]
        
        cluster_rows = tree_df[tree_df[child_col] >= n_samples]
        
        print(f"\nTotal points in model: {n_samples}")
        print(f"Total clusters found: {len(set(cluster_rows[child_col]))}")
        
        if len(cluster_rows) > 0:
            # Birth lambda = minimum lambda where cluster appears
            cluster_birth = cluster_rows.groupby(child_col)[lambda_col].min()
            print(f"\nCluster birth lambda stats:")
            print(f"  Min lambda (earliest birth): {cluster_birth.min():.6f}")
            print(f"  Max lambda (latest birth):   {cluster_birth.max():.6f}")
            print(f"  Mean lambda: {cluster_birth.mean():.6f}")
            print(f"  Median lambda: {cluster_birth.median():.6f}")
            
            # Show a few specific clusters
            print(f"\nSample cluster birth lambdas (first 10):")
            for cluster_id, birth_lambda in list(cluster_birth.items())[:10]:
                # Map to actual cluster label (0-indexed)
                actual_label = clusterer.prediction_data_.cluster_map.get(cluster_id, 'N/A')
                print(f"  Cluster internal_id={cluster_id} (label={actual_label}): birth_lambda={birth_lambda:.6f}")
            
            # Look specifically at clusters 45 and 46 if they exist
            print(f"\n--- Clusters of interest (45, 46, 104) ---")
            for target_label in [45, 46, 104]:
                # Find internal cluster ID for this label
                for internal_id, label in clusterer.prediction_data_.cluster_map.items():
                    if label == target_label:
                        if internal_id in cluster_birth.index:
                            print(f"  Cluster {target_label}: birth_lambda={cluster_birth[internal_id]:.6f}")
                        break
        
        # Also show max_lambdas (cluster stability)
        if hasattr(pd_data, 'max_lambdas'):
            print(f"\nmax_lambdas (cluster stability):")
            max_lambdas = pd_data.max_lambdas
            print(f"  Type: {type(max_lambdas)}")
            if isinstance(max_lambdas, dict):
                print(f"  Number of clusters: {len(max_lambdas)}")
                # Show max_lambdas for clusters 45, 46, 104
                for target_label in [45, 46, 104]:
                    for internal_id, label in clusterer.prediction_data_.cluster_map.items():
                        if label == target_label:
                            if internal_id in max_lambdas:
                                print(f"  Cluster {target_label} (internal {internal_id}): max_lambda={max_lambdas[internal_id]:.6f}")
                            break
            else:
                print(f"  Shape: {max_lambdas.shape}")
                print(f"  Min: {max_lambdas.min():.6f}")
                print(f"  Max: {max_lambdas.max():.6f}")
    
    print("="*60 + "\n")
    # ========== END DEBUG ==========
    
    return clusterer

def load_input_file(file_path):
    """
    Load input file (CSV or Parquet) and return DataFrame.
    
    Parameters:
    -----------
    file_path : str
        Path to input file (CSV or Parquet)
        
    Returns:
    --------
    pd.DataFrame
        Loaded DataFrame
    """
    if file_path.endswith('.parquet'):
        print(f"Loading Parquet file: {file_path}")
        df = pd.read_parquet(file_path)
    elif file_path.endswith('.csv'):
        print(f"Loading CSV file: {file_path}")
        df = pd.read_csv(file_path)
    else:
        # Try to detect format from file extension or try both
        print(f"Unknown file format, trying Parquet first: {file_path}")
        try:
            df = pd.read_parquet(file_path)
        except:
            print("Parquet failed, trying CSV...")
            df = pd.read_csv(file_path)
    return df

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

# -----------------------------------------------------------------------------
# NEW FEATURE: Jaccard Distance Vectorized Calculation
# -----------------------------------------------------------------------------

def calculate_jaccard_distances_vectorized(input_virus_vec, training_vectors):
    """
    Calculate Jaccard distances between input virus and all training viruses using vectorized operations.
    
    Parameters:
    -----------
    input_virus_vec : np.array
        Feature vector of the input virus (1D array)
    training_vectors : np.array
        Feature vectors of all training viruses (2D array: n_samples x n_features)
        
    Returns:
    --------
    np.array
        Array of Jaccard distances (1D array of length n_samples)
    """
    # Convert to boolean for bitwise operations
    input_bool = input_virus_vec.astype(bool)
    training_bool = training_vectors.astype(bool)
    
    # Calculate intersection for each training virus (vectorized)
    # input_bool is broadcasted across all rows of training_bool
    intersection = np.sum(input_bool & training_bool, axis=1)
    
    # Calculate union for each training virus (vectorized)
    union = np.sum(input_bool | training_bool, axis=1)
    
    # Calculate Jaccard similarity
    # Avoid division by zero: where union == 0, set similarity to 0 (distance = 1)
    jaccard_similarity = np.divide(
        intersection,
        union,
        out=np.zeros_like(intersection, dtype=float),
        where=union != 0
    )
    
    # Jaccard distance = 1 - similarity
    jaccard_distance = 1.0 - jaccard_similarity
    
    return jaccard_distance

def batch_jaccard_distances(input_vectors, reference_vectors):
    """
    Calculate Jaccard distances between multiple input vectors and multiple reference vectors.
    Optimized using matrix operations for better performance.
    
    Parameters:
    -----------
    input_vectors : np.array, shape (n_input, n_features)
        Multiple input feature vectors
    reference_vectors : np.array, shape (n_ref, n_features)
        Multiple reference feature vectors
        
    Returns:
    --------
    distances : np.array, shape (n_input, n_ref)
        Distance matrix where distances[i,j] = jaccard_distance(input[i], reference[j])
    """
    # Convert to boolean for bitwise operations
    input_bool = input_vectors.astype(bool)
    ref_bool = reference_vectors.astype(bool)
    
    # Use broadcasting to compute intersection and union matrices
    # input_bool[:, np.newaxis, :] -> (n_input, 1, n_features)
    # ref_bool[np.newaxis, :, :] -> (1, n_ref, n_features)
    # Result shapes: (n_input, n_ref, n_features) -> sum over axis 2 -> (n_input, n_ref)
    intersection = np.sum(input_bool[:, np.newaxis, :] & ref_bool[np.newaxis, :, :], axis=2)
    union = np.sum(input_bool[:, np.newaxis, :] | ref_bool[np.newaxis, :, :], axis=2)
    
    # Calculate Jaccard similarity matrix
    jaccard_similarity = np.divide(
        intersection,
        union,
        out=np.zeros_like(intersection, dtype=float),
        where=union != 0
    )
    
    # Jaccard distance = 1 - similarity
    jaccard_distance = 1.0 - jaccard_similarity
    
    return jaccard_distance

# -----------------------------------------------------------------------------
# NEW FUNCTION: Find Top N Nearest Clusters
# -----------------------------------------------------------------------------

def find_top_n_nearest_clusters(new_virus_vec, training_data, original_labels, n=5):
    """
    Find the top N clusters with minimum average Jaccard distance to the new virus.
    
    Parameters:
    -----------
    new_virus_vec : np.array
        Feature vector of the new virus (1D array)
    training_data : np.array
        Training data matrix (n_samples x n_features)
    original_labels : np.array
        Cluster labels for training data
    n : int, default=5
        Number of top clusters to return
        
    Returns:
    --------
    list of tuples
        List of (cluster_id, avg_distance) sorted by distance (ascending)
    """
    # Get all non-noise clusters
    all_clusters = np.unique(original_labels[original_labels != -1])
    
    cluster_distances = []
    
    # Compute average Jaccard distance for each cluster
    for cluster_id in all_clusters:
        cluster_mask = (original_labels == cluster_id)
        cluster_points = training_data[cluster_mask]
        
        # Compute Jaccard distances to all points in this cluster
        distances_to_cluster = calculate_jaccard_distances_vectorized(
            new_virus_vec, cluster_points
        )
        avg_distance = np.mean(distances_to_cluster)
        cluster_distances.append((cluster_id, avg_distance))
    
    # Sort by average distance and return top N
    cluster_distances.sort(key=lambda x: x[1])
    return cluster_distances[:n]

# -----------------------------------------------------------------------------
# NEW PREDICTION METHOD: Cluster Average Jaccard Distance
# -----------------------------------------------------------------------------

def cluster_avg_jaccard_predict(clusterer, points_to_predict, max_jaccard_distance=0.75):
    """
    Predict cluster labels for new points using KNN + average Jaccard distance method.
    IGNORE_NOISE VERSION: Ensures exactly 2*min_samples valid neighbors by extending search.
    
    Algorithm:
    1. Find k=2*min_samples nearest neighbors for each new point
    2. If noise neighbors found, extend search to ensure k valid neighbors
    3. If still no valid neighbors: compute Jaccard distance to all training points
    4. If valid neighbors exist: identify candidate clusters from neighbors
    5. For each candidate cluster: compute average Jaccard distance to all points in that cluster
    6. Check if minimum average distance meets threshold (< max_jaccard_distance)
    7. Assign new point to cluster with smallest average distance if threshold met, else mark as noise
    
    Parameters:
    -----------
    clusterer : HDBSCAN clusterer with prediction_data_
    points_to_predict : np.array, shape (n_samples, n_features)
        New points to predict cluster labels for
    max_jaccard_distance : float, default=0.75
        Maximum average Jaccard distance threshold for cluster assignment.
        Points with avg distance >= threshold are marked as noise (-1).
    
    Returns:
    --------
    labels : np.array, shape (n_samples,)
        Predicted cluster labels for each input point
    neighbor_info : list of dict
        For each input point, contains: {'valid_indices': [], 'valid_labels': [], 'valid_clusters': set()}
    cluster_distances_info : list of dict
        For each input point, contains: {'top_5_clusters': [(cluster_id, avg_distance), ...]}
    """
    # Validation checks
    if clusterer.prediction_data_ is None:
        raise ValueError('Clusterer does not have prediction_data!')
    
    points_to_predict = np.asarray(points_to_predict)
    if points_to_predict.shape[1] != clusterer.prediction_data_.raw_data.shape[1]:
        raise ValueError('New points dimension does not match fit data!')
    
    # Extract parameters from clusterer
    min_samples = clusterer.min_samples or clusterer.min_cluster_size
    k = 2 * min_samples
    original_labels = clusterer.labels_
    training_data = clusterer.prediction_data_.raw_data
    tree = clusterer.prediction_data_.tree
    
    # Output arrays
    labels = np.empty(points_to_predict.shape[0], dtype=np.int32)
    neighbor_info = []  # Store neighbor information for each point
    cluster_distances_info = []  # Store top 5 cluster distances for each point
    
    print(f"\n[Cluster Avg Jaccard Predict - IGNORE NOISE] Processing {points_to_predict.shape[0]} points with k={k} valid neighbors required")
    
    # Process each new point
    for i in range(points_to_predict.shape[0]):
        # Start by querying k neighbors
        k_query = k
        valid_indices = []
        valid_labels = []
        
        # Keep extending search until we have k valid neighbors or run out of training data
        max_iterations = 10
        iteration = 0
        
        while len(valid_indices) < k and iteration < max_iterations:
            # Query more neighbors
            neighbor_distances, neighbor_indices = tree.query([points_to_predict[i]], k=k_query)
            neighbor_indices = neighbor_indices[0]
            neighbor_labels = original_labels[neighbor_indices]
            
            # Filter out noise
            is_valid = (neighbor_labels != -1)
            valid_mask = np.where(is_valid)[0]
            
            # Collect valid neighbors
            valid_indices = neighbor_indices[valid_mask].tolist()
            valid_labels = neighbor_labels[valid_mask].tolist()
            
            n_valid = len(valid_indices)
            n_noise = k_query - n_valid
            
            if iteration == 0:
                print(f"  Point {i}: Found {n_valid}/{k_query} valid in initial query ({n_noise} noise)")
            
            # If we don't have enough valid neighbors, query more
            if n_valid < k:
                needed = k - n_valid
                k_query = min(k_query + needed + 5, len(training_data))  # Add buffer of 5
                if iteration > 0:
                    print(f"    Extending search to k={k_query} (need {needed} more valid neighbors)")
                iteration += 1
            else:
                # Trim to exactly k valid neighbors
                valid_indices = valid_indices[:k]
                valid_labels = valid_labels[:k]
                if n_valid > k and iteration == 0:
                    print(f"    Using first {k} valid neighbors out of {n_valid}")
                elif iteration > 0:
                    print(f"    -> Found {k} valid neighbors after extending search")
                break
        
        # Compute top 5 nearest clusters for ALL viruses (for t-SNE visualization)
        top_5_clusters = find_top_n_nearest_clusters(
            points_to_predict[i], training_data, original_labels, n=5
        )
        cluster_distances_info.append({'top_5_clusters': top_5_clusters})
        print(f"    Top 5 nearest clusters: {[(cid, f'{dist:.4f}') for cid, dist in top_5_clusters]}")
        
        if len(valid_indices) == 0:
            # No valid neighbors found even after extending - compute Jaccard to all training points
            print(f"    No valid neighbors found, computing Jaccard to all training points...")
            all_distances = calculate_jaccard_distances_vectorized(
                points_to_predict[i], training_data
            )
            closest_idx = np.argmin(all_distances)
            assigned_label = original_labels[closest_idx]
            labels[i] = assigned_label
            print(f"    -> Assigned to cluster {assigned_label} (closest point's cluster, distance={all_distances[closest_idx]:.4f})")
            
            # Store neighbor info (empty in this case)
            neighbor_info.append({
                'valid_indices': [],
                'valid_labels': [],
                'valid_clusters': set()
            })
        else:
            # Get candidate clusters from valid neighbors
            candidate_clusters = np.unique(valid_labels)
            
            print(f"    Candidate clusters from {len(valid_indices)} valid neighbors: {candidate_clusters}")
            
            # Compute average Jaccard distance for each candidate cluster
            cluster_avg_distances = {}
            for cluster_id in candidate_clusters:
                # Get all training points in this cluster
                cluster_mask = (original_labels == cluster_id)
                cluster_points = training_data[cluster_mask]
                
                # Compute Jaccard distances to all points in this cluster
                distances_to_cluster = calculate_jaccard_distances_vectorized(
                    points_to_predict[i], cluster_points
                )
                avg_distance = np.mean(distances_to_cluster)
                cluster_avg_distances[cluster_id] = avg_distance
                
                print(f"      Cluster {cluster_id}: avg_distance={avg_distance:.4f} ({len(cluster_points)} points)")
            
            # Get best cluster (minimum average distance)
            best_cluster = min(cluster_avg_distances, key=cluster_avg_distances.get)
            min_avg_distance = cluster_avg_distances[best_cluster]
            
            # Check if distance meets threshold
            if min_avg_distance >= max_jaccard_distance:
                # Distance too high - mark as noise
                labels[i] = -1
                print(f"    -> Marked as NOISE (min avg distance {min_avg_distance:.4f} >= threshold {max_jaccard_distance:.4f})")
            else:
                # Assign to cluster with minimum average distance
                labels[i] = best_cluster
                print(f"    -> Assigned to cluster {best_cluster} (avg distance {min_avg_distance:.4f} < threshold {max_jaccard_distance:.4f})")
            
            # Store neighbor info for this point
            neighbor_info.append({
                'valid_indices': valid_indices,
                'valid_labels': valid_labels,
                'valid_clusters': set(candidate_clusters)
            })
    
    return labels, neighbor_info, cluster_distances_info

def process_new_points(new_profile_path, clusterer, feat_cols, max_jaccard_distance=0.75):
    """
    1) Read new_profile and handle ID column.
    2) Ensure new_points has exactly the same feature columns as feat_cols; fill missing with 0, drop extras.
    3) Threshold non-{0,1} values, cast to boolean, then to float64.
    4) Run cluster_avg_jaccard_predict on new points.
    5) Return results.
    
    Parameters:
        new_profile_path: path to new profile CSV/Parquet
        clusterer: trained HDBSCAN model
        feat_cols: list of feature column names
        max_jaccard_distance: maximum average Jaccard distance threshold (default=0.75)
    
    Returns:
        valid_data: ndarray of new points assigned to existing clusters (float64)
        valid_labels: array of assigned cluster labels (>= 0)
        noise_data: ndarray of new points predicted as noise (label == -1)
        valid_indices: index positions of valid new points in the file
        valid_names: actual names/IDs of valid new points
        all_neighbor_info: list of neighbor info for ALL new points (including noise)
        all_sample_names: array of ALL sample names (for matching with neighbor_info)
        all_cluster_distances_info: list of top 5 cluster distances for all points
    """
    print(f"Loading new points from {new_profile_path}...")
    new_points = load_input_file(new_profile_path)
    
    # Handle ID column
    id_col = None
    if 'Unnamed: 0' in new_points.columns:
        id_col = 'Unnamed: 0'
        sample_names = new_points['Unnamed: 0'].values
        new_points = new_points.drop(columns=['Unnamed: 0'])
    elif 'virus_id' in new_points.columns:
        # Handle parquet file with virus_id column
        id_col = 'virus_id'
        sample_names = new_points['virus_id'].values
        new_points = new_points.drop(columns=['virus_id'])
    else:
        id_col = 'sample_id'
        sample_names = new_points.index.values
    
    # Ensure we have all feat_cols; fill missing columns with 0
    for c in feat_cols:
        if c not in new_points.columns:
            new_points[c] = 0
    # Drop any extra columns not in feat_cols
    new_points = new_points[feat_cols]

    # Threshold non-{0,1} columns, cast to bool, then to float64
    non_binary_new = [c for c in feat_cols if not set(new_points[c].dropna().unique()).issubset({0,1})]
    if non_binary_new:
        print("Thresholding non-binary new feature columns to {0,1}:", non_binary_new[:5], "...")
    for c in non_binary_new:
        new_points[c] = (new_points[c] >= 1).astype('uint8')

    new_points[feat_cols] = new_points[feat_cols].astype(bool)
    X_new = new_points[feat_cols].astype(np.float64).values

    # Predict on new data using new method
    print("\nPredicting on new data...")
    pred_labels, neighbor_info, cluster_distances_info = cluster_avg_jaccard_predict(clusterer, X_new, max_jaccard_distance)

    print("\nPredicted labels:", pred_labels)

    # Split into valid vs noise based on predicted labels
    mask_valid = (pred_labels != -1)
    valid_data = X_new[mask_valid]
    valid_labels = pred_labels[mask_valid]
    noise_data = X_new[~mask_valid]
    valid_indices = new_points.index[mask_valid]
    valid_names = sample_names[mask_valid]

    return valid_data, valid_labels, noise_data, valid_indices, valid_names, neighbor_info, sample_names, cluster_distances_info

#def summarize_new_points_to_csv(clusterer, df, valid_data, valid_labels, csv_path, valid_indices, valid_names):
# [CHANGE-1 / sub: optional cluster_id_to_name param threaded through summary writer]
def summarize_new_points_to_csv(clusterer, df, valid_data, valid_labels, csv_path, valid_indices, valid_names, cluster_id_to_name=None):  # ADD 1: cluster_id_to_name param
    """
    Build a DataFrame where each row corresponds to a unique cluster:
      - cluster: cluster ID
      - existing_viral_genomes: comma-separated list of original-data sample names in that cluster
      - new_viral_genomes: comma-separated list of newly predicted sample names in that cluster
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
        #summary_data.append({
        #    'cluster': lbl,
        #    'existing_viral_genomes': ", ".join(map(str, original_members)),
        #    'new_viral_genomes': ", ".join(map(str, new_members))
        #})
        # [CHANGE-1 / sub: new cluster_name column in summary CSV]
        # ADD 2: cluster_name column in summary CSV
        cname = cluster_id_to_name.get(lbl, str(lbl)) if cluster_id_to_name else str(lbl)
        summary_data.append({
            'cluster': lbl,
            'cluster_name': cname,
            'existing_viral_genomes': ", ".join(map(str, original_members)),
            'new_viral_genomes': ", ".join(map(str, new_members))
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
    new_points = load_input_file(new_profile_path)
    
    # Handle ID column
    if 'Unnamed: 0' in new_points.columns:
        sample_names = new_points['Unnamed: 0'].values
        feature_data = new_points.drop(columns=['Unnamed: 0'])
    elif 'virus_id' in new_points.columns:
        # Handle parquet file with virus_id column
        sample_names = new_points['virus_id'].values
        feature_data = new_points.drop(columns=['virus_id'])
    else:
        sample_names = new_points.index.values
        feature_data = new_points
    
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
        #output_path = new_profile_path.replace('.csv', 'nonzero_features.csv')

        output_path = new_profile_path.replace('.csv', '_encoded_protein_superfamilies.csv')
    
    summary_df.to_csv(output_path, index=False)
    #print(f"Saved non-zero features summary to {output_path}")
    print(f"Saved encoded protein superfamilies summary to {output_path}")
    print(f"Summary: {len(summary_df)} samples processed")
    
    return summary_df

#def plot_default_tsne(df, feat_cols, min_cluster_size, eps, min_samples,
#                      valid_data=None, valid_labels=None,
#                      threshold=50, perplexity=5, random_state=42,
#                      out_prefix="tsne_cluster_plot"):
# ============================================================================
# [CHANGE-5] Default t-SNE plot polish (in plot_default_tsne below)
#   * Removed cluster-ID number labels on plot (legacy ADD 29) -- the labels
#     overlapped heavily and were unreadable on the full training set plot.
#   * Removed title; bigger axis font (16); frameon=False on legend
#     (legacy ADD 4, 27).
# [CHANGE-1 / sub] Also takes optional cluster_id_to_name (legacy ADD 3)
#   so callers may later swap in cluster names; currently the labels are
#   commented out entirely so the param is unused inside plot_default_tsne
#   but kept for forward compatibility.
# ============================================================================
def plot_default_tsne(df, feat_cols, min_cluster_size, eps, min_samples,
                      valid_data=None, valid_labels=None,
                      threshold=50, perplexity=5, random_state=42,
                      out_prefix="tsne_cluster_plot", cluster_id_to_name=None):  # ADD 3: cluster_id_to_name param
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
        #plt.text(
        #    centroid[0], centroid[1], str(lbl),
        #    fontsize=14, color=label_color,
        #    ha='center', va='center', weight='bold',
        #    path_effects=[PathEffects.withStroke(linewidth=3, foreground='white')],
        #    zorder=1
        #)
        #lbl_text = cluster_id_to_name.get(lbl, str(lbl)) if cluster_id_to_name else str(lbl)
        # ADD 29: remove cluster ID numbers from default t-SNE plot
        #plt.text(
        #    centroid[0], centroid[1], str(lbl),
        #    fontsize=14, color=label_color,
        #    ha='center', va='center', weight='bold',
        #    path_effects=[PathEffects.withStroke(linewidth=3, foreground='white')],
        #    zorder=1
        #)

    # [CHANGE-5 / sub: no title, frameon=False, axis font 14 -> 16]
    # ADD 4: remove title, increase font sizes, frameon=False
    #plt.title(f'Cluster Visualization with t-SNE (size ≥ {threshold})')
    #plt.xlabel('t-SNE Component 1')
    #plt.ylabel('t-SNE Component 2')
    #plt.legend(loc='best')
    # ADD 27: axis fontsize 14->16
    #plt.xlabel('t-SNE Component 1', fontsize=14)
    #plt.ylabel('t-SNE Component 2', fontsize=14)
    plt.xlabel('t-SNE Component 1', fontsize=16)
    plt.ylabel('t-SNE Component 2', fontsize=16)
    plt.legend(loc='best', fontsize=12, frameon=False)
    plt.tight_layout()

    current_date = datetime.now().strftime("%Y%m%d")
    filename = f"{out_prefix}_{min_cluster_size}_{eps}_{min_samples}_thr{threshold}_{current_date}.png"
    plt.savefig(filename, dpi=300)
    plt.show()
    print(f"Saved t-SNE plot to {filename}")

# ============================================================================
# [CHANGE-4] New-virus t-SNE plot polish (in plot_individual_virus_tsne below)
#   * perplexity 5 -> 20, random_state 42 -> 123 (legacy ADD 16, 20) --
#     produces more stable separation between the 5 nearest clusters and
#     reduces collapse of the new virus star onto a single cluster.
#   * figsize (10,10) -> (9,6) landscape with ax.margins(0.02) (legacy
#     ADD 6, 21, 24, 28, 30) -- removes large empty band of white space.
#   * Centroid label uses SHORT cluster name with va='bottom', fontsize 12
#     (legacy ADD 17, 22, 25) -- short name avoids overlap with data
#     points; full name still appears in legend.
#   * Legend moved BELOW the plot (bbox_to_anchor=(0.5, -0.12), ncol=2,
#     fontsize 9, frameon=False) (legacy ADD 18, 23, 26, 30) -- previously
#     the legend covered cluster centroids on the right.
#   * Axis font 14 -> 13 with labelpad=4 + tick_params labelsize 10 + pad 2
#     (legacy ADD 27, 30) -- better balance for landscape layout.
#   * Switched from plt.* / plt.savefig to fig/ax + fig.savefig(pad_inches=
#     0.05) (legacy ADD 30) -- makes pad_inches actually take effect.
# [CHANGE-1 / sub: optional cluster_id_to_name param threaded through]
#   (legacy ADD 5) -- used by the legend and centroid label code below.
# ============================================================================
#def plot_individual_virus_tsne(virus_name, virus_data, top_5_clusters,
#                                training_df, feat_cols, id_col, output_dir,
#                                min_cluster_size, eps, min_samples, perplexity=5, random_state=42):
def plot_individual_virus_tsne(virus_name, virus_data, top_5_clusters,
                                training_df, feat_cols, id_col, output_dir,
                                #min_cluster_size, eps, min_samples, perplexity=5, random_state=42,
                                #min_cluster_size, eps, min_samples, perplexity=15, random_state=42,  # ADD 16: perplexity 5->15
                                min_cluster_size, eps, min_samples, perplexity=20, random_state=123,  # ADD 20: perplexity->20, seed->123
                                cluster_id_to_name=None):  # ADD 5: cluster_id_to_name param
    """
    Plot t-SNE for a single new virus showing its 5 nearest viral clusters.
    
    Parameters:
    -----------
    virus_name : str
        Name of the virus (used for filename)
    virus_data : np.array
        Feature vector of the new virus (1D array)
    top_5_clusters : list of tuples
        List of (cluster_id, avg_distance) for the 5 nearest clusters
    training_df : pd.DataFrame
        Full training dataframe with cluster labels
    feat_cols : list
        List of feature column names
    id_col : str
        Name of the ID column
    output_dir : str
        Directory to save the plot
    min_cluster_size, eps, min_samples : int
        Clustering parameters for filename
    perplexity : int
        t-SNE perplexity parameter
    random_state : int
        Random state for reproducibility
    """
    # Extract cluster IDs from top 5
    cluster_ids = [cid for cid, _ in top_5_clusters]
    
    if len(cluster_ids) == 0:
        print(f"  Skipping t-SNE for {virus_name} - no clusters found")
        return
    
    print(f"  Generating t-SNE for {virus_name} (5 nearest clusters: {cluster_ids})")
    
    # Filter training data to only include these 5 clusters
    cluster_mask = training_df['cluster'].isin(cluster_ids)
    df_subset = training_df[cluster_mask]
    
    # Get feature data
    X_training = df_subset[feat_cols].values
    training_labels = df_subset['cluster'].values
    
    # Combine training subset + new virus
    X_all = np.vstack([X_training, virus_data.reshape(1, -1)])
    
    # Run t-SNE
    n_samples = X_all.shape[0]
    perp = min(perplexity, n_samples - 1)
    #tsne = TSNE(n_components=2, random_state=random_state, perplexity=perp, TSNE(metric='jaccard'))
    tsne = TSNE(n_components=2, random_state=random_state, perplexity=perp, metric='jaccard')
    coords = tsne.fit_transform(X_all)
    
    # [CHANGE-4 / sub: figsize+margins] (9,6) landscape, ax.margins(0.02)
    # ADD 6: square figsize, cluster_name in legend/centroid, no title, bigger fonts, frameon=False
    #plt.figure(figsize=(10, 8))
    #plt.figure(figsize=(8, 6))
    #plt.figure(figsize=(10, 10))  # ADD 21: square figure
    #plt.figure(figsize=(8, 8))  # ADD 24: smaller square, less white space
    #ax = plt.gca()
    #ax.margins(0.05)  # ADD 28: tighten whitespace around data
    # ADD 30: sync from iterate_virus_tsne – (9,6) landscape, margins 0.02
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.margins(0.02)
    
    # Plot training points by cluster
    for cluster_id in cluster_ids:
        cluster_mask_plot = (training_labels == cluster_id)
        cluster_coords = coords[:len(X_training)][cluster_mask_plot]
        
        # Find distance for this cluster from top_5_clusters
        cluster_dist = next((dist for cid, dist in top_5_clusters if cid == cluster_id), None)
        #label_text = f'Cluster {cluster_id} (d={cluster_dist:.3f})' if cluster_dist else f'Cluster {cluster_id}'
        cname = cluster_id_to_name.get(cluster_id, str(cluster_id)) if cluster_id_to_name else str(cluster_id)
        label_text = f'{cname} (d={cluster_dist:.3f})' if cluster_dist else f'{cname}'
        
        #plt.scatter(
        #    cluster_coords[:, 0], cluster_coords[:, 1],
        #    label=label_text,
        #    alpha=0.6, s=50
        #)
        # ADD 30: use ax.scatter
        ax.scatter(
            cluster_coords[:, 0], cluster_coords[:, 1],
            label=label_text,
            alpha=0.6, s=50
        )
        
        # Add cluster label at centroid
        if len(cluster_coords) > 0:
            centroid = cluster_coords.mean(axis=0)
            #plt.text(
            #    centroid[0], centroid[1], str(cluster_id),
            #    fontsize=14, color='black',
            #    ha='center', va='center', weight='bold',
            #    path_effects=[PathEffects.withStroke(linewidth=3, foreground='white')],
            #    zorder=10
            #)
            # ADD 17: centroid uses cluster_name
            #plt.text(
            #    centroid[0], centroid[1], str(cluster_id),
            #    fontsize=14, color='black',
            #    ha='center', va='center', weight='bold',
            #    path_effects=[PathEffects.withStroke(linewidth=3, foreground='white')],
            #    zorder=10
            #)
            # ADD 22: short name for centroid, full name in legend
            #plt.text(
            #    centroid[0], centroid[1], cname,
            #    fontsize=10, color='black',
            #    ha='center', va='center', weight='bold',
            #    path_effects=[PathEffects.withStroke(linewidth=3, foreground='white')],
            #    zorder=10
            #)
            # [CHANGE-4 / sub: centroid label uses short cluster name, va='bottom', fontsize 12]
            short_name = cname.split(' · ')[-1] if ' · ' in cname else cname
            # ADD 25: centroid fontsize 10->12
            #plt.text(
            #    centroid[0], centroid[1], short_name,
            #    fontsize=10, color='black',
            #    ha='center', va='bottom', weight='bold',
            #    path_effects=[PathEffects.withStroke(linewidth=3, foreground='white')],
            #    zorder=10
            #)
            #plt.text(
            #    centroid[0], centroid[1], short_name,
            #    fontsize=12, color='black',
            #    ha='center', va='bottom', weight='bold',
            #    path_effects=[PathEffects.withStroke(linewidth=3, foreground='white')],
            #    zorder=10
            #)
            # ADD 30: use ax.text
            ax.text(
                centroid[0], centroid[1], short_name,
                fontsize=12, color='black',
                ha='center', va='bottom', weight='bold',
                path_effects=[PathEffects.withStroke(linewidth=3, foreground='white')],
                zorder=10
            )
    
    # Plot the new virus
    virus_coord = coords[-1]
    #plt.scatter(
    #    virus_coord[0], virus_coord[1],
    #    c='red', marker='*', s=500, linewidths=2,
    #    edgecolors='black', label=f'New: {virus_name}',
    #    alpha=1.0, zorder=15
    #)
    # ADD 30: use ax.scatter
    ax.scatter(
        virus_coord[0], virus_coord[1],
        c='red', marker='*', s=500, linewidths=2,
        edgecolors='black', label=f'New: {virus_name}',
        alpha=1.0, zorder=15
    )
    
    #plt.title(f't-SNE: {virus_name} with 5 Nearest Clusters', fontsize=14)
    #plt.xlabel('t-SNE Component 1', fontsize=12)
    #plt.ylabel('t-SNE Component 2', fontsize=12)
    #plt.legend(loc='best', fontsize=9)
    # ADD 27: axis fontsize 14->16
    #plt.xlabel('t-SNE Component 1', fontsize=14)
    #plt.ylabel('t-SNE Component 2', fontsize=14)
    #plt.xlabel('t-SNE Component 1', fontsize=16)
    #plt.ylabel('t-SNE Component 2', fontsize=16)
    # ADD 18: legend auto-position
    #plt.legend(loc='best', fontsize=11, frameon=False)
    #plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', fontsize=10, frameon=False)
    #plt.legend(loc='best', fontsize=10, frameon=False)  # ADD 23: loc=best
    #plt.legend(loc='best', fontsize=12, frameon=False)  # ADD 26: legend fontsize 10->12
    #plt.tight_layout()
    # [CHANGE-4 / sub: legend below plot ncol=2 fontsize 9; axis font 13 + labelpad; tick_params]
    # ADD 30: sync from iterate_virus_tsne – legend below, axis 13, tick_params, pad_inches
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.12),
              fontsize=9, frameon=False, ncol=2)
    ax.tick_params(axis='both', which='major', labelsize=10, pad=2)
    ax.set_xlabel('t-SNE Component 1', fontsize=13, labelpad=4)
    ax.set_ylabel('t-SNE Component 2', fontsize=13, labelpad=4)
    
    # Save plot
    current_date = datetime.now().strftime("%Y%m%d")
    safe_name = sanitize_filename(str(virus_name))
    filename = f"{output_dir}/{safe_name}_tsne_{min_cluster_size}_{eps}_{min_samples}_{current_date}.png"
    # [CHANGE-4 / sub: fig.savefig with pad_inches=0.05]
    #plt.savefig(filename, dpi=300, bbox_inches='tight')
    #plt.close()
    fig.savefig(filename, dpi=300, bbox_inches='tight', pad_inches=0.05)
    plt.close(fig)
    
    print(f"    Saved to {filename}")

def export_presence_absence_matrix(virus_name, virus_vec, assigned_cluster_id, pred_labels,
                                    training_df, feat_cols, id_col, output_dir, top_5_clusters=None):
    """
    Export presence-absence matrix for a new virus and its assigned cluster.
    For noise viruses, uses the closest cluster from top_5_clusters.
    
    Parameters:
    -----------
    virus_name : str
        Name of the new virus
    virus_vec : np.array
        Feature vector of the new virus
    assigned_cluster_id : int
        Cluster ID assigned to this virus (-1 if noise)
    pred_labels : np.array
        All predicted labels (to check if virus was assigned or marked as noise)
    training_df : pd.DataFrame
        Training dataframe with cluster labels
    feat_cols : list
        List of feature column names
    id_col : str
        Name of the ID column
    output_dir : str
        Directory to save the CSV file
    top_5_clusters : list of tuples, optional
        List of (cluster_id, avg_distance) for the 5 nearest clusters (used for noise viruses)
    """
    # If virus was marked as noise, use the closest cluster from top_5_clusters
    if assigned_cluster_id == -1:
        if top_5_clusters is not None and len(top_5_clusters) > 0:
            closest_cluster_id, closest_distance = top_5_clusters[0]
            print(f"  Generating presence-absence matrix for {virus_name} (marked as noise, using closest cluster {closest_cluster_id}, distance={closest_distance:.4f})")
            assigned_cluster_id = closest_cluster_id
        else:
            print(f"  Skipping presence-absence matrix for {virus_name} (marked as noise, no clusters available)")
            return
    else:
        print(f"  Generating presence-absence matrix for {virus_name} (cluster {assigned_cluster_id})")
    
    # Get all viruses in the assigned cluster
    cluster_mask = training_df['cluster'] == assigned_cluster_id
    cluster_viruses = training_df[cluster_mask]
    
    # Extract cluster virus names and features
    cluster_virus_names = cluster_viruses[id_col].tolist()
    cluster_features = cluster_viruses[feat_cols].values
    
    # Combine new virus with cluster viruses
    # Row 0: new virus
    # Rows 1-N: cluster viruses
    all_names = [virus_name] + cluster_virus_names
    all_features = np.vstack([virus_vec.reshape(1, -1), cluster_features])
    
    # Identify columns (protein superfamilies) where at least one virus has value > 0
    nonzero_cols_mask = np.any(all_features > 0, axis=0)
    active_feat_cols = [feat_cols[i] for i, is_active in enumerate(nonzero_cols_mask) if is_active]
    active_features = all_features[:, nonzero_cols_mask]
    
    # Create DataFrame
    matrix_df = pd.DataFrame(
        active_features,
        columns=active_feat_cols,
        index=all_names
    )
    matrix_df.index.name = 'virus_id'
    
    # Save to CSV
    safe_name = sanitize_filename(str(virus_name))
    output_path = os.path.join(output_dir, f"{safe_name}_presence_absence.csv")
    matrix_df.to_csv(output_path)
    
    print(f"    Saved presence-absence matrix: {output_path}")
    print(f"    Matrix shape: {matrix_df.shape} ({len(all_names)} viruses x {len(active_feat_cols)} protein superfamilies)")

def sanitize_filename(filename):
    """
    Sanitize filename by removing or replacing invalid characters.
    
    Parameters:
    -----------
    filename : str
        Original filename
        
    Returns:
    --------
    str
        Sanitized filename safe for filesystem
    """
    # Replace invalid characters with underscore
    invalid_chars = '<>:"/\\|?*'
    sanitized = filename
    for char in invalid_chars:
        sanitized = sanitized.replace(char, '_')
    # Remove leading/trailing spaces and dots
    sanitized = sanitized.strip('. ')
    return sanitized

# -----------------------------------------------------------------------------
# JACCARD ANALYSIS INTEGRATED (from 1205)
# -----------------------------------------------------------------------------

#def jaccard_analysis_integrated(df, feat_cols, id_col, cluster_id, 
#                               min_cluster_size, eps, min_samples,
#                               new_samples=None, output_dir="./", figure_size=(12, 8)):
# [CHANGE-1 / sub: optional cluster_id_to_name param threaded through jaccard analysis]
# Used downstream to compose dendrogram output filename from cluster_name
# (see [CHANGE-6] block further below).
def jaccard_analysis_integrated(df, feat_cols, id_col, cluster_id, 
                               min_cluster_size, eps, min_samples,
                               new_samples=None, output_dir="./", figure_size=(12, 8),
                               cluster_id_to_name=None):  # ADD 7: cluster_id_to_name param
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
    
    # ========================================================================
    # [CHANGE-6] Jaccard dendrogram polish
    #   * Bigger leaf font (was 6-10, now 8-12) for legibility
    #   * No title (removed)
    #   * frameon=False on legend; legend moved to 'upper left' (was 'lower
    #     right', which was overlapping leaves)
    #   * Axis font 12 -> 14
    #   * Output filename uses cluster_name (e.g.
    #     "Caudovirales_Myoviridae_Tequatrovirus_jaccard_*.png") instead of
    #     just "cluster<id>_jaccard_*.png"
    # ========================================================================
    # Adjust font size based on number of samples
    # ADD 8: bigger leaf font, no title, cluster_name filenames, frameon=False, bigger axis fonts
    #label_font_size = max(6, min(10, 200 // n_samples))
    label_font_size = max(8, min(12, 250 // n_samples))
    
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
    
    #plt.title(f"Cluster {cluster_id}: Genome-Genome Jaccard Dendrogram", fontsize=14)
    #plt.xlabel('1 - Jaccard Similarity', fontsize=12)
    #plt.ylabel('Genome', fontsize=12)
    plt.xlabel('1 - Jaccard Similarity', fontsize=14)
    plt.ylabel('Genome', fontsize=14)
    
    # Add legend for new samples if any exist
    if new_sample_names:
        from matplotlib.lines import Line2D
        legend_elements = [
            Line2D([0], [0], color='black', label='Existing samples', marker='|'),
            Line2D([0], [0], color='#7B1FA2', label='New samples', marker='|')
        ]
        # [CHANGE-6 / sub: legend 'lower right' -> 'upper left']
        #plt.legend(handles=legend_elements, loc='lower right')
        #plt.legend(handles=legend_elements, loc='lower right', fontsize=12, frameon=False)
        # ADD 19: legend to upper left
        plt.legend(handles=legend_elements, loc='upper left', fontsize=12, frameon=False)
        # ========== END [CHANGE-6] ==========
    
    plt.tight_layout()
    
    # 8. Save outputs with consistent naming
    current_date = datetime.now().strftime("%Y%m%d")
    #base_name = f"cluster{cluster_id}_jaccard_{min_cluster_size}_{eps}_{min_samples}_{current_date}"
    cname = cluster_id_to_name.get(cluster_id, str(cluster_id)) if cluster_id_to_name else str(cluster_id)
    safe_cname = sanitize_filename(str(cname))
    base_name = f"{safe_cname}_jaccard_{min_cluster_size}_{eps}_{min_samples}_{current_date}"
    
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

# -----------------------------------------------------------------------------
# MAIN SCRIPT
# -----------------------------------------------------------------------------
if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description='Predict clusters for new samples using Cluster Average Jaccard Distance method with individual visualization and integrated Jaccard analysis')
    parser.add_argument('--input_viruses', help='Path to input fasta')
    parser.add_argument('--new_profile_dir', default='/home2/chl4034/Matching_pipeline',
                        help='Path to CSV or Parquet file of new samples (presence/absence matrix)')
    parser.add_argument('--model_path', default='/home2/chl4034/HDBSCAN/hdbscan_model_5_0_5_dedup_0623.pkl',
                        help='Directory containing the HDBSCAN model file')
    parser.add_argument('--output_summary', default='new_points_summary.csv',
                        help='Filename to save prediction summary (CSV)')
    parser.add_argument('--tsne_threshold', type=int, default=50,
                        help='Cluster size threshold for t-SNE visualization')
    parser.add_argument('--original_data', default='/home2/chl4034/0609_parquetfile/presence_absence_dedup_oneliner_filtered.parquet',
                        help='Path to the original Parquet file used for training')
    
    # Add argument for extracting non-zero features
    parser.add_argument('--extract_nonzero', type=int, default=0, choices=[0,1], 
                        help='Extract non-zero features from new_profile.csv')
    # parser.add_argument('--extract_nonzero', action='store_true',
    #                     help='Extract non-zero features from new_profile.csv')
    parser.add_argument('--nonzero_output', default=None,
                        help='Output path for non-zero features summary')
    
    # Add argument for maximum Jaccard distance threshold
    parser.add_argument('--max_jaccard_distance', type=float, default=0.75,
                        help='Maximum average Jaccard distance threshold for cluster assignment (default: 0.75). Points with distance >= threshold are marked as noise.')
    
    # ========================================================================
    # [CHANGE-1] Cluster-name support: new --cluster_name_csv CLI arg
    # Purpose: Show meaningful biological names like
    #   "Caudovirales . Myoviridae . Tequatrovirus" instead of integer
    #   cluster IDs in t-SNE legends, centroid labels, summary CSV, and
    #   Jaccard dendrogram filenames.
    # Requires: cluster_majority_name.csv must be packaged with the model
    #   release (Zenodo).
    # [CHANGE-3] New --skip_default_tsne flag (also added in same block)
    # Purpose: Skip the slow global t-SNE step (~8 min on full training
    #   set) when only per-virus plots are needed.
    # ========================================================================
    # ADD 9: cluster_name_csv and skip_default_tsne args
    parser.add_argument('--cluster_name_csv', default='/home2/chl4034/0609_parquetfile/cluster_majority_name.csv',
                        help='Path to CSV mapping cluster IDs to cluster names')
    parser.add_argument('--skip_default_tsne', type=int, default=0, choices=[0,1], 
                        help='Skip the default t-SNE plot generation')
    # ========== END [CHANGE-1] / [CHANGE-3] CLI args ==========
    
    args = parser.parse_args()
    output_f_name=Path(args.input_viruses).stem.strip('.fasta') + '.parquet'
    args.new_profile = Path(args.new_profile_dir).joinpath(output_f_name).as_posix()
    # ========================================================================
    # [CHANGE-1 / sub: load mapping] Read cluster_id -> cluster_name table.
    # The resulting cluster_id_to_name dict is plumbed through every
    # downstream plotting / CSV function so that legends, centroids,
    # filenames, and the summary CSV all use human-readable names.
    # ========================================================================
    # ADD 10: load cluster ID -> cluster_name mapping
    _name_df = pd.read_csv(args.cluster_name_csv)
    cluster_id_to_name = dict(zip(_name_df['cluster'].astype(int), _name_df['cluster_name']))
    # ========== END [CHANGE-1 / sub: load mapping] ==========

    # Optional: Extract non-zero features first if requested
    if args.extract_nonzero:
        print("=== Extracting Non-Zero Features ===")
        nonzero_output_path = args.nonzero_output
        if nonzero_output_path is None:
            nonzero_output_path = args.new_profile.replace('.csv', '_nonzero_features.csv')
        
        nonzero_summary = extract_nonzero_features(args.new_profile, nonzero_output_path)
        print("Non-zero features extraction completed.\n")

    # 1) Load the HDBSCAN model
    model_path = args.model_path
    # model_path = os.path.join(args.model_L_FILENAME)
    clusterer = load_hdbscan_model(model_path)

    # 2) Preprocess the original dataset so features align exactly as during training
    original_df, feat_cols, id_col = preprocess_original_data(args.original_data, clusterer)

    # ========================================================================
    # [CHANGE-2] Date-suffixed output base directory
    # Purpose: Every run lands in a fresh {output_dir}_{YYYYMMDD}/ folder so
    #   reruns on different days don't overwrite each other's plots / CSVs.
    # Old behaviour (0201): fixed output_base_dir without date suffix.
    # ========================================================================
    # ADD 11: output_base_dir with date suffix
    output_base_dir = Path(args.output_summary).parent.as_posix()
    get_output_prefix = lambda x: Path(args.output_summary).parent.joinpath(x).as_posix()
    os.makedirs(output_base_dir, exist_ok=True)
    # ========== END [CHANGE-2] ==========
    print(f"\n{'='*80}")
    print(f"Output directory: {output_base_dir}")
    print(f"{'='*80}\n")

    # 3) Process new points using the same feat_cols
    print("\nProcessing new points...")
    print(f"Using max Jaccard distance threshold: {args.max_jaccard_distance}")
    valid_data, valid_labels, noise_data, valid_indices, valid_names, neighbor_info, all_sample_names, cluster_distances_info = process_new_points(
        args.new_profile, clusterer, feat_cols, args.max_jaccard_distance
    )

    # 4) Save summary CSV for valid new points (ONLY CALL ONCE)
    # summary_output_path = get_output_prefix(args.output_summary)
    summary_output_path = args.output_summary
    summary_results = None  # Initialize
    
    if valid_data is not None and len(valid_data) > 0:
        #summary_results = summarize_new_points_to_csv(
        #    clusterer, original_df,
        #    valid_data, valid_labels,
        #    csv_path=summary_output_path,
        #    valid_indices=valid_indices,
        #    valid_names=valid_names
        #)
        # [CHANGE-1 / sub: pass cluster_id_to_name into summary CSV writer]
        # ADD 12: pass cluster_id_to_name to summarize
        summary_results = summarize_new_points_to_csv(
            clusterer, original_df,
            valid_data, valid_labels,
            csv_path=summary_output_path,
            valid_indices=valid_indices,
            valid_names=valid_names,
            cluster_id_to_name=cluster_id_to_name
        )
    else:
        print("No valid new points to summarize (all predicted as noise).")

    # 5) Generate t-SNE visualization if there are valid points
    # ========================================================================
    # [CHANGE-3 / use site] Short-circuit the slow global t-SNE step when
    # the user passes --skip_default_tsne. Useful for quick iterations on
    # per-virus t-SNE plots (CHANGE-4) without paying the ~8 min cost of
    # the global plot every time.
    # ========================================================================
    # ADD 13: skip_default_tsne option
    if args.skip_default_tsne:
        print("Skipping default t-SNE plot (--skip_default_tsne).")
    # ========== END [CHANGE-3 / use site] ==========
    elif valid_data is None or len(valid_data) == 0:
        print("All new points are predicted as noise. Skipping t-SNE visualization.")
    else:
        #plot_default_tsne(
        #    original_df,
        #    feat_cols,
        #    MIN_CLUSTER_SIZE, EPS, MIN_SAMPLES,
        #    valid_data=valid_data,
        #    valid_labels=valid_labels,
        #    threshold=args.tsne_threshold,
        #    out_prefix=os.path.join(output_base_dir, "tsne_cluster_plot")
        #)
        plot_default_tsne(
            original_df,
            feat_cols,
            MIN_CLUSTER_SIZE, EPS, MIN_SAMPLES,
            valid_data=valid_data,
            valid_labels=valid_labels,
            threshold=args.tsne_threshold,
            out_prefix=get_output_prefix("tsne_cluster_plot"),
            cluster_id_to_name=cluster_id_to_name
        )
    
    # 6) Generate individual t-SNE plots and presence-absence matrices for each new virus
    print("\n" + "="*80)
    print("Generating individual t-SNE plots and presence-absence matrices for each new virus")
    print("="*80)
    
    # Create output directories under the main result folder
    individual_tsne_dir = get_output_prefix('new_virus_tsne_plot')
    presence_absence_dir = get_output_prefix('new_virus_presence_absence')
    os.makedirs(individual_tsne_dir, exist_ok=True)
    os.makedirs(presence_absence_dir, exist_ok=True)
    print(f"t-SNE output directory: {individual_tsne_dir}")
    print(f"Presence-absence matrix output directory: {presence_absence_dir}")
    
    # Load input data to get feature vectors for all new viruses
    new_points_full = load_input_file(args.new_profile)
    
    # Handle ID column
    if 'Unnamed: 0' in new_points_full.columns:
        sample_names_full = new_points_full['Unnamed: 0'].values
        new_points_full = new_points_full.drop(columns=['Unnamed: 0'])
    elif 'virus_id' in new_points_full.columns:
        sample_names_full = new_points_full['virus_id'].values
        new_points_full = new_points_full.drop(columns=['virus_id'])
    else:
        sample_names_full = new_points_full.index.values
    
    # Ensure we have all feat_cols; fill missing columns with 0
    for c in feat_cols:
        if c not in new_points_full.columns:
            new_points_full[c] = 0
    
    # Drop any extra columns not in feat_cols
    new_points_full = new_points_full[feat_cols]
    
    # Threshold and convert to float64
    non_binary_cols = [c for c in feat_cols if not set(new_points_full[c].dropna().unique()).issubset({0, 1})]
    if non_binary_cols:
        for c in non_binary_cols:
            new_points_full[c] = (new_points_full[c] >= 1).astype('uint8')
    
    new_points_full[feat_cols] = new_points_full[feat_cols].astype(bool)
    X_new_full = new_points_full[feat_cols].astype(np.float64).values
    
    # Reconstruct full pred_labels array from valid_labels and noise assignments
    # Initialize all as noise (-1)
    pred_labels = np.full(len(all_sample_names), -1, dtype=np.int32)
    # Fill in valid labels at their original indices
    if len(valid_indices) > 0:
        for idx, label in zip(valid_indices, valid_labels):
            pred_labels[idx] = label
    
    print(f"\nPrediction summary:")
    print(f"  Total viruses: {len(pred_labels)}")
    print(f"  Assigned to clusters: {np.sum(pred_labels != -1)}")
    print(f"  Marked as noise: {np.sum(pred_labels == -1)}")
    
    # Generate individual t-SNE plot and presence-absence matrix for MATCHED viruses only
    matched_count = np.sum(pred_labels != -1)
    print(f"\nProcessing {matched_count} matched viruses (skipping {np.sum(pred_labels == -1)} noise viruses)...")
    
    for i, virus_name in enumerate(all_sample_names):
        # Skip if virus was marked as noise (not matched to any cluster)
        if pred_labels[i] == -1:
            print(f"\n[{i+1}/{len(all_sample_names)}] {virus_name} - SKIPPED (marked as noise)")
            continue
        
        print(f"\n[{i+1}/{len(all_sample_names)}] {virus_name} - MATCHED to cluster {pred_labels[i]}")
        
        # Get cluster distance info for this virus
        cluster_dist_info = cluster_distances_info[i]
        top_5_clusters = cluster_dist_info['top_5_clusters']
        
        if len(top_5_clusters) == 0:
            print(f"  No clusters found - skipping")
            continue
        
        # Get virus feature vector
        virus_vec = X_new_full[i]
        
        # Generate individual t-SNE plot
        #plot_individual_virus_tsne(
        #    virus_name=virus_name,
        #    virus_data=virus_vec,
        #    top_5_clusters=top_5_clusters,
        #    training_df=original_df,
        #    feat_cols=feat_cols,
        #    id_col=id_col,
        #    output_dir=individual_tsne_dir,
        #    min_cluster_size=MIN_CLUSTER_SIZE,
        #    eps=EPS,
        #    min_samples=MIN_SAMPLES
        #)
        # [CHANGE-1 / sub: pass cluster_id_to_name into per-virus t-SNE]
        # ADD 14: pass cluster_id_to_name to individual virus tsne
        plot_individual_virus_tsne(
            virus_name=virus_name,
            virus_data=virus_vec,
            top_5_clusters=top_5_clusters,
            training_df=original_df,
            feat_cols=feat_cols,
            id_col=id_col,
            output_dir=individual_tsne_dir,
            min_cluster_size=MIN_CLUSTER_SIZE,
            eps=EPS,
            min_samples=MIN_SAMPLES,
            cluster_id_to_name=cluster_id_to_name
        )
        
        # Generate presence-absence matrix
        assigned_cluster = pred_labels[i]
        export_presence_absence_matrix(
            virus_name=virus_name,
            virus_vec=virus_vec,
            assigned_cluster_id=assigned_cluster,
            pred_labels=pred_labels,
            training_df=original_df,
            feat_cols=feat_cols,
            id_col=id_col,
            output_dir=presence_absence_dir,
            top_5_clusters=top_5_clusters  # Pass top_5_clusters for noise viruses
        )
    
    print(f"\nCompleted individual visualizations!")
    print(f"  - Individual t-SNE plots: {individual_tsne_dir}")
    print(f"  - Presence-absence matrices: {presence_absence_dir}")

    # 7) Automatically run Jaccard analysis for clusters with new samples
    if summary_results is not None:
        print("\n" + "="*80)
        print("Starting Jaccard Analysis for clusters with new samples")
        print("="*80)
        
        jaccard_output_dir = get_output_prefix('jaccard_analysis')
        os.makedirs(jaccard_output_dir, exist_ok=True)
        
        for cluster_id, (original_members, new_members) in summary_results['cluster_info'].items():
            print(f"\n=== Processing Cluster {cluster_id} ===")
            print(f"Original members: {len(original_members)}")
            print(f"New members: {len(new_members)}")
            
            # Get new samples data for this cluster
            new_samples_data = summary_results['new_samples_data'][cluster_id]
            
            # Run Jaccard analysis with new samples highlighted
            #jaccard_results = jaccard_analysis_integrated(
            #    original_df, 
            #    feat_cols,
            #    id_col,
            #    cluster_id,
            #    MIN_CLUSTER_SIZE,
            #    EPS,
            #    MIN_SAMPLES,
            #    new_samples=(new_members, new_samples_data),
            #    output_dir=jaccard_output_dir
            #)
            # [CHANGE-1 / sub: pass cluster_id_to_name into jaccard analysis]
            # ADD 15: pass cluster_id_to_name to jaccard analysis
            jaccard_results = jaccard_analysis_integrated(
                original_df, 
                feat_cols,
                id_col,
                cluster_id,
                MIN_CLUSTER_SIZE,
                EPS,
                MIN_SAMPLES,
                new_samples=(new_members, new_samples_data),
                output_dir=jaccard_output_dir,
                cluster_id_to_name=cluster_id_to_name
            )
            
            if jaccard_results:
                print(f"Completed Jaccard analysis for cluster {cluster_id}")
                print(f"Files saved in: {jaccard_output_dir}")
            else:
                print(f"Jaccard analysis failed for cluster {cluster_id}")
        
        print(f"\nCompleted Jaccard analysis!")
        print(f"  - Jaccard analysis outputs: {jaccard_output_dir}")
    else:
        print("\nNo valid new points to analyze. Skipping Jaccard analysis.")

    print("\nDone! Check the output CSV and any generated plots.")
