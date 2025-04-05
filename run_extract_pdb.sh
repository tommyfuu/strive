#!/bin/bash

# Define paths
original_batches_folder="/home2/chl4034/myresult_short"  # Original folder containing batch results
pdb_output_folder="/home2/chl4034/pdb_files_short_0310"  # New folder to store copied PDB files

# Create the pdb_files folder if it doesn't exist
mkdir -p "$pdb_output_folder"

# Define the range of batches
start_batch=1
end_batch=364

# Iterate over the range of batch numbers
for batch_number in $(seq "$start_batch" "$end_batch"); do
    # Construct the batch directory name
    batch_folder="$original_batches_folder/batch_${batch_number}_results"

    # Check if the batch directory exists
    if [[ ! -d "$batch_folder" ]]; then
        echo "Batch directory not found: $batch_folder"
        continue
    fi

    # Create a subfolder in pdb_files for this batch
    batch_output_folder="$pdb_output_folder/batch_$batch_number"
    mkdir -p "$batch_output_folder"

    # Copy all .pdb files to the new location
    for file_name in "$batch_folder"/*.pdb; do
        if [[ -f "$file_name" ]]; then
            cp "$file_name" "$batch_output_folder/"
        fi
    done

    echo "PDB files from $batch_folder copied to $batch_output_folder"
done

echo "All PDB files have been copied."