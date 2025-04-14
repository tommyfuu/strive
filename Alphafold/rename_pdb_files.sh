#!/bin/bash

# Define paths
matched_result_folder="/home2/chl4034/matched_short_sequence"  # Folder containing matched_sequences_n.csv files
pdb_folder="/home2/chl4034/pdb_files_short_0310"  # Folder containing PDB files organized by batch

# Iterate over a fixed range of batches (1 to 363)
for batch_number in $(seq 1 363); do
    # Define paths for the current batch
    matched_csv="$matched_result_folder/matched_sequences_${batch_number}.csv"
    batch_pdb_folder="$pdb_folder/batch_$batch_number"

    # Check if the CSV file exists
    if [ ! -f "$matched_csv" ]; then
        echo "Matched CSV file not found for batch $batch_number: $matched_csv"
        continue
    fi

    # Check if the PDB folder exists
    if [ ! -d "$batch_pdb_folder" ]; then
        echo "PDB folder not found for batch $batch_number: $batch_pdb_folder"
        continue
    fi

    # Read the matched CSV file and rename PDB files
    while IFS=, read -r matched_name index; do
        # Skip the header row
        if [ "$matched_name" == "matched_name" ]; then
            continue
        fi

        # Define the original and new PDB file paths
        original_pdb_name="${index}_unrelaxed_rank_001_alphafold2_ptm_model_1_seed_000.pdb"
        original_pdb_path="$batch_pdb_folder/$original_pdb_name"
        new_pdb_name="${matched_name}.pdb"
        new_pdb_path="$batch_pdb_folder/$new_pdb_name"

        # Check and rename the PDB file
        if [ -f "$original_pdb_path" ]; then
            mv "$original_pdb_path" "$new_pdb_path"
            echo "Renamed: $original_pdb_path -> $new_pdb_path"
        else
            echo "PDB file not found: $original_pdb_path"
        fi
    done < "$matched_csv"
done

echo "All PDB files have been renamed."
