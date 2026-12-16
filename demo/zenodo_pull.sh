#!/bin/bash
## util for pulling data from Zenodo
## Record: https://zenodo.org/records/18789866

RECORD_URL="https://zenodo.org/api/records/18789866/files"

mkdir -p source_data
for FNAME in cluster_majority_name.csv 10_testing_viruses_sequence.fasta 3di_reference_db prostt5_weights combined_data_updated.csv presence_absence_dedup_oneliner_filtered.parquet HDBSCAN; do
     if [ -f source_data/$FNAME.tar.gz ]; then
          echo "$FNAME.tar.gz already exists, skipping download."
          continue
     fi
     echo "Downloading $FNAME"
     curl -fL -A "strive-pipeline" \
          -o source_data/$FNAME.tar.gz \
          "$RECORD_URL/$FNAME.tar.gz/content" || { echo "Download of $FNAME failed" >&2; rm -f source_data/$FNAME.tar.gz; exit 1; }
     echo "Extracting $FNAME.tar.gz"
     tar -xvzf source_data/$FNAME.tar.gz
done
