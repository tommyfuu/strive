#!/bin/bash
## util for pulling data from Zenodo

# Zenodo access token: set ZENODO_TOKEN, or put the token in a file named zenodo.cert (never commit it)
ZENODO_TOKEN="${ZENODO_TOKEN:-$(cat zenodo.cert 2>/dev/null)}"
if [ -z "$ZENODO_TOKEN" ]; then
     echo "Error: set ZENODO_TOKEN or create zenodo.cert with your Zenodo access token." >&2
     exit 1
fi

mkdir -p source_data
for FNAME in cluster_majority_name.csv 10_testing_viruses_sequence.fasta 3di_reference_db prostt5_weights combined_data_updated.csv presence_absence_dedup_oneliner_filtered.parquet HDBSCAN; do
     if [ -f source_data/$FNAME.tar.gz ]; then
         echo "$FNAME.tar.gz already exists, skipping download."
         continue
     else
          echo "Downloading $FNAME"
          curl -L -H "Authorization: Bearer $ZENODO_TOKEN" \
               -o source_data/$FNAME.tar.gz \
               "https://zenodo.org/api/files/d840c2c4-ccc9-4c42-ba90-21a5a50ae6d2/$FNAME.tar.gz"
          echo "Extracting $FNAME.tar.gz"
          tar -xvzf source_data/$FNAME.tar.gz
     fi
done 
