#!/bin/bash
## util for pulling data from Zenodo

mkdir -p source_data
for FNAME in cluster_majority_name.csv 10_testing_viruses_sequence.fasta 3di_reference_db prostt5_weights combined_data_updated.csv presence_absence_dedup_oneliner_filtered.parquet HDBSCAN; do
     echo "Downloading $FNAME"
     curl -L -H "Authorization: Bearer B6C8cCBh5zDRqKlQb31S81F3MBuIAqBnCcgRYXKBnVwe0gkuAMIniPrsIA94" \
          -o source_data/$FNAME.tar.gz \
          "https://zenodo.org/api/files/d840c2c4-ccc9-4c42-ba90-21a5a50ae6d2/$FNAME.tar.gz"
     echo "Extracting $FNAME.tar.gz"
     tar -xvzf source_data/$FNAME.tar.gz
done 
