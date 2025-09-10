#!/bin/bash
## util for pulling data from Zenodo
TOKEN=$(cat zenodo.cert)

for FNAME in presence_absence_matrix_new.fixed.parquet combined_data_updated.csv matching_pipeline_test.fasta hdbscan_model_5_0_5_dedup_0623.pkl presence_absence_dedup_oneliner.parquet ref_database.fasta; do
     echo "Downloading $FNAME"
     curl -L -H "Authorization: Bearer B6C8cCBh5zDRqKlQb31S81F3MBuIAqBnCcgRYXKBnVwe0gkuAMIniPrsIA94" \
          -o source_data/$FNAME.tar.gz \
          "https://zenodo.org/api/files/c220ded9-a39e-41b2-8505-a754d974a033/$FNAME.tar.gz"
     echo "Extracting $FNAME.tar.gz"
     tar -xvzf source_data/$FNAME.tar.gz
done 
