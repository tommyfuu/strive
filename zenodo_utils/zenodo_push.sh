#!/bin/bash
## util for pushing data to zenodo  

TOKEN=$(cat zenodo.cert)

for FNAME in presence_absence_matrix_new.fixed.parquet combined_data_updated.csv matching_pipeline_test.fasta hdbscan_model_5_0_5_dedup_0623.pkl presence_absence_dedup_oneliner.parquet ref_database.fasta; do
     echo "compressing $FNAME"
     tar -czf $FNAME.tar.gz source_data/$FNAME
     echo "uploading $FNAME"
     curl --progress-bar \
          -H "Authorization: Bearer $TOKEN" \
          -X PUT \
          --upload-file $FNAME.tar.gz  \
          "https://zenodo.org/api/files/c220ded9-a39e-41b2-8505-a754d974a033/$FNAME.tar.gz"
done

