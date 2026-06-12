#!/bin/bash
## util for pushing data to zenodo  

TOKEN=$(cat zenodo.cert)

for FNAME in 10_testing_viruses_sequence.fasta 3di_reference_db prostt5_weights combined_data_updated.csv presence_absence_dedup_oneliner_filtered.parquet HDBSCAN cluster_majority_name.csv; do
     echo "compressing $FNAME"
     tar -czf $FNAME.tar.gz source_data/$FNAME
     echo "uploading $FNAME"
     curl --progress-bar \
          -H "Authorization: Bearer B6C8cCBh5zDRqKlQb31S81F3MBuIAqBnCcgRYXKBnVwe0gkuAMIniPrsIA94" \
          -X PUT \
          --upload-file $FNAME.tar.gz  \
          "https://zenodo.org/api/files/d840c2c4-ccc9-4c42-ba90-21a5a50ae6d2/$FNAME.tar.gz"
done

