echo $1
docker run --rm \
    -v $(pwd)/collabfold_db:/db:rw \
    alphafold_virome:$1 \
    bash -c "export MMSEQS_NO_INDEX=1 && bash /app/setup_databases.sh /db"
