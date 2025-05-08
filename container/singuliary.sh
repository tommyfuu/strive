#!/bin/bash

TAG=0.1
CONFIG_PATH=$(pwd)/app/configs/process.json
CONFIG_PATH_CONTAINER="/app/configs/$(basename "$CONFIG_PATH")"

# write docker image to tar file
docker save alphafold_virome:$TAG -o container/alphafold_virome.tar

# build a singularity image from the existing docker file
sudo -E singularity build container/alphafold_virome.sif docker-archive:container/alphafold_virome.tar

# run the singularity image

singularity exec \
    -B "$(pwd)/example:/app/example" \
    -B "$CONFIG_PATH:$CONFIG_PATH_CONTAINER" \
    container/alphafold_virome.sif \
    bash -c "python3 /app/main.py --config_path $CONFIG_PATH_CONTAINER"