#!/bin/bash 
CONFIG_PATH=$3
CONFIG_PATH_CONTAINER=/app/configs/$(basename $CONFIG_PATH)
docker run \
    --rm \
    -it \
    -v "$(pwd)/example:/app/example" \
    -v "$CONFIG_PATH:$CONFIG_PATH_CONTAINER" \
    alphafold_virome:$1 \
    bash
