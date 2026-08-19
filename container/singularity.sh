#!/bin/bash

TAG=0.1
CONFIG_PATH=$(pwd)/app/configs/process.json
CONFIG_PATH_CONTAINER="/app/configs/$(basename "$CONFIG_PATH")"

# write docker image to tar file
docker save alphafold_virome:$TAG -o container/alphafold_virome.tar

# build a singularity image from the existing docker file
sudo -E singularity build container/alphafold_virome.sif docker-archive:container/alphafold_virome.tar


# Check if the nvidia-smi command exists and runs successfully
if command -v nvidia-smi &> /dev/null && nvidia-smi &> /dev/null; then
    echo "GPU detected. Running with --nv and --gpu 1..."
    GPU_FLAG="--nv"
    FOLDSEEK_GPU="--gpu 1"
else
    echo "No GPU detected. Falling back to CPU..."
    GPU_FLAG=""
    FOLDSEEK_GPU="--gpu 0"
fi

# run the singularity image
singularity exec ${GPU_FLAG} \
    -B "$(pwd)/example:/app/example" \
    -B "$CONFIG_PATH:$CONFIG_PATH_CONTAINER" \
    container/alphafold_virome.sif \
    bash -c "python3 /app/main.py --config_path $CONFIG_PATH_CONTAINER"