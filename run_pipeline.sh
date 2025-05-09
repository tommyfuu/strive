#!/bin/bash 


### Arguments ###
# --tag <version>           : Container version tag (default: 0.1)
# --config-path <path>      : Absolute path to configuration file
# --singularity             : Use Singularity instead of Docker (flag)
# --build                   : Build the image before running (flag)
# --interactive             : Run the container interactively (flag)

TAG=0.1
CONFIG_PATH=$(pwd)/alphafold_virome/app/configs/process.json
# CONFIG_PATH=$(pwd)/app/configs/setup.json



bash container/run.sh \
    -tag $TAG \
    -config_path $CONFIG_PATH \
    --build \
    --singularity
