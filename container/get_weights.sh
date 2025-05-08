#!/bin/bash
docker run --user $(id -u) -ti --rm \
  -v $(pwd)/collabfold_cahce:/cache:rw \
  alphafold_virome:$1 \
  python -m colabfold.download
