#!/bin/bash 
docker build -f container/Dockerfile -t alphafold_virome:$1 ./