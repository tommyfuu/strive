# Alphafold_virome
- This branch is for the re-structured pipeline with 3DI and foldseek
- **Note: The GPU enabled pipeline requires CUDA version 11.0+**
## Pipeline files
1. `3di_pipeline.nf` new simple working pipeline 
1. `nextflow_params_3di.json` configuration parameters for running the pipeline.
1. `nextflow.config` configuraiton for nextflow. Only reach change is going to run for the image sif file not singulairty hub. 

## Running 
1. create the conda env with `mamba create -n alphafoldvirome -c conda-forge -c bioconda python=3.10 nextflow==25.04.7`
1. activate the environemnt `conda activate alphafoldvirome`
1. install the package locally `pip install -e ./`
1. Rebuild the image. `python run_pipeline.py -s -b`
1. Pull the source data from Zenodo `bash zenodo_utils/zenodo_pull.sh`
1. Changes paths in `nextflow_params_3di.json`
1. Change `process.container` path in `nextflow.config`
1. Run the pipeline `nextflow run 3di_pipeline.nf -params-file nextflow_params_3di.json`