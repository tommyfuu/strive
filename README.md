# Alphafold_virome
- This branch is for the re-structured pipeline with 3DI and foldseek
- **Note: The GPU enabled pipeline requires CUDA version 11.0+**
## Pipeline files
1. `3di_pipeline.nf` new simple working pipeline 
1. `nextflow_params_3di.json` configuration parameters for running the pipeline.
1. `nextflow.config` configuraiton for nextflow. Only reach change is going to run for the image sif file not singulairty hub. 

## Running 
1. Need to rebuild the image. `python run_pipeline.py -s -b`
1. Store prostt5 modle weights in `source_data/prostt5_weights/`
1. Run the pipeline `nextflow run 3di_pipeline.nf -params-file nextflow_params_3di.json`