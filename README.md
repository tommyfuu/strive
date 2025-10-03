# Alphafold_virome
Leveraging AlphaFold for the functional classifications of viromes


1. Create a conda env and install nextflow along with it (be sure to use the most recent version of NextFlow
```
mamba create -n alphafoldvirome -c conda-forge -c bioconda python=3.10 nextflow==25.04.7
```
1. Obtain the container image 
    - If you simply wish to run the pipeline with the example or your own inputs without alternating the pipeline, you can pull Singularity image from SylabsCloud:
      - Enable Apptainer pulling from SylabsCloud if needed
        - if not already done add SylabsCloud as a remote for Apptrainer with with `apptainer remote add --no-login SylabsCloud cloud.sycloud.io`
        - Then enable Apptainer to pull from SylabsCloud with `apptainer remote use SylabsCloud`
      - pull the image from SylabsCloud by running `apptainer pull --arch amd64 container/alphafold_virome.sif library://buzgalbraith/alphafold_virome/alphafold_virome:0.1`
      - if you run into any problems, try running `apptainer cache clean` and then pull the image again 
    - If you wish to make changes to the pipeline, you can rebuild the image with singulairty or docker `python3 run_pipeline.py -b -s # remove -s if you do Docker instead of Appertainer `
1. Optinal: Pull example data from Zenodo (requires a Zenodo token)
```
bash zenodo_utils/zenodo_pull.sh ## this will have to change once we publish the Zenodo depo
```

1. If you run in Docker, you may also need to uncomment the config file to assign compute to the image (nextflow.config)

1. Set up your Nextflow pipeline parameters: as an example please check out our `nextflow_params.json` file

1. Now you should be able to run! just by
```
## TODO: users should change the json file to the path of their own parameter json file
nextflow run matching_pipeline.nf -params-file nextflow_params.json 
```

