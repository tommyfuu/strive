# Alphafold_virome
Leveraging AlphaFold for the functional classifications of viromes


1. Create a conda env and install nextflow along with it (be sure to use the most recent version of NextFlow
```
mamba create -n alphafoldvirome -c conda-forge -c bioconda python=3.10 nextflow==25.04.7
```
1. Pull source data from Zenodo (requires a Zenodo token)
```
bash zenodo_utils/zenodo_pull.sh ## this will have to change once we publish the Zenodo depo
```

1. Set up your Nextflow pipeline parameters: as an example please check out our `nextflow_params.json` file

1. Now you should be able to run! just by
```
## TODO: users should change the json file to the path of their own parameter json file
nextflow run matching_pipeline.nf -params-file nextflow_params.json 
```

