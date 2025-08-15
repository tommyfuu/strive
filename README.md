# Alphafold_virome
Leveraging AlphaFold for the functional classifications of viromes


1. Create a conda env and install nextflow along with it
```
mamba create -n alphafoldvirome -c conda-forge -c bioconda python=3.10 nextflow
```

2. Run the following script to build the Docker or Appertainer/Singularity image depending on your choice
```
python3 run_pipeline.py -b -s # remove -s if you do Docker instead of Appertainer 
## TODO: better way to build the image
```

3. If you run in Docker, you may also need to uncomment the config file to assign compute to the image (nextflow.config)

4. Set up your Nextflow pipeline parameters: as an example please check out our `nextflow_params.json` file

4. Now you should be able to run! just by
```
## TODO: users should change the json file to the path of their own parameter json file
nextflow run matching_pipeline.nf -params-file nextflow_params.json 
```

