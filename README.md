# Alphafold_virome
Leveraging AlphaFold for the functional classifications of viromes


Create a conda env and install nextflow along with it
```
mamba create -n alphafoldvirome -c conda-forge -c bioconda python=3.10 nextflow
```

Run the following script to build the Docker or Appertainer/Singularity image depending on your choice
```
python3 run_pipeline.py -b -s # remove -s if you do Docker instead of Appertainer 
## TODO: better way to build the image
```

If you run in Docker, you may also need to uncomment the config file to assign compute to the image (nextflow.config)

Now you should be able to run! just by
```
## TODO: edit so that users can define paths in a separate file
nextflow run matching_pipeline.nf 
```

