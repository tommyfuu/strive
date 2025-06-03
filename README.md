# Alphafold_virome
Leveraging AlphaFold for the functional classifications of viromes


## Instruction
To run the pipeline:

#### 1 Specifying Configuration 
Please specify the file input and output paths of each step in the pipeline in the configuration json files. For example, please see [here](https://github.com/tommyfuu/Alphafold_virome/blob/container-dev/alphafold_virome/app/configs/matching_pipeline.json) for the matching pipeline. Importantly, please note that the `workspace` directory in the docker/singularity container is mounted to the mother directory (Alphafold_virome), so please specify your file paths as such.

#### 2 Ensure Container Sanity
Depends on whether you wish to run locally or on a computing cluster, you may wish to use Docker (when you have root privileges) or Singularity. We provide [Dockerfile](https://github.com/tommyfuu/Alphafold_virome/blob/container-dev/container/Dockerfile) and [Singularity file](https://github.com/tommyfuu/Alphafold_virome/blob/container-dev/container/Dockerfile) to make it convenient for you to reconstruct the containerized environment in which to run the pipeline. Please double-check the files to ensure their correctness. 

Specifically, it should do four things, please be sure that the paths are correct:
- Load the base image, which is a collab-fold Docker image.
- Make necessary directories in the container and mount the container directories to local directories as needed.
- Install the packaged code base for virome classification.
- Install necesssary dependencies.

#### 3 Run the containerized code
You can run the matching pipeline by:
```
### you need to be running the following code in a local env with python>=3.8
python run_pipeline.py -o match -b -i -s 
```

Arguments:
- `-o` or `--option`: pipeline option, currently only `"match"` is implemented.
- `-b` or `--build`: build (True) or not (False), has to be True the first time you run the pipeline to build the Docker/Singularity image.
- `-i` or `--interactive`: load the interactive environment after finishing running the pipeline (True) or not (False).
- `-s` or `--singularity`: Use singularity (True) or Docker (False).
- `--config_path` : Path to a json configuration file for a given method, note this overrides the `-o` argument. See example configurations in `alphafold_virome/app/configs/`
