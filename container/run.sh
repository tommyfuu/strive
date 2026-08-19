# #!/bin/bash 

## setup args 
TAG=$2
CONFIG_PATH=$4
CONFIG_DIR=$(dirname $CONFIG_PATH)
CONFIG_DIR_CONTAINER=/workspace/alphafold_virome/app/configs
CONFIG_PATH_CONTAINER=$CONFIG_DIR_CONTAINER/$(basename $CONFIG_PATH)
SINGULARITY=false
BUILD=false
INTERACTIVE=false
for arg in "$@"; do
    case "$arg" in
        --singularity)
            SINGULARITY=true
            ;;
        --interactive)
            INTERACTIVE=true
            ;;
        --build)
            BUILD=true
            ;;
    esac
done

## build image if need to build it. 
if $BUILD; then 
    if $SINGULARITY; then 
        echo "building singularity image"
        ## likely want to add some code to pull this from somewhere 
        docker save alphafold_virome:$TAG -o container/alphafold_virome.tar
        singularity build container/alphafold_virome.sif \
            docker-archive:container/alphafold_virome.tar
    else
        echo "building docker image"
        bash container/build.sh $TAG
    fi
fi


if $INTERACTIVE; then 
   if $SINGULARITY; then 
	    echo "running interactivly with singularity"
	    singularity shell \
		-B "$(pwd)/example:/app/example" \
		-B "$CONFIG_DIR:$CONFIG_DIR_CONTAINER" \
		-B $(pwd)/collabfold_db:/workspace/db:rw \
		-B $(pwd)/collabfold_cahce:/workspace/cache:rw \
		-B $(pwd)/example:/workspace/example \
		-B $(pwd)/alphafold_virome:/workspace/alphafold_virome \
		container/alphafold_virome.sif 
    else 
	    echo "running interactive using docker"
	    docker run \
		--rm \
		-it \
		-v "$(pwd)/example:/app/example" \
		-v "$CONFIG_PATH:$CONFIG_PATH_CONTAINER" \
		-v $(pwd)/collabfold_db:/workspace/db:rw \
		-v $(pwd)/collabfold_cahce:/workspace/cache:rw \
		-v $(pwd)/example:/workspace/example \
		-v $(pwd)/alphafold_virome:/workspace/alphafold_virome \
		alphafold_virome:$TAG \
		bash 
	fi
else
	## run pipeline 
	if $SINGULARITY; then 
	    echo "running singularity image"
	    singularity exec \
		-B "$(pwd)/example:/app/example" \
		-B "$CONFIG_DIR:$CONFIG_DIR_CONTAINER" \
		-B $(pwd)/collabfold_db:/workspace/db:rw \
		-B $(pwd)/collabfold_cahce:/workspace/cache:rw \
		-B $(pwd)/example:/workspace/example \
		-B $(pwd)/alphafold_virome:/workspace/alphafold_virome \
		container/alphafold_virome.sif \
		bash -c "python3 /workspace/alphafold_virome/app/main.py --config_path $CONFIG_PATH_CONTAINER"
	else
	    echo "running docker image"
	    docker run \
		--rm \
		-v "$(pwd)/example:/app/example" \
		-v "$CONFIG_PATH:$CONFIG_PATH_CONTAINER" \
		-v $(pwd)/collabfold_db:/workspace/db:rw \
		-v $(pwd)/collabfold_cahce:/workspace/cache:rw \
		-v $(pwd)/example:/workspace/example \
		-v $(pwd)/alphafold_virome:/workspace/alphafold_virome \
		alphafold_virome:$TAG \
		bash -c " \
		python3 /workspace/alphafold_virome/app/main.py \
		--config_path $CONFIG_PATH_CONTAINER"
	fi
fi

