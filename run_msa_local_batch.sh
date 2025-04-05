#!/bin/bash

# Set the working directory
cd /workdir

# Extract the necessary files (only needed the first time)
#tar xvf /home2/shared/alphafold/colabfold_cache.tar
#tar xvf /home2/shared/alphafold/colabfolddb.tar

# Run MSA for each batch
for i in $(seq 1 16); do
    # Define the current batch file
    myfasta="batch_${i}.fasta"
    
    # Copy the fasta file to the working directory
    cp /home2/chl4034/long_batches_remain_new/${myfasta} /workdir/

    # Create a separate output directory for each batch
    output_dir="/workdir/msa_result_long_remain_new/msas_result_new_batch_${i}"
    mkdir -p ${output_dir}

    # Run the colabfold_search using Singularity
    echo "Running colabfold_search on ${myfasta}..."
    singularity exec --bind /workdir/colabfold_cache:/cache \
                     --bind /workdir/colabfolddb:/db \
                     --bind $PWD --pwd $PWD \
                     /programs/colabfold-1.5.5/colabfold.sif \
                     colabfold_search --threads 88 --db-load-mode 0 \
                     --mmseqs /usr/local/envs/colabfold/bin/mmseqs \
                     ${myfasta} /db ${output_dir} >& log_${i}.log &

    # Wait for the current MSA generation to complete
    wait

    echo "MSA generation for ${myfasta} completed and saved in ${output_dir}."
done

echo "All MSA generations and copying completed."
