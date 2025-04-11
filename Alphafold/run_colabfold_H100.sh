#!/bin/bash

cd /workdir

# Function to run batches on a specific GPU
# Parameters: gpu, start, end, increment
run_batch() {
    local gpu=$1
    local start=$2
    local end=$3
    local increment=$4

    for i in $(seq ${start} ${increment} ${end}); do
        myfasta="batch_${i}.fasta"

        # Define the correct MSA output directory for the current batch
        msa_output="/workdir/msa_result_long_remain_new/msas_result_new_batch_${i}"

        # Ensure the MSA directory exists
        if [ ! -d "${msa_output}" ]; then
            echo "Error: MSA directory ${msa_output} does not exist for batch ${i}."
            exit 1
        fi

        # Create a separate output folder for each batch
        batch_output="/workdir/colabfold_result_long_remain_new/${myfasta}_predictions"
        mkdir -p ${batch_output}

        # Set the writable cache directory for Matplotlib
        export MPLCONFIGDIR=/workdir/matplotlib_cache_${gpu}

        # Run ColabFold on the assigned GPU
        echo "Running ColabFold on GPU ${gpu} for ${myfasta}..."
        NVIDIA_VISIBLE_DEVICES=${gpu} singularity exec --nv --nvccli --contain \
            --bind /home2/chl4034 \
            --bind /local/local_data/colabfold_cache:/cache \
            --bind $PWD --pwd $PWD \
            /programs/colabfold-1.5.5/colabfold.sif colabfold_batch ${msa_output} ${batch_output} \
            --num-recycle 1 --num-models 1

        # List the contents of the batch output directory to check the output
        echo "Listing contents of ${batch_output}:"
        ls -l ${batch_output}

        # Copy all PDB files generated to the results directory in a separate folder for each batch
        result_folder="/home2/chl4034/myresult_long_remain_new_2/batch_${i}_results"
        mkdir -p ${result_folder}
        echo "Copying PDB files to the results directory for ${myfasta}..."
        cp -r ${batch_output}/* ${result_folder}/

        echo "Processing for ${myfasta} completed and saved in ${result_folder}."
    done
}

# Run even-numbered batches on GPU 1 (batches: 8, 10)
run_batch 1 4 6 2 &

# Run odd-numbered batches on GPU 0 (batches: 7, 9)
run_batch 0 5 5 2 &

# Wait for both processes to finish
wait

echo "All batch processing for batches 7 - 10 are completed."
