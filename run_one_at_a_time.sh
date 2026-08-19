#!/bin/bash 
working_dir=$(pwd)
mkdir -p ${working_dir}/source_data/single_viruses/
mkdir -p ${working_dir}/pipeline_products/single_viruses/
for sample in ${working_dir}/source_data/viruses/*.fasta; do
    echo "working on sample ${sample}"
    sample_path=$(basename "$sample")
    sample_name=${sample_path%.*}
    virus_folder=${working_dir}/source_data/single_viruses/${sample_name}
    output_dir=${working_dir}/pipeline_products/single_viruses/${sample_name}
    ## copy that virus fasta into its own directory 
    mkdir -p $virus_folder $output_dir
    cp $sample $virus_folder
    ## update the nextflow params 
    python ${working_dir}/update_nf_params.py \
        --virus_folder $virus_folder \
        --output_dir $output_dir
    ## run the next flow pipeline 
    time nextflow run matching_pipeline.nf -params-file nextflow_params_single_virus.json 
done;