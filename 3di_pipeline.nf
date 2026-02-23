#!/usr/bin/env nextflow

/*
 * Pipeline parameters
 */

process step1_create_query_db {

    publishDir "${params.output_dir}/step1_create_query_db", mode: 'copy'

    input:
        path input_viruses
        path prostt5_weights


    output:
        path "foldseek_output/query_db_ss"

    script:
    """
    mkdir -p foldseek_output/ && \
    foldseek createdb \
       ${input_viruses} \
       foldseek_output/query_db \
       --prostt5-model ${prostt5_weights} \
       --threads 40 -v 3
    """
}

// Primary input (file of input files, one per line)

params.prostt5_weights = "${params.source_data_folder}/prostt5_weights"    

workflow {
    
    step1_matches = step1_create_query_db(
        params.input_viruses,
        params.prostt5_weights,
    )

    // step1_matches.collect()


}