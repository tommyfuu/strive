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
       --gpu ${params.gpu} \
       --threads 40 -v 3
    """
}

// write the next process for ./foldseek/bin/foldseek search foldseek_output/query_db foldseek_output/ref_db foldseek_output/search_result tmp --max-seqs 1 --threads 40 -v 3

process step_2_search_query_db {

    publishDir "${params.output_dir}/step_2_search_query_db", mode: 'copy'

    input:
        path query_db_ss
        path ref_db_ss

    output:
        path "foldseek_output/search_result"

    script:
    """
    mkdir -p foldseek_output/ && \
    foldseek search \
       ${query_db_ss} \
       ${ref_db_ss} \
       foldseek_output/search_result \
       tmp \
       --max-seqs 1 \
       --threads 40 -v 3
    """
}
// Primary input (file of input files, one per line)

params.prostt5_weights = "${params.source_data_folder}/prostt5_weights" 
// it's "true" or "false" in the config file, but we want it to be 1 or 0 for the command line argument

workflow {
    
    step1_matches = step1_create_query_db(
        params.input_viruses,
        params.prostt5_weights,
    )

    // step2_results = step_2_search_query_db(
    //     step1_matches,
    //     params.ref_db_ss
    // )

    // step1_matches.collect()


}