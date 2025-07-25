#!/usr/bin/env nextflow

/*
 * Pipeline parameters
 */

process step1_diamond_searching {

    publishDir "pipeline_products/", mode: 'copy'
    container 'alphafold_virome:0.1'


    input:
        path ref_fasta
        path query_fasta
        val virus_id

    output:
        path "matches_${virus_id}.tsv"
        path 'reference.dmnd'

    script:
    """
    python /workspace/alphafold_virome/scripts/matching_pipeline/step1_diamond_searching.py \
        --ref_fasta ${ref_fasta} \
        --query_fasta ${query_fasta} \
        --virus_id ${virus_id}
    """
}



// Primary input (file of input files, one per line)
params.ref_fasta = "${projectDir}/source_data/ref_database.fasta"
params.query_fasta = "${projectDir}/example/remained_proteins_1005.fasta"
params.virus_id = "new_virus_001"

workflow {
    step1_diamond_searching(
        params.ref_fasta,
        params.query_fasta,
        params.virus_id,
    )
}