#!/usr/bin/env nextflow

/*
 * Pipeline parameters
 */

process step1_diamond_searching {

    publishDir "pipeline_products/step1_diamond_outputs", mode: 'copy'
    // container 'alphafold_virome:0.1' // Docker container 
    container 'container/alphafold_virome.sif' // Apptainer container 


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

process step2_create_viral_profile {

    publishDir "pipeline_products/step2_viral_profile", mode: 'copy'
    // container 'alphafold_virome:0.1'
    container 'container/alphafold_virome.sif' // Apptainer container 


    input:
        path presence_absence
        path combined
        path matches
        val virus_id

    output:
        path "virus_id_new_virus_001.parquet"

    script:
    """
    python /workspace/alphafold_virome/scripts/matching_pipeline/step2_create_viral_profile.py \
        --matches ${matches} \
        --presence_absence ${presence_absence} \
        --virus_id ${virus_id} \
        --combined ${combined}
    """
}


// Primary input (file of input files, one per line)

// step 1 parameters 
params.ref_fasta = "${projectDir}/source_data/ref_database.fasta"
params.query_fasta = "${projectDir}/example/remained_proteins_1005.fasta"
params.virus_id = "new_virus_001"

// step 2 parameters 
params.presence_absence = "${projectDir}/source_data/presence_absence_matrix_new.fixed.parquet"
params.combined = "${projectDir}/source_data/combined_data_updated.csv"

workflow {
    step1_diamond_searching(
        params.ref_fasta,
        params.query_fasta,
        params.virus_id,
    )

    step2_create_viral_profile(
        params.presence_absence,
        params.combined,
        step1_diamond_searching.output[0],
        params.virus_id
    )
}