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

process step3_hdbscan_prediction {

    publishDir "pipeline_products/step3_hdbscan_prediction", mode: 'copy'
    // container 'alphafold_virome:0.1'
    container 'container/alphafold_virome.sif' // Apptainer container 

    input:
        path virus_profile
        path model_path
        path presence_absence_og
        val tsne_threshold
        val min_cluster_size
        val min_samples 
        val eps
        val run_jaccard
        val extract_nonzero

    output:
        path("new_points_summary.csv")
        path("*_dendrogram.png", optional: true)
        path("*_leaf_order.csv", optional: true)
        path("*_matrix.csv", optional: true)
        path("*_pairwise.csv", optional: true)
        path("tsne_cluster_plot_*.png", optional: true)
        path("*nonzero_feature_summary.csv", optional: true)

    script:
    """
    python /workspace/alphafold_virome/scripts/matching_pipeline/step3_hdbscan_prediction.py \
        --new_profile ${virus_profile} \
        --model_path ${model_path} \
        --presence_absence_og ${presence_absence_og} \
        --tsne_threshold ${tsne_threshold} \
        --min_cluster_size ${min_cluster_size} \
        --min_samples ${min_samples} \
        --eps ${eps} \
        --run_jaccard ${run_jaccard} \
        --extract_nonzero ${extract_nonzero}
    """

}

// Primary input (file of input files, one per line)

// step 1 parameters 
params.ref_fasta = "${projectDir}/source_data/ref_database.fasta"
// params.query_fasta = "${projectDir}/example/remained_proteins_1005.fasta"
params.query_fasta = "${projectDir}/source_data/matching_pipeline_test.fasta" 
params.virus_id = "new_virus_001"

// step 2 parameters 
params.presence_absence = "${projectDir}/source_data/presence_absence_matrix_new.fixed.parquet"
params.combined = "${projectDir}/source_data/combined_data_updated.csv"

// step 3 parameters
// params.virus_profile = "${projectDir}/pipeline_products/step2_viral_profile/virus_id_${params.virus_id}.parquet" // this is correct but replaced by the following for temporary testing
// params.virus_profile = "${projectDir}/source_data/cluster_164_159_samples_epi0.csv"
params.model_path = "${projectDir}/source_data/hdbscan_model_5_0_5_dedup_0623.pkl"
params.presence_absence_og = "${projectDir}/source_data/presence_absence_dedup_oneliner.parquet"
params.tsne_threshold = 50
params.min_cluster_size = 5
params.min_samples = 5
params.eps = 0
params.run_jaccard = true
params.extract_nonzero = true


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

    step3_hdbscan_prediction(
        step2_create_viral_profile.output[0],
        // params.virus_profile,
        params.model_path,
        params.presence_absence_og,
        params.tsne_threshold,
        params.min_cluster_size,
        params.min_samples,
        params.eps,
        params.run_jaccard,
        params.extract_nonzero
    )
}