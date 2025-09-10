#!/usr/bin/env nextflow

/*
 * Pipeline parameters
 */

process step1_diamond_searching {

    publishDir "${params.output_dir}/step1_diamond_outputs", mode: 'copy'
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

    publishDir "${params.output_dir}/step2_viral_profile", mode: 'copy'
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

    publishDir "${params.output_dir}/step3_hdbscan_prediction", mode: 'copy'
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
    export MPLCONFIGDIR=\$PWD/mpl_cache
    mkdir -p \$MPLCONFIGDIR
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
params.ref_fasta = "${params.source_data_folder}/ref_database.fasta"
params.query_fasta = "${params.source_data_folder}/${params.query_fasta_name}" 

// step 2 parameters 
params.presence_absence = "${params.source_data_folder}/presence_absence_matrix_new.fixed.parquet"
params.combined = "${params.source_data_folder}/combined_data_updated.csv"

// step 3 parameters
params.model_path = "${params.source_data_folder}/hdbscan_model_5_0_5_dedup_0623.pkl"
params.presence_absence_og = "${params.source_data_folder}/presence_absence_dedup_oneliner.parquet"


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