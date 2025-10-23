#!/usr/bin/env nextflow

/*
 * Pipeline parameters
 */

process step1_diamond_searching {

    publishDir "${params.output_dir}/step1_diamond_outputs", mode: 'copy'

    input:
        path ref_fasta
        tuple val(virus_id), path(query_fasta)

    output:
        tuple path("matches_${virus_id}.tsv"), val(virus_id)

    script:
    """
    python /workspace/alphafold_virome/scripts/matching_pipeline/step1_diamond_searching.py \
        --ref_fasta ${ref_fasta} \
        --query_fasta ${query_fasta} \
        --virus_id "${virus_id}"
    """
}

process step2_create_viral_profile {

    publishDir "${params.output_dir}/step2_viral_profile", mode: 'copy'


    input:
        path presence_absence
        path combined
        tuple path(matches), val(virus_id)

    output:
        path "virus_id_${virus_id}.parquet"

    script:
    """
    python /workspace/alphafold_virome/scripts/matching_pipeline/step2_create_viral_profile.py \
        --matches ${matches} \
        --presence_absence ${presence_absence} \
        --virus_id "${virus_id}" \
        --combined ${combined}
    """
}


process step2b_merge_viral_profiles {

    input:
      path virus_profiles
      path virus_dir
    output:
      path "${virus_dir}"
    script:
    """
    python /workspace/alphafold_virome/scripts/matching_pipeline/step2b_merge_viral_profiles.py \
        --step_2_output_folder "${virus_dir}/step2_viral_profile"
    """
}


process step3_hdbscan_prediction {

    publishDir "${params.output_dir}/step3_hdbscan_prediction", mode: 'copy'

    input:
        path virus_dir
        path model_path
        path original_data
        val tsne_threshold
        val min_cluster_size
        val min_samples 
        val eps
        val run_jaccard
        val extract_nonzero
        val generate_tsne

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
        --new_profile "${virus_dir}/step2_viral_profile/combined_viral_profiles.parquet" \
        --model_path ${model_path} \
        --original_data ${original_data} \
        --tsne_threshold ${tsne_threshold} \
        --min_cluster_size ${min_cluster_size} \
        --min_samples ${min_samples} \
        --eps ${eps} \
        --run_jaccard ${run_jaccard} \
        --extract_nonzero ${extract_nonzero} \
        --generate_tsne ${params.generate_tsne}
    """

}

// Primary input (file of input files, one per line)

// step 1 parameters 
params.ref_fasta = "${params.source_data_folder}/ref_database.fasta"    

params.virus_files = "${params.virus_folder}/*.fasta"
virus_channel = Channel.fromPath( params.virus_files, checkIfExists: true )
                      .map { it -> [it.baseName, it] }
// step 2 parameters 
params.presence_absence = "${params.source_data_folder}/presence_absence_matrix_new.fixed.parquet"
params.combined = "${params.source_data_folder}/combined_data_updated.csv"

// step 3 parameters
params.model_path = "${params.source_data_folder}/hdbscan_model_5_0_5_dedup_0623.pkl"
params.original_data = "${params.source_data_folder}/presence_absence_dedup_oneliner.parquet"


workflow {

    

    step1_diamond_searching(
        params.ref_fasta,
        virus_channel,
    )

    step2_profiles = step2_create_viral_profile(
        params.presence_absence,
        params.combined,
        step1_diamond_searching.output
    )

    step2b_merge_viral_profiles(
        step2_profiles.collect(), 
        params.output_dir
    )
    
    step3_hdbscan_prediction(
        step2b_merge_viral_profiles.output[0],
        params.model_path,
        params.original_data,
        params.tsne_threshold,
        params.min_cluster_size,
        params.min_samples,
        params.eps,
        params.run_jaccard,
        params.extract_nonzero,
        params.generate_tsne
    )
}