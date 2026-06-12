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
        path "foldseek_output/query_db/" 

    script:
    """
    mkdir -p foldseek_output/query_db/ && \
    foldseek createdb \
       ${input_viruses} \
       foldseek_output/query_db/query_db \
       --prostt5-model ${prostt5_weights} \
       --gpu ${params.gpu} \
       --threads 40 -v 3
    """
}

// write the next process for ./foldseek/bin/foldseek search foldseek_output/query_db foldseek_output/ref_db foldseek_output/search_result tmp --max-seqs 1 --threads 40 -v 3

process step2_search_query_db {

    publishDir "${params.output_dir}/step2_search_query_db", mode: 'copy'

    input:
        path query_db_dir
        path ref_db_dir

    output:
        path "foldseek_output/search_result/"

    script:
    """

    mkdir -p foldseek_output/search_result && \
    foldseek search \
       ${query_db_dir}/query_db \
       ${ref_db_dir}/ref_3di_db \
       foldseek_output/search_result/search_result \
       tmp \
       --max-seqs 1 \
       --threads 40 -v 3 && \
    foldseek convertalis \
        ${query_db_dir}/query_db \
        ${ref_db_dir}/ref_3di_db \
        foldseek_output/search_result/search_result \
        foldseek_output/search_result/search_results.tsv \
        --format-output query,target,fident,evalue,bits --threads 40    
    """
}


// generate presence absence matrix
process step3_generate_presence_absence_matrix{

    publishDir "${params.output_dir}/step3_generate_presence_absence_matrix", mode: 'copy'

    input:
        path input_viruses
        path gut_virome_reference
        path search_results

    output:
        path "foldseek_output/"

    script:
    """
    mkdir -p foldseek_output/ && \
    python \
        /workspace/alphafold_virome/scripts/matching_pipeline/foldseek/generate_presence_absence_matrix.py \
        --input_viruses ${input_viruses} \
        --gut_virome_reference ${gut_virome_reference} \
        --search_results ${search_results}/search_results.tsv \
        --output_dir foldseek_output
    """
}

process step4_hdbscan_prediction {

    publishDir "${params.output_dir}/step4_hdbscan_prediction", mode: 'copy'

    input:
        path input_viruses
        path new_profile_dir
        path model_path
        val output_summary
        val tsne_threshold
        path original_data
        val extract_nonzero 
        val nonzero_output
        val max_jaccard_distance
        path cluster_name_csv
        val skip_default_tsne

    output:
        path "foldseek_output/"

    script:
    """
    export MPLCONFIGDIR=/tmp/matplotlib_cache && \
    mkdir -p foldseek_output/ $MPLCONFIGDIR && \
    python /workspace/alphafold_virome/scripts/matching_pipeline/step4_hdbscan_prediction.py \
        --input_viruses ${input_viruses} \
        --new_profile_dir ${new_profile_dir} \
        --model_path ${model_path} \
        --output_summary foldseek_output/${output_summary} \
        --tsne_threshold ${tsne_threshold} \
        --original_data ${original_data} \
        --extract_nonzero ${extract_nonzero} \
        --nonzero_output ${nonzero_output} \
        --max_jaccard_distance ${max_jaccard_distance} \
        --cluster_name_csv ${cluster_name_csv} \
        --skip_default_tsne ${skip_default_tsne} 
    """

}

params.prostt5_weights = "${params.source_data_folder}/prostt5_weights" 
params.gut_virome_reference = "${params.source_data_folder}/combined_data_updated.csv" 
params.hdbscan_model = "${params.source_data_folder}/HDBSCAN/hdbscan_model_5_0_5_dedup_0623.pkl" 
params.original_data = "${params.source_data_folder}/presence_absence_dedup_oneliner_filtered.parquet" 
params.cluster_name_csv = "${params.source_data_folder}/cluster_majority_name.csv" 

workflow {
    
    step1_matches_dir = step1_create_query_db(
        params.input_viruses,
        params.prostt5_weights,
    )

    step2_results = step2_search_query_db(
        step1_matches_dir,
        params.ref_db_dir
    )

    step3_results = step3_generate_presence_absence_matrix(
        params.input_viruses,
        params.gut_virome_reference,
        step2_results
    )
    step4_hdbscan_prediction(
        params.input_viruses,
        step3_results, 
        params.hdbscan_model, 
        params.output_summary,
        params.tsne_threshold,
        params.original_data, 
        params.extract_nonzero,
        params.nonzero_output, 
        params.max_jaccard_distance,
        params.cluster_name_csv,
        params.skip_default_tsne
    )

}
