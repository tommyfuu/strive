#!/usr/bin/env python3
'''create_viral_profile.py

Script to replicate the R create_viral_profile.R functionality using pandas.
'''

import argparse
import pandas as pd
import numpy as np
import os

def load_demo_data():
    # Create pseudo_matches dataset from R script demonstration
    data = {
        'qseqid': ['new_prot1']*3 + ['new_prot2']*3 + ['new_prot3']*3,
        'sseqid': [
            'MGV-GENOME-0329325_33', 'MGV-GENOME-0332866_17', 'MGV-GENOME-0328101_32',
            'MGV-GENOME-4428942_17', 'MGV-GENOME-0363650_33', 'MGV-GENOME-0276673_39',
            'MGV-GENOME-4429729_32', 'MGV-GENOME-0326504_14', 'MGV-GENOME-0331094_20'
        ],
        'representative': ['MGV-GENOME-0209656_32'] * 9,
        'pident': [98.5, 75.2, 82.3, 90.1, 90.1, 88.7, 60.4, 60.4, 99.9],
        'length': [210, 210, 210, 150, 150, 150, 320, 320, 320]
    }
    df = pd.DataFrame(data)
    df['mismatch'] = df['length'] - (df['length'] * df['pident'] / 100).round().astype(int)
    df['gapopen'] = np.random.choice([0,1,2], size=len(df))
    df['qstart'] = 1
    df['qend'] = [210]*3 + [150]*3 + [320]*3
    df['sstart'] = 1
    df['send'] = [210]*3 + [150]*3 + [320]*3
    df['evalue'] = [1e-50,1e-10,1e-20,1e-5,1e-6,1e-4,1e-2,1e-3,1e-100]
    df['bitscore'] = [500,200,300,250,260,240,100,110,600]
    return df

def get_representative_mapping(combined_data_path):
    """Load and create mapping from query_id to representative."""
    if not os.path.exists(combined_data_path):
        raise FileNotFoundError(f"Combined data file not found: {combined_data_path}")
    
    mapping_df = pd.read_csv(combined_data_path, index_col=0)
    return dict(zip(mapping_df['query_id'], mapping_df['representative']))

def step2_create_viral_profile(matches, presence_absence, output, virus_id, combined):
    # check if /workspace/pipeline_products/step2_viral_profile exists, if not create it
    os.makedirs('/workspace/pipeline_products/step2_viral_profile', exist_ok=True)

    print(f"Arguments parsed: matches={matches}, presence_absence={presence_absence}, "
          f"virus_id={virus_id}, output={output}, combined={combined}")

    # Load representative mapping
    try:
        rep_mapping = get_representative_mapping(combined)
        print(f"Loaded representative mapping from {combined}")
    except Exception as e:
        print(f"Warning: Could not load representative mapping: {e}")
        rep_mapping = {}

    if matches:
        print(f"Reading matches file from: {matches}")
        sep = ',' if matches.lower().endswith('.csv') else '\t'
        # attempt to read with header; fall back to headerless DIAMOND TSV if needed
        try:
            df = pd.read_csv(matches, sep=sep)
            if 'pident' not in df.columns or 'bitscore' not in df.columns:
                raise ValueError('Missing expected columns')
        except Exception:
            cols = ['qseqid','sseqid','pident','length','mismatch','gapopen','qstart','qend','sstart','send','evalue','bitscore']
            df = pd.read_csv(matches, sep=sep, header=None, names=cols)
        
        # recalculate mismatch to ensure consistency
        df['mismatch'] = df['length'] - (df['length'] * df['pident'] / 100).round().astype(int)
        
        # Map sseqid to representative using the mapping from combined_data_updated.csv
        df['representative'] = df['sseqid'].map(rep_mapping)
        # If no mapping found for some sseqids, use sseqid as representative
        df['representative'] = df['representative'].fillna(df['sseqid'])
        print("Applied representative mapping from combined_data_updated.csv")
    else:
        df = load_demo_data()
        print(f"Using demo matches data: DataFrame shape {df.shape}")

    df_sorted = df.sort_values(['pident','bitscore'], ascending=[False,False])
    best = df_sorted.drop_duplicates(subset=['qseqid'], keep='first').reset_index(drop=True)
    print(f"Selected best hits DataFrame: shape {best.shape}")


    query_to_virussubject_to_representative_dict = {}
    for index, row in best.iterrows():
        query_id = row['qseqid']
        virus_subject_id = row['sseqid']
        representative = row['representative']

        if query_id not in query_to_virussubject_to_representative_dict:
            query_to_virussubject_to_representative_dict[query_id] = {}

        query_to_virussubject_to_representative_dict[query_id][virus_subject_id] = representative

    # reverse generate a mapping from virussubject_id to representative
    virussubject_to_queryandrepresentative_dict = {}
    for query_id, virus_subject_to_representative in query_to_virussubject_to_representative_dict.items():
        for virus_subject_id, representative in virus_subject_to_representative.items():
            if virus_subject_id not in virussubject_to_queryandrepresentative_dict:
                virussubject_to_queryandrepresentative_dict[virus_subject_id] = {'query_ids': set(), 'representative': set()}
            # add to set
            virussubject_to_queryandrepresentative_dict[virus_subject_id]['query_ids'].add(query_id)
            virussubject_to_queryandrepresentative_dict[virus_subject_id]['representative'].add(representative)
    print(f"Generated mapping from query_id to virus_subject_id and representative: {len(query_to_virussubject_to_representative_dict)} entries")
    # Load presence/absence matrix
    pam = pd.read_parquet(presence_absence)

    # generate a new df where rows are virus_subject_id and columns are pam's columns, and values are 1 or 0 (1 only for this subject_id's representatives)
    rows = []
    all_pam_cols = pam.columns.tolist()
    for virus_subject_id, virus_subject_to_representative in virussubject_to_queryandrepresentative_dict.items():
        row = [0]*len(all_pam_cols)
        for representative in virus_subject_to_representative['representative']:
            row[all_pam_cols.index(representative)] = 1
        row = [virus_subject_id, ','.join(virus_subject_to_representative['query_ids'])] + row
        rows.append(row)
    
    profile_df = pd.DataFrame(rows, columns=['subject_id', 'mapped_query_ids'] + list(pam.columns))

    print(f"Final aligned profile: shape {profile_df.shape} with {profile_df.shape[0]} best matched existing viruses and their representatives")

    ## save to parquet
    profile_df.to_parquet(output, index=False)
    print(f'New profile written to {output}')

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Generate new viral presence/absence profile.')
    parser.add_argument('--matches', help='Path to matches CSV/TSV file with required columns')
    parser.add_argument('--presence_absence', required=True, help='Existing presence_absence_matrix_new.csv')
    parser.add_argument('--output', default='new_profile.csv', help='Output file path for new profile')
    parser.add_argument('--virus_id', default='new_virus_001', help='ID assigned to the new virus')
    parser.add_argument('--combined', required=True,
                      help='Path to combined_data_updated.csv containing representative mappings')
    args = parser.parse_args()
    step2_create_viral_profile(args.matches, args.presence_absence, args.output, args.virus_id, args.combined)

