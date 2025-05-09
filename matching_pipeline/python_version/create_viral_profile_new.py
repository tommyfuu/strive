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

def main():
    # parser = argparse.ArgumentParser(description='Generate new viral presence/absence profile.')
    # parser.add_argument('--matches', help='Path to matches CSV/TSV file with required columns')
    # parser.add_argument('--presence_absence', required=True, help='Existing presence_absence_matrix_new.csv')
    # parser.add_argument('--output', default='new_profile.csv', help='Output file path for new profile')
    # parser.add_argument('--virus_id', default='new_virus_001', help='ID assigned to the new virus')
    # parser.add_argument('--combined', required=True,
    #                   help='Path to combined_data_updated.csv containing representative mappings')
    # args = parser.parse_args()
    matches = args.matches
    presence_absence = args.presence_absence
    output = args.output
    virus_id = args.virus_id
    combined = args.combined


matches = '/home2/cf497/Alphafold_virome/matching_pipeline/python_version/diamond_project/test_matches.tsv'
presence_absence = '/home2/cf497/Alphafold_virome/source_data/presence_absence_matrix_new.csv'
output = 'new_profile.csv'
virus_id = 'new_virus_001'
combined = '/home2/cf497/Alphafold_virome/source_data/combined_data_updated.csv'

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
    # print(f"Using demo matches data: DataFrame shape {df.shape}, columns {df.columns.tolist()}")
    print(f"Using demo matches data: DataFrame shape {df.shape}")

df_sorted = df.sort_values(['pident','bitscore'], ascending=[False,False])
best = df_sorted.drop_duplicates(subset=['qseqid'], keep='first').reset_index(drop=True)
# print(f"Selected best hits DataFrame: shape {best.shape}, sample:\n{best.head().to_string(index=False)}")
print(f"Selected best hits DataFrame: shape {best.shape}")

virus_to_representative = dict(zip(
    best['qseqid'], best['representative']))

representative_to_virus_allow_multiple = {}
for virus, representative in virus_to_representative.items():
    if representative not in representative_to_virus_allow_multiple:
        representative_to_virus_allow_multiple[representative] = []
    representative_to_virus_allow_multiple[representative].append(virus)

pam = pd.read_csv(presence_absence, index_col=0)
# print(f"Loaded presence_absence matrix: shape {pam.shape}, columns {list(pam.columns)}")
print(f"Loaded presence_absence matrix: shape {pam.shape}")

reps = best[['representative']].drop_duplicates().copy()

viral_protein_features = pam.columns.tolist()
final_columns = ['representative', 'virus_ids'] + viral_protein_features

final_profile = pd.DataFrame(columns=final_columns)
for representative, viruses in representative_to_virus_allow_multiple.items():
    # print(f"Processing representative {representative} with viruses: {viruses}")
    # print(f"Processing representative {representative} with viruses: {viruses}")
    current_protein_features = pam.loc[representative].values
    row = [representative, ','.join(viruses)] + current_protein_features.tolist()
    # TODO: append row to final_profile



    final_profile = final_profile.append(row, ignore_index=True)
reps['presence'] = 1
profile = reps.pivot(columns='representative',
                        values='presence')\
                .fillna(0).astype(int)
# print(f"Pivoted profile DataFrame: shape {profile.shape}, columns {list(profile.columns)}")
print(f"Pivoted profile DataFrame: shape {profile.shape}")
# profile.insert(0,'virus_id', virus_id)

# Add virus_id to the profile DataFrame, where virus_id is mapped by the representative
profile['virus_id'] = profile.index.map(lambda x: virus_to_representative.get(x, x))


all_cols = pam.columns.tolist()
for col in all_cols:
    if col not in profile.columns:
        profile[col] = 0
    profile = profile[all_cols]
    # print(f"Final aligned profile: shape {profile.shape}, columns {list(profile.columns)}")
    print(f"Final aligned profile: shape {profile.shape}")

    profile.to_csv(output, index=False)
    print(f'New profile written to {output}')

if __name__ == '__main__':
    main()


# how to run the script
# python3 create_viral_profile.py \
#  --presence_absence /home2/cf497/Alphafold_virome/source_data/presence_absence_matrix_new.csv \
#  --combined /home2/cf497/Alphafold_virome/source_data/combined_data_updated.csv \
#  --matches /home2/cf497/Alphafold_virome/matching_pipeline/python_version/diamond_project/test_matches.tsv \
#  --virus_id new_virus_001 \
#  --output new_profile.csv