#!/usr/bin/env python3
"""
Generate presence-absence matrix for testing viruses
Matches protein sequences against reference database and creates 10 x 54465 matrix
"""

import pandas as pd
import re
from pathlib import Path
from collections import defaultdict
import argparse



def extract_virus_name(header):
    """
    Extract virus name from FASTA header
    Example: ">YP_009202732.1 |RIIA lysis inhibitor [Escherichia phage QL01]"
    Returns: "Escherichia phage QL01"
    """
    match = re.search(r'\[([^\]]+)\]', header)
    if match:
        return match.group(1)
    return None

def parse_fasta_virus_proteins(fasta_file):
    """
    Parse FASTA and group protein IDs by virus name
    Returns: {virus_name: [protein_ids]}
    """
    virus_proteins = defaultdict(list)
    
    with open(fasta_file, 'r') as f:
        current_protein_id = None
        current_virus = None
        
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                # Extract protein ID (first part before space or |)
                header = line[1:]
                protein_id = header.split()[0]
                
                # Extract virus name
                virus_name = extract_virus_name(header)
                
                if virus_name:
                    current_protein_id = protein_id
                    current_virus = virus_name
                    virus_proteins[virus_name].append(protein_id)
    
    return dict(virus_proteins)

def load_representative_mapping(csv_file):
    """
    Load mapping from query_id to representative from combined_data_updated.csv
    Returns: {query_id: representative}
    """
    print(f"Loading reference database mapping from {csv_file}...")
    df = pd.read_csv(csv_file, usecols=['query_id', 'representative'], low_memory=False)
    
    # Create mapping dictionary
    mapping = dict(zip(df['query_id'], df['representative']))
    
    print(f"Loaded {len(mapping)} query_id -> representative mappings")
    print(f"Unique representatives: {df['representative'].nunique()}")
    
    return mapping, df['representative'].unique()

def process_search_results(search_tsv, virus_proteins, id_to_rep_mapping, all_representatives):
    """
    Process foldseek search results and create presence-absence matrix
    
    Args:
        search_tsv: Path to foldseek search results
        virus_proteins: {virus_name: [protein_ids]}
        id_to_rep_mapping: {query_id: representative}
        all_representatives: List of all unique representatives (should be 54465)
    
    Returns:
        DataFrame with shape (n_viruses, n_representatives + 1)
    """
    print(f"\nProcessing foldseek search results from {search_tsv}...")
    
    # Read search results
    search_df = pd.read_csv(search_tsv, sep='\t', 
                           names=['query', 'target', 'fident', 'evalue', 'bits'])
    
    print(f"Found {len(search_df)} search results")
    print(f"Sample results:")
    print(search_df.head())
    
    # Create mapping from query protein to matched target
    query_to_target = dict(zip(search_df['query'], search_df['target']))
    
    # Use ALL representatives from the reference database
    all_representatives = sorted(all_representatives)
    virus_names = sorted(virus_proteins.keys())
    
    print(f"\nBuilding matrix for {len(virus_names)} viruses x {len(all_representatives)} representatives")
    
    # Create matrix
    matrix_data = []
    
    for virus_name in virus_names:
        row = {'virus_id': virus_name}
        
        # Initialize all representatives to 0
        for rep in all_representatives:
            row[rep] = 0
        
        # Get proteins for this virus
        proteins = virus_proteins[virus_name]
        matched_reps = set()
        matched_count = 0
        
        # Check each protein
        for protein_id in proteins:
            # Check if protein has a match in search results
            if protein_id in query_to_target:
                target_id = query_to_target[protein_id]
                
                # Look up representative for this target
                if target_id in id_to_rep_mapping:
                    rep = id_to_rep_mapping[target_id]
                    matched_reps.add(rep)
                    row[rep] = 1
                    matched_count += 1
        
        print(f"  {virus_name}: {matched_count}/{len(proteins)} proteins matched, {len(matched_reps)} unique representatives")
        matrix_data.append(row)
    
    # Create DataFrame
    df = pd.DataFrame(matrix_data)
    
    # Reorder columns: virus_id first, then all representatives
    cols = ['virus_id'] + all_representatives
    df = df[cols]
    
    return df

def main(input_viruses, gut_virome_reference, search_results, output_dir):
    # File paths

    fasta_file = Path(input_viruses)
    csv_file = Path(gut_virome_reference)
    search_results = Path(search_results)
    output_f_name=Path(input_viruses).stem.strip('.fasta') + '.parquet'
    output_file = Path(output_dir).joinpath(output_f_name)
    print(output_file)
    
    print("=" * 80)
    print("PRESENCE-ABSENCE MATRIX GENERATION")
    print("=" * 80)
    
    # Step 1: Parse FASTA to get virus-protein mapping
    print("\n[Step 1] Parsing FASTA file...")
    virus_proteins = parse_fasta_virus_proteins(fasta_file)
    
    print(f"\nFound {len(virus_proteins)} viruses:")
    for virus_name, proteins in sorted(virus_proteins.items()):
        print(f"  - {virus_name}: {len(proteins)} proteins")
    
    total_proteins = sum(len(p) for p in virus_proteins.values())
    print(f"\nTotal proteins: {total_proteins}")
    
    # Step 2: Load reference mapping
    print(f"\n[Step 2] Loading reference database mapping...")
    id_to_rep, all_reps = load_representative_mapping(csv_file)
    
    # Step 3: Process search results
    print(f"\n[Step 3] Processing search results...")
    matrix_df = process_search_results(search_results, virus_proteins, id_to_rep, all_reps)
    
    # Step 4: Save output
    print(f"\n[Step 4] Saving output...")
    print(f"Matrix shape: {matrix_df.shape}")
    print(f"Output file: {output_file}")
    
    matrix_df.to_parquet(output_file, index=False)
    
    print("\n" + "=" * 80)
    print("SUMMARY")
    print("=" * 80)
    print(f"Viruses: {len(virus_proteins)}")
    print(f"Representatives: {len(all_reps)}")
    print(f"Matrix shape: {matrix_df.shape}")
    print(f"Output saved to: {output_file}")
    
    # Show sample of matrix
    print("\nSample of presence-absence matrix:")
    print(matrix_df.iloc[:, :10])
    
    # Statistics
    print("\nMatrix statistics:")
    for idx, row in matrix_df.iterrows():
        virus = row['virus_id']
        presence = (row.iloc[1:] == 1).sum()
        print(f"  {virus}: {presence} representatives present")
    
    print("\n✓ Done!")

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--input_viruses', help='path to input viruses fasta file')
    parser.add_argument('--gut_virome_reference', help='author provided reference of your gut virome' )
    parser.add_argument('--search_results', help='foldseek search results tsv')
    parser.add_argument('--output_dir', help='path to output file')

    args = parser.parse_args()

    main(args.input_viruses, args.gut_virome_reference, args.search_results, args.output_dir)
