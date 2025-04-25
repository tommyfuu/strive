#!/usr/bin/env python3
import os
import glob
import shutil
import argparse

def parse_fasta(filename):
    """
    Parse a FASTA file, returning a list of (sequence_name, sequence) tuples.
    sequence_name is taken as the first token of the header (after '>').
    """
    sequences = []
    with open(filename, "r") as f:
        seq_name = None
        seq_lines = []
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                # save the previous record
                if seq_name is not None:
                    sequences.append((seq_name, "".join(seq_lines)))
                header = line[1:].strip()
                seq_name = header.split()[0]
                seq_lines = []
            else:
                seq_lines.append(line)
        # save the last record
        if seq_name is not None:
            sequences.append((seq_name, "".join(seq_lines)))
    return sequences

def main(fasta_dir, pdb_base_dir, incomplete_base, min_length):
    # Ensure the top-level incomplete directory exists
    os.makedirs(incomplete_base, exist_ok=True)

    # Process each batch FASTA file (batch_*.fasta)
    for fasta_path in glob.glob(os.path.join(fasta_dir, "batch_*.fasta")):
        batch_filename = os.path.basename(fasta_path)            # e.g. "batch_1_truncated.fasta"
        name_no_ext    = batch_filename[:-len(".fasta")]
        parts          = name_no_ext.split("_")
        batch_num      = parts[1]                                # e.g. "1"

        # Build a mapping from original index → sequence name for sequences >= min_length
        mapping = {
            idx: name
            for idx, (name, seq) in enumerate(parse_fasta(fasta_path))
            if len(seq) >= min_length
        }

        # Prepare PDB directories for this batch
        pdb_dir              = os.path.join(pdb_base_dir, f"batch_{batch_num}")
        incomplete_batch_dir = os.path.join(incomplete_base, f"batch_{batch_num}")
        os.makedirs(incomplete_batch_dir, exist_ok=True)

        # Iterate over all .pdb files in this batch folder
        for pdb_path in glob.glob(os.path.join(pdb_dir, "*.pdb")):
            pdb_file = os.path.basename(pdb_path)
            parts = pdb_file.split("_", 1)
            try:
                orig_idx = int(parts[0])
            except ValueError:
                # skip files that don't start with an integer
                continue

            if orig_idx in mapping:
                # rename to {sequence_name}.pdb
                new_name = f"{mapping[orig_idx]}.pdb"
                os.rename(pdb_path, os.path.join(pdb_dir, new_name))
                print(f"Renamed {pdb_file} → {new_name}")
            else:
                # move filtered-out files (seq length < min_length) to incomplete directory
                shutil.move(pdb_path, os.path.join(incomplete_batch_dir, pdb_file))
                print(f"Moved filtered-out {pdb_file} → {incomplete_batch_dir}/")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Filter and rename PDB files based on FASTA sequence length; "
                    "move any below threshold to an 'incomplete' directory."
    )
    parser.add_argument(
        "--fasta-dir", "-f", required=True,
        help="Directory containing batch_*.fasta files"
    )
    parser.add_argument(
        "--pdb-base-dir", "-p", required=True,
        help="Base directory containing PDB subfolders (e.g., batch_1, batch_2, ...)"
    )
    parser.add_argument(
        "--incomplete-dir", "-i", required=True,
        help="Output base directory for PDB files that did not meet the length threshold"
    )
    parser.add_argument(
        "--min-length", "-m", type=int, default=100,
        help="Minimum sequence length to keep (default: 100)"
    )

    args = parser.parse_args()
    main(
        fasta_dir=args.fasta_dir,
        pdb_base_dir=args.pdb_base_dir,
        incomplete_base=args.incomplete_dir,
        min_length=args.min_length
    )

#python filter_and_rename_pdb.py \
#  --fasta-dir   /home2/chl4034/remained_1005 \
#  --pdb-base-dir /home2/chl4034/pdb_files_last1005_0327 \
#  --incomplete-dir /home2/chl4034/pdb_files_last1005_0327_incomplete \
#  --min-length 100
