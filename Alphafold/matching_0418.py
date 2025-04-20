import os
import glob
import shutil

def parse_fasta(filename):
    """
    Parse the FASTA file, returning a list of (matched_name, sequence) tuples.
    matched_name = first token of the header (after '>').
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

# --- Configuration ---
fasta_dir        = "/home2/chl4034/remained_1005"
pdb_base_dir     = "/home2/chl4034/pdb_files_last1005_0327"
incomplete_base  = "/home2/chl4034/pdb_files_last1005_0327_incomplete"
min_length       = 100
# ----------------------

# Ensure the top‐level incomplete directory exists
os.makedirs(incomplete_base, exist_ok=True)

# Process each batch FASTA (including names like batch_1_truncated.fasta)
for fasta_path in glob.glob(os.path.join(fasta_dir, "batch_*.fasta")):
    batch_name = os.path.basename(fasta_path)           # e.g. "batch_1_truncated.fasta"
    name_noext = batch_name[:-len(".fasta")]            # strip ".fasta"
    parts      = name_noext.split("_")                  # ["batch","1","truncated"]
    batch_num  = parts[1]                               # "1"

    # Build index → matched_name for sequences >= min_length
    mapping = {
        idx: name
        for idx, (name, seq) in enumerate(parse_fasta(fasta_path))
        if len(seq) >= min_length
    }

    # Prepare the PDB directories
    pdb_dir              = os.path.join(pdb_base_dir, f"batch_{batch_num}")
    incomplete_batch_dir = os.path.join(incomplete_base, f"batch_{batch_num}")
    os.makedirs(incomplete_batch_dir, exist_ok=True)

    # Iterate over all .pdb files in this batch folder
    for pdb_path in glob.glob(os.path.join(pdb_dir, "*.pdb")):
        pdb_file = os.path.basename(pdb_path)
        # Try to extract the leading index (before the first underscore)
        parts = pdb_file.split("_", 1)
        try:
            orig_idx = int(parts[0])
        except ValueError:
            # skip files that don't start with an integer
            continue

        if orig_idx in mapping:
            # rename to {matched_name}.pdb
            new_name = f"{mapping[orig_idx]}.pdb"
            os.rename(pdb_path, os.path.join(pdb_dir, new_name))
            print(f"Renamed {pdb_file} → {new_name}")
        else:
            # move only the filtered‑out files (length < 100) to incomplete directory
            shutil.move(pdb_path, os.path.join(incomplete_batch_dir, pdb_file))
            print(f"Moved filtered‑out {pdb_file} → incomplete/batch_{batch_num}/")
