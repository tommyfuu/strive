import os
import glob
import csv

def parse_fasta(filename):
    """
    Parse the FASTA file and return a list of tuples (matched_name, sequence).
    For header lines, only the part before the first whitespace is kept as the matched_name.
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
                # If a sequence has already been read, save it
                if seq_name is not None:
                    sequences.append((seq_name, "".join(seq_lines)))
                # Remove '>' and extract the part before the first whitespace as matched_name
                header = line[1:].strip()
                seq_name = header.split()[0]
                seq_lines = []
            else:
                seq_lines.append(line)
        # Save the last sequence after finishing the loop
        if seq_name is not None:
            sequences.append((seq_name, "".join(seq_lines)))
    return sequences

# Define the input and output directories
batch_dir = "/home2/chl4034/long_split_batches"
output_dir = "/home2/chl4034/long_split_batches_index_0327"

# Create the output directory if it doesn't exist
os.makedirs(output_dir, exist_ok=True)

# Find all FASTA files matching the pattern batch_*.fasta
fasta_files = glob.glob(os.path.join(batch_dir, "batch_*.fasta"))

# Process each FASTA file
for fasta_file in fasta_files:
    sequences = parse_fasta(fasta_file)
    # Extract the batch number from the file name, e.g., "batch_1.fasta" -> "1"
    base_name = os.path.basename(fasta_file)
    batch_number = base_name.replace("batch_", "").replace(".fasta", "")
    # Create the output CSV file name in the output directory, e.g., "matched_sequence_1.csv"
    output_csv = os.path.join(output_dir, f"matched_sequence_{batch_number}.csv")
    
    with open(output_csv, "w", newline="") as csvfile:
        writer = csv.writer(csvfile)
        # Write header row
        writer.writerow(["matched_name", "index", "sequence"])
        # Write each sequence with index starting from 0
        for idx, (name, seq) in enumerate(sequences):
            writer.writerow([name, idx, seq])
    
    print(f"CSV file generated: {output_csv}")
