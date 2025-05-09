#!/usr/bin/env python3
import argparse
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord


def split_sequence(record, chunk_size=2000):
    """Split a SeqRecord into chunks of specified length."""
    seq = record.seq
    chunks = []
    # Iterate over the sequence in steps of chunk_size
    for i in range(0, len(seq), chunk_size):
        chunk_seq = seq[i : i + chunk_size]
        # Create a new record for this chunk with modified ID and description
        chunk_id = f"{record.id}_chunk{i//chunk_size + 1}"
        chunk_description = f"Chunk {i//chunk_size + 1} of {record.id}"
        chunk_record = SeqRecord(chunk_seq, id=chunk_id, description=chunk_description)
        chunks.append(chunk_record)
    return chunks


def process_fasta(input_fasta, output_fasta, chunk_size=2000):
    chunked_records = []
    # Read each record from the input FASTA file
    for record in SeqIO.parse(input_fasta, "fasta"):
        # If the sequence is longer than chunk_size, split it
        if len(record.seq) > chunk_size:
            chunked_records.extend(split_sequence(record, chunk_size))
        else:
            chunked_records.append(record)
    # Write the processed records to the output FASTA file
    with open(output_fasta, "w") as out_handle:
        SeqIO.write(chunked_records, out_handle, "fasta")
    print(f"Processed sequences have been written to {output_fasta}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Split FASTA sequences into chunks of given size"
    )
    parser.add_argument("input_fasta", help="Path to the input FASTA file")
    parser.add_argument(
        "output_fasta", help="Path for the output FASTA file with chunked sequences"
    )
    parser.add_argument(
        "--chunk_size",
        type=int,
        default=2000,
        help="Chunk size (default: 2000 amino acids)",
    )
    args = parser.parse_args()
    process_fasta(args.input_fasta, args.output_fasta, args.chunk_size)

# python process_fasta.py /home2/chl4034/test_training_pipeline/first100.fasta /home2/chl4034/test_training_pipeline/processed_first100.fasta
