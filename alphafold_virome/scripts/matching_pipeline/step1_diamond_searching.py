#!/usr/bin/env python3
"""This script automates DIAMOND download, database creation, and single-threaded BLASTP search."""
import os
import sys
import argparse
import urllib.request
import tarfile
import subprocess


def run_command(cmd: list, cwd: str = None):
    print(f"> {' '.join(cmd)}")
    result = subprocess.run(
        cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True
    )
    if result.returncode != 0:
        print(f"ERROR ({result.returncode}):\n{result.stdout}", file=sys.stderr)
        sys.exit(result.returncode)
    print(result.stdout)


def step1_diamond_searching(
    ref_fasta: str, query_fasta: str, virus_id: str, output: str
):

    # 1. Locate the DIAMOND executable
    diamond = "/workspace/executables/diamond"
    output_dir = "/workspace/pipeline_products"
    # mkdir if f'{output_dir}/step1_diamond_outputs' not exist
    os.makedirs(output_dir, exist_ok=True)
    diamond_outputs = f"{output_dir}/step1_diamond_outputs"
    os.makedirs(diamond_outputs, exist_ok=True)

    if not os.path.isfile(diamond):
        print(f"Cannot find diamond executable at {diamond}", file=sys.stderr)
        sys.exit(1)

    # 2. Create DIAMOND database from the reference FASTA
    db_path = f"{diamond_outputs}/reference.dmnd"
    run_command([diamond, "makedb", "--in", ref_fasta, "-d", db_path])

    # 3. Run BLASTP search (single-threaded)
    out_path = f"{output}/matches_{virus_id}.tsv"
    cmd = [
        diamond,
        "blastp",
        "--db",
        db_path,
        "--query",
        query_fasta,
        "--max-hsps",
        "1",
        "--max-target-seqs",
        "1",
        "--block-size",
        "10",
        "--very-sensitive",
        "-t",
        diamond_outputs,
        "-o",
        out_path,
    ]
    run_command(cmd)

    print(f"Done! Results in {out_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Simple DIAMOND download → makedb → blastp (single‑threaded)"
    )
    parser.add_argument(
        "-r",
        "--ref_fasta",
        required=True,
        help="Reference FASTA (e.g. ref_database.fasta)",
    )
    parser.add_argument(
        "-q",
        "--query_fasta",
        required=True,
        help="Query FASTA (e.g. selected_proteins.faa)",
    )
    parser.add_argument(
        "--virus_id", default="new_virus_001", help="ID assigned to the new virus"
    )
    parser.add_argument(
        "--output",
        default="m/workspace/pipeline_products/step1_diamond_outputs",
        help="blastp output file",
    )
    args = parser.parse_args()
    step1_diamond_searching(
        args.ref_fasta, args.query_fasta, args.virus_id, args.output
    )
