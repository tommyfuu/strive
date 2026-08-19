#!/usr/bin/env python3
"""This script automates DIAMOND download, database creation, and single-threaded BLASTP search."""
import os
import sys
import argparse
import urllib.request
import tarfile
import subprocess

def download_and_extract(url: str, dest_dir: str):
    os.makedirs(dest_dir, exist_ok=True)
    archive = os.path.join(dest_dir, os.path.basename(url))
    print(f"Downloading {url} → {archive} …")
    urllib.request.urlretrieve(url, archive)
    print("Download complete.")
    print(f"Extracting {archive} …")
    with tarfile.open(archive, "r:gz") as tar:
        tar.extractall(path=dest_dir)
    print("Extraction complete.")

def run_command(cmd: list, cwd: str = None):
    print(f"> {' '.join(cmd)}")
    result = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True)
    if result.returncode != 0:
        print(f"ERROR ({result.returncode}):\n{result.stdout}", file=sys.stderr)
        sys.exit(result.returncode)
    print(result.stdout)

def main():
    parser = argparse.ArgumentParser(
        description="Simple DIAMOND download → makedb → blastp (single‑threaded)")
    parser.add_argument(
        "--url",
        default="http://github.com/bbuchfink/diamond/releases/download/v2.1.11/diamond-linux64.tar.gz",
        help="DIAMOND tar.gz URL")
    parser.add_argument(
        "--workdir",
        default="diamond_workdir",
        help="Working directory")
    parser.add_argument(
        "--fasta",
        required=True,
        help="Reference FASTA (e.g. ref_database.fasta)")
    parser.add_argument(
        "--query",
        required=True,
        help="Query FASTA (e.g. selected_proteins.faa)")
    parser.add_argument(
        "--db-name",
        default="reference",
        help="DIAMOND DB prefix")
    parser.add_argument(
        "--output",
        default="matches.tsv",
        help="blastp output file")
    args = parser.parse_args()

    # 1. Download and extract the DIAMOND binary
    download_and_extract(args.url, args.workdir)

    # 2. Locate the DIAMOND executable
    bin_dir = os.path.join(args.workdir, "diamond-linux64")
    if not os.path.isdir(bin_dir):
        bin_dir = args.workdir
    diamond = os.path.join(bin_dir, "diamond")
    if not os.path.isfile(diamond):
        print(f"Cannot find {diamond}", file=sys.stderr)
        sys.exit(1)

    # 3. Create DIAMOND database from the reference FASTA
    db_path = os.path.join(args.workdir, args.db_name)
    run_command([diamond, "makedb", "--in", args.fasta, "-d", db_path])

    # 4. Run BLASTP search (single-threaded)
    out_path = os.path.join(args.workdir, args.output)
    cmd = [
        diamond, "blastp",
        "--db", db_path,
        "--query", args.query,
        "--max-hsps", "1",
        "--max-target-seqs", "1",
        "--block-size", "10",
        "--very-sensitive",
        "-t", args.workdir,
        "-o", out_path
    ]
    run_command(cmd)

    print(f"Done! Results in {out_path}")

if __name__ == "__main__":
    main()

# Example usage:
# python3 diamond_searching.py \
#   --fasta /home2/cf497/source_data/ref_database.fasta \
#   --query /home2/cf497/Alphafold_virome/example/remained_proteins_1005.fasta \
#   --workdir ./diamond_project
