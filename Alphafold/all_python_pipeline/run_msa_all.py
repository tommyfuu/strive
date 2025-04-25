#!/usr/bin/env python3
import argparse
import subprocess
import tarfile
import os
from pathlib import Path

def extract_if_tar(src: Path, dest: Path) -> Path:
    """
    Extract src if it's a .tar archive into dest (once); return dest.
    If src is a directory, return src directly.
    """
    if src.suffix == '.tar':
        if not dest.exists() or not any(dest.iterdir()):
            print(f"Extracting {src} to {dest}")
            dest.mkdir(parents=True, exist_ok=True)
            with tarfile.open(src, 'r:*') as tf:
                tf.extractall(path=str(dest))
        else:
            print(f"Cache/DB already extracted at {dest}, skipping.")
        return dest
    return src

def find_actual_db_dir(base_dir: Path) -> Path:
    """
    If base_dir contains exactly one subdirectory, return it; otherwise return base_dir.
    """
    subdirs = [p for p in base_dir.iterdir() if p.is_dir()]
    if len(subdirs) == 1:
        return subdirs[0]
    return base_dir

def main():
    parser = argparse.ArgumentParser(
        description="Run MSA via ColabFold in-place with automatic cache/db handling"
    )
    parser.add_argument(
        "input",
        help="Path to a FASTA file or directory containing FASTA files"
    )
    parser.add_argument(
        "output_base",
        help="Directory in which to store MSA result subdirectories"
    )
    parser.add_argument(
        "--install-dir", "-d", default=None,
        help="Directory to extract cache/db into; default = current directory"
    )
    parser.add_argument(
        "--threads", "-t", type=int, default=88,
        help="Number of threads for colabfold_search (default: 88)"
    )
    parser.add_argument(
        "--image", "-s", dest="singularity_image",
        default="/programs/colabfold-1.5.5/colabfold.sif",
        help="Path to the ColabFold Singularity image"
    )
    parser.add_argument(
        "--mmseqs", "-m", default="/usr/local/envs/colabfold/bin/mmseqs",
        help="Path to the mmseqs binary"
    )
    args = parser.parse_args()

    cwd = Path.cwd()
    base_dir = Path(args.install_dir) if args.install_dir else cwd

    # Paths to shared tar archives
    cache_tar = Path('/home2/shared/alphafold/colabfold_cache.tar')
    db_tar    = Path('/home2/shared/alphafold/colabfolddb.tar')

    # Extract or use existing cache/db directories
    raw_cache_dir = extract_if_tar(cache_tar, base_dir / 'colabfold_cache')
    raw_db_dir    = extract_if_tar(db_tar,    base_dir / 'colabfolddb')

    # Detect nested folder
    cache_dir = find_actual_db_dir(raw_cache_dir)
    db_dir    = find_actual_db_dir(raw_db_dir)

    print(f"Using cache dir: {cache_dir}")
    print(f"Using db dir:    {db_dir}")

    # Input and output setup
    input_path  = Path(args.input)
    output_base = Path(args.output_base)
    output_base.mkdir(parents=True, exist_ok=True)

    # Handle input mount logic
    if input_path.is_file():
        # Single FASTA: use absolute path directly in container
        fastas = [input_path]
        use_input_mount = False
    else:
        # Directory: mount the folder
        fastas = sorted(input_path.glob("*.fasta"))
        input_mount = input_path.resolve()
        use_input_mount = True

    total = len(fastas)
    for idx, fasta in enumerate(fastas, start=1):
        basename = fasta.stem
        print(f"[{idx}/{total}] Processing {basename}")

        # Create output subdirectory for this FASTA
        out_dir_host = output_base / basename
        out_dir_host.mkdir(parents=True, exist_ok=True)

        # Build singularity command
        cmd = ['singularity', 'exec', '--nv']
        # Mount cache and db
        cmd += [f'--bind={cache_dir.resolve()}:/cache:ro', f'--bind={db_dir.resolve()}:/db:ro']
        # Mount input if directory
        if use_input_mount:
            cmd.append(f'--bind={input_mount}:/input:ro')
        # Mount output base
        cmd.append(f'--bind={output_base.resolve()}:/output')
        cmd += ['--pwd', '/' if not use_input_mount else '/input', args.singularity_image]
        # Core command
        cmd += ['colabfold_search', '--threads', str(args.threads), '--db-load-mode', '0', '--mmseqs', args.mmseqs]
        # Input and output arguments
        if use_input_mount:
            cmd += [fasta.name, '/db', f'/output/{basename}']
        else:
            # Single file: use full path
            cmd += [str(fasta.resolve()), '/db', f'/output/{basename}']

        # Run and log
        log_file = cwd / f'log_{basename}.log'
        with open(log_file, 'w') as lf:
            subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, check=True)

        print(f"--> Done: results saved to {out_dir_host}\n")

    print("All MSA jobs completed.")

if __name__ == '__main__':
    main()

# for single file of fasta
#1st argument is the fasta file
#2nd argument is the output directory
#3rd argument is the install directory
#python run_msa_all.py \
#  /home2/chl4034/test_training_pipeline/processed_first100.fasta \
#  /home2/chl4034/test_training_pipeline/msa_result \
#  --install-dir /home2/chl4034/test_training_pipeline

# for directory of fasta
#python run_msa_all.py \
#  /home2/chl4034/test_training_pipeline \
#  /home2/chl4034/test_training_pipeline/msa_result \
#  --install-dir /home2/chl4034/test_training_pipeline
