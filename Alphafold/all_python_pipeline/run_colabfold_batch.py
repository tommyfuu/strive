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
            print(f"{dest} already exists, skipping extraction")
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
        description="Run a single ColabFold batch prediction with proper cache/db mounts"
    )
    parser.add_argument("fasta",
        help="Path to the input FASTA file"
    )
    parser.add_argument("msa_dir",
        help="Directory containing MSA files"
    )
    parser.add_argument("pred_dir",
        help="Directory to write prediction outputs"
    )
    parser.add_argument("gpu_number", type=int,
        help="Total number of GPUs available (will use round-robin assignment)"
    )
    parser.add_argument("--cache-dir", default="/home2/shared/alphafold/colabfold_cache.tar",
        help="Path to ColabFold cache archive or directory"
    )
    parser.add_argument("--db-dir", default="/home2/shared/alphafold/colabfolddb.tar",
        help="Path to ColabFold database archive or directory"
    )
    parser.add_argument("--recycle", type=int, default=1,
        help="Number of recycle iterations (default: 1)"
    )
    parser.add_argument("--models", type=int, default=1,
        help="Number of models to run (default: 1)"
    )
    parser.add_argument("--image", "-s",
        default="/programs/colabfold-1.5.5/colabfold.sif",
        help="Path to the ColabFold Singularity image"
    )
    args = parser.parse_args()

    cwd = Path.cwd()
    # Extract cache and DB first time
    cache = extract_if_tar(Path(args.cache_dir), cwd / "colabfold_cache")
    db    = extract_if_tar(Path(args.db_dir),    cwd / "colabfolddb")

    # Drill into nested folder if needed
    cache_dir = find_actual_db_dir(cache)
    db_dir    = find_actual_db_dir(db)

    fasta = Path(args.fasta).resolve()
    msa_dir = Path(args.msa_dir).resolve()
    pred_dir = Path(args.pred_dir).resolve()
    pred_dir.mkdir(parents=True, exist_ok=True)

    # Determine GPU ID (always zero for single job, or round-robin if looped)
    os.environ["CUDA_VISIBLE_DEVICES"] = "0"

    # Build singularity command with writable cache mount
    cmd = [
        "singularity", "exec", "--nv", "--nvccli", "--contain",
        # Mount cache read-write so ColabFold can write params if needed
        f"--bind={cache_dir}:/cache",
        f"--bind={db_dir}:/db:ro",
        f"--bind={msa_dir}:/msa:ro",
        f"--bind={pred_dir}:/pred",
        "--pwd", "/msa",
        args.image,
        "colabfold_batch",
        "/msa", "/pred",
        "--num-recycle", str(args.recycle),
        "--num-models", str(args.models)
    ]

    log_file = cwd / f"log_{fasta.stem}.log"
    print(f"Running command: {' '.join(cmd)}")
    with open(log_file, "w") as lf:
        subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, check=True)

    print(f"Done. Predictions saved in {pred_dir}")

if __name__ == '__main__':
    main()

# input dircectory
# output directory
# number of GPUs
#python run_colabfold_batch.py \
#  first100.fasta \
#  msa_result/processed_first100 \
#  first100_predictions \
#  2

