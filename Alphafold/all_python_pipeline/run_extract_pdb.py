#!/usr/bin/env python3
import argparse
import shutil
from pathlib import Path

def main():
    parser = argparse.ArgumentParser(
        description="Extract all PDB files from source directories to a target directory"
    )
    parser.add_argument(
        "--source-dirs", nargs="+", required=True,
        help="List of source directories to search for PDB files"
    )
    parser.add_argument(
        "--target-dir", type=str, required=True,
        help="Directory to copy found PDB files into"
    )
    args = parser.parse_args()

    target_dir = Path(args.target_dir)
    target_dir.mkdir(parents=True, exist_ok=True)

    for src_dir in args.source_dirs:
        src_path = Path(src_dir)
        print(f"Searching in {src_path} for '*.pdb' files")
        for pdb_file in src_path.rglob("*.pdb"):
            print(f"Copying {pdb_file} to {target_dir}")
            shutil.copy2(pdb_file, target_dir)

    print("Extraction complete: all PDB files copied.")

if __name__ == "__main__":
    main()

#
#python run_extract_pdb.py \
#  --source-dirs /home2/chl4034/myresult_short \
#  --target-dir /home2/chl4034/pdb_files_short_0310
# This script is used to extract PDB files from specified source directories and copy them to a target directory.