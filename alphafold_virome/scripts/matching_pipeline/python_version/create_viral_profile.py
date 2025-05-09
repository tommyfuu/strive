#!/usr/bin/env python3
"""create_viral_profile.py

Script to replicate the R create_viral_profile.R functionality using pandas.
"""

import argparse
import pandas as pd
import numpy as np
import os


def load_demo_data():
    # Create pseudo_matches dataset from R script demonstration
    data = {
        "qseqid": ["new_prot1"] * 3 + ["new_prot2"] * 3 + ["new_prot3"] * 3,
        "sseqid": [
            "MGV-GENOME-0329325_33",
            "MGV-GENOME-0332866_17",
            "MGV-GENOME-0328101_32",
            "MGV-GENOME-4428942_17",
            "MGV-GENOME-0363650_33",
            "MGV-GENOME-0276673_39",
            "MGV-GENOME-4429729_32",
            "MGV-GENOME-0326504_14",
            "MGV-GENOME-0331094_20",
        ],
        "representative": ["MGV-GENOME-0209656_32"] * 9,
        "pident": [98.5, 75.2, 82.3, 90.1, 90.1, 88.7, 60.4, 60.4, 99.9],
        "length": [210, 210, 210, 150, 150, 150, 320, 320, 320],
    }
    df = pd.DataFrame(data)
    df["mismatch"] = df["length"] - (df["length"] * df["pident"] / 100).round().astype(
        int
    )
    df["gapopen"] = np.random.choice([0, 1, 2], size=len(df))
    df["qstart"] = 1
    df["qend"] = [210] * 3 + [150] * 3 + [320] * 3
    df["sstart"] = 1
    df["send"] = [210] * 3 + [150] * 3 + [320] * 3
    df["evalue"] = [1e-50, 1e-10, 1e-20, 1e-5, 1e-6, 1e-4, 1e-2, 1e-3, 1e-100]
    df["bitscore"] = [500, 200, 300, 250, 260, 240, 100, 110, 600]
    return df


def get_representative_mapping(combined_data_path):
    """Load and create mapping from query_id to representative."""
    if not os.path.exists(combined_data_path):
        raise FileNotFoundError(f"Combined data file not found: {combined_data_path}")

    mapping_df = pd.read_csv(combined_data_path, index_col=0)
    return dict(zip(mapping_df["query_id"], mapping_df["representative"]))


def main():
    parser = argparse.ArgumentParser(
        description="Generate new viral presence/absence profile."
    )
    parser.add_argument(
        "--matches", help="Path to matches CSV/TSV file with required columns"
    )
    parser.add_argument(
        "--presence_absence",
        required=True,
        help="Existing presence_absence_matrix_new.csv",
    )
    parser.add_argument(
        "--output", default="new_profile.csv", help="Output file path for new profile"
    )
    parser.add_argument(
        "--virus_id", default="new_virus_001", help="ID assigned to the new virus"
    )
    parser.add_argument(
        "--combined",
        required=True,
        help="Path to combined_data_updated.csv containing representative mappings",
    )
    args = parser.parse_args()

    print(
        f"Arguments parsed: matches={args.matches}, presence_absence={args.presence_absence}, "
        f"virus_id={args.virus_id}, output={args.output}, combined={args.combined}"
    )

    # Load representative mapping
    try:
        rep_mapping = get_representative_mapping(args.combined)
        print(f"Loaded representative mapping from {args.combined}")
    except Exception as e:
        print(f"Warning: Could not load representative mapping: {e}")
        rep_mapping = {}

    if args.matches:
        print(f"Reading matches file from: {args.matches}")
        sep = "," if args.matches.lower().endswith(".csv") else "\t"
        # attempt to read with header; fall back to headerless DIAMOND TSV if needed
        try:
            df = pd.read_csv(args.matches, sep=sep)
            if "pident" not in df.columns or "bitscore" not in df.columns:
                raise ValueError("Missing expected columns")
        except Exception:
            cols = [
                "qseqid",
                "sseqid",
                "pident",
                "length",
                "mismatch",
                "gapopen",
                "qstart",
                "qend",
                "sstart",
                "send",
                "evalue",
                "bitscore",
            ]
            df = pd.read_csv(args.matches, sep=sep, header=None, names=cols)

        # recalculate mismatch to ensure consistency
        df["mismatch"] = df["length"] - (
            df["length"] * df["pident"] / 100
        ).round().astype(int)

        # Map sseqid to representative using the mapping from combined_data_updated.csv
        df["representative"] = df["sseqid"].map(rep_mapping)
        # If no mapping found for some sseqids, use sseqid as representative
        df["representative"] = df["representative"].fillna(df["sseqid"])
        print("Applied representative mapping from combined_data_updated.csv")
    else:
        df = load_demo_data()
        print(
            f"Using demo matches data: DataFrame shape {df.shape}, columns {df.columns.tolist()}"
        )

    df_sorted = df.sort_values(["pident", "bitscore"], ascending=[False, False])
    best = df_sorted.drop_duplicates(subset=["qseqid"], keep="first").reset_index(
        drop=True
    )
    print(
        f"Selected best hits DataFrame: shape {best.shape}, sample:\n{best.head().to_string(index=False)}"
    )

    pam = pd.read_csv(args.presence_absence, index_col=0)
    print(
        f"Loaded presence_absence matrix: shape {pam.shape}, columns {list(pam.columns)}"
    )

    reps = best[["representative"]].drop_duplicates().copy()
    reps["presence"] = 1
    profile = (
        reps.pivot(columns="representative", values="presence").fillna(0).astype(int)
    )
    print(
        f"Pivoted profile DataFrame: shape {profile.shape}, columns {list(profile.columns)}"
    )
    profile.insert(0, "virus_id", args.virus_id)

    all_cols = pam.columns.tolist()
    for col in all_cols:
        if col not in profile.columns:
            profile[col] = 0
    profile = profile[all_cols]
    print(
        f"Final aligned profile: shape {profile.shape}, columns {list(profile.columns)}"
    )

    profile.to_csv(args.output, index=False)
    print(f"New profile written to {args.output}")


if __name__ == "__main__":
    main()


# how to run the script
# python3 Matching_pipeline/create_viral_profile_old.py \
#  --presence_absence /athena/linglab/scratch/chl4034/Matching_pipeline/presence_absence_matrix_new.csv \
#  --matches /athena/linglab/scratch/chl4034/Matching_pipeline/diamond_project/matches.tsv \
#  --combined /athena/linglab/scratch/chl4034/Matching_pipeline/combined_data_updated.csv \
#  --matches /athena/linglab/scratch/chl4034/Matching_pipeline/diamond_project/matches.tsv \
#  --virus_id new_virus_001 \
#  --output new_profile.csv
