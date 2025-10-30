#!/usr/bin/env python3
"""create_viral_profile.py

Script to replicate the R create_viral_profile.R functionality using pandas.
"""

import argparse
import pandas as pd
import numpy as np
import os

import logging
logger = logging.getLogger(__name__)



def get_representative_mapping(combined_data_path):
    """Load and create mapping from query_id to representative."""
    if not os.path.exists(combined_data_path):
        raise FileNotFoundError(f"Combined data file not found: {combined_data_path}")

    # mapping_df = pd.read_csv(combined_data_path, index_col=0, dtype=dtype_spec)
    mapping_df = pd.read_csv(combined_data_path, usecols=["query_id", "representative"])
    return dict(zip(mapping_df["query_id"], mapping_df["representative"]))


# def step2_create_viral_profile(matches, presence_absence, virus_id, combined):
def step2_create_viral_profile(matches, pam, virus_id, combined):
    # check if /workspace/pipeline_products/step2_viral_profile exists, if not create it
    os.makedirs("./pipeline_products/step2_viral_profile", exist_ok=True)

    logger.info(
        # f"Arguments parsed: matches={matches}, presence_absence={presence_absence}, "
        f"Arguments parsed: matches={matches},  "
        f"virus_id={virus_id}, combined={combined}"
    )

    # Load representative mapping
    try:
        rep_mapping = get_representative_mapping(combined)
        logger.info(f"Loaded representative mapping from {combined}")
    except Exception as e:
        logger.warning(f"Warning: Could not load representative mapping: {e}")
        rep_mapping = {}

    if matches:
        logger.info(f"Reading matches file from: {matches}")
        sep = "," if matches.lower().endswith(".csv") else "\t"
        # attempt to read with header; fall back to headerless DIAMOND TSV if needed
        try:
            df = pd.read_csv(matches, sep=sep)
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
            df = pd.read_csv(matches, sep=sep, header=None, names=cols)

        # recalculate mismatch to ensure consistency
        df["mismatch"] = df["length"] - (
            df["length"] * df["pident"] / 100
        ).round().astype(int)

        # Map sseqid to representative using the mapping from combined_data_updated.csv
        df["representative"] = df["sseqid"].map(rep_mapping)
        # If no mapping found for some sseqids, use sseqid as representative
        df["representative"] = df["representative"].fillna(df["sseqid"])
        logger.info("Applied representative mapping from combined_data_updated.csv")
    # else:
    #     df = load_demo_data()
    #     logger.info(f"Using demo matches data: DataFrame shape {df.shape}")

    df_sorted = df.sort_values(["pident", "bitscore"], ascending=[False, False])
    best = df_sorted.drop_duplicates(subset=["qseqid"], keep="first").reset_index(
        drop=True
    )
    logger.info(f"Selected best hits DataFrame: shape {best.shape}")

    all_representatives = list(set(best["representative"].tolist()))

    # # Load presence/absence matrix
    # pam = pd.read_parquet(presence_absence)

    all_pam_cols = pam.columns.tolist()
    row = [0] * len(all_pam_cols)
    for i, protein_feature in enumerate(all_pam_cols):
        if protein_feature in all_representatives:
            row[i] = 1
    row = [virus_id] + row
    profile_df = pd.DataFrame([row], columns=["virus_id"] + all_pam_cols)

    logger.info(
        f"Final aligned profile: shape {profile_df.shape} with {profile_df.shape[0]} best matched existing viruses and their representatives"
    )

    ## save to parquet
    profile_df.to_parquet(f"virus_id_{virus_id}.parquet", index=False)
    logger.info(f"New profile written to virus_id_{virus_id}.parquet")
    return profile_df


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Generate new viral presence/absence profile."
    )
    # parser.add_argument(
    #     "--matches", help="Path to matches CSV/TSV file with required columns"
    # )
    parser.add_argument(
        "--matches", help="Path to the folder containing matches CSV/TSV file with required columns"
    )
    parser.add_argument(
        "--presence_absence",
        required=True,
        help="Existing presence_absence_matrix_new.csv",
    )
    # parser.add_argument(
    #     "--virus_id", default="new_virus_001", help="ID assigned to the new virus"
    # )
    parser.add_argument(
        "--combined",
        required=True,
        help="Path to combined_data_updated.csv containing representative mappings",
    )
    args = parser.parse_args()
    pam = pd.read_parquet(args.presence_absence)
    # read in all the matches files from the matches folder and run step2_create_viral_profile for each
    output_profiles = []
    for matches_file in os.listdir(args.matches):
        current_virus_id = matches_file.split("matches_")[1].split(".tsv")[0]
        included_matches = os.path.join(args.matches, matches_file)
        current_profile = step2_create_viral_profile(
            # args.matches, args.presence_absence, args.virus_id, args.combined
            included_matches, pam, current_virus_id, args.combined
        )
        output_profiles.append(current_profile)

    # concatenate all the output parquet files into a single parquet file
    combined_profiles = pd.concat(output_profiles, ignore_index=True)
    combined_profiles.to_parquet(
        "combined_viral_profiles.parquet",
        index=False,
    )
    # parquet_files = [
    #     f
    #     for f in os.listdir("./pipeline_products/step2_viral_profile")
    #     if f.startswith("virus_id_") and f.endswith(".parquet")
    # ]
    # combined_profiles = pd.concat(
    #     [
    #         pd.read_parquet(
    #             os.path.join("./pipeline_products/step2_viral_profile", f)
    #         )
    #         for f in parquet_files
    #     ],
    #     ignore_index=True,
    # )
    # combined_profiles.to_parquet(
    #     "./pipeline_products/step2_viral_profile/combined_viral_profiles.parquet",
    #     index=False,
    # )