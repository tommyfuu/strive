import pyarrow.parquet as pq
import os 
import argparse
import logging
logger = logging.getLogger(__name__)

def step2b_merge_viral_profiles(step_2_output_folder:str):
    parquet_files = [x for x in os.listdir(step_2_output_folder) if x.startswith('virus_id')]
    output_path_map = lambda x: f"{step_2_output_folder}/{x}"
    schema = pq.ParquetFile(output_path_map(parquet_files[0])).schema_arrow
    with pq.ParquetWriter(output_path_map("combined_viral_profiles.parquet"), schema=schema) as writer:
        for file in parquet_files:
            writer.write_table(pq.read_table(output_path_map(file), schema=schema))
if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Combine multiple viral profiles from step 2."
    )
    parser.add_argument(
        "--step_2_output_folder", help="Path to folder with output from step 2"
    )
    args = parser.parse_args()
    step2b_merge_viral_profiles(step_2_output_folder=args.step_2_output_folder)
    logging.info("Viral profiles merged merged")