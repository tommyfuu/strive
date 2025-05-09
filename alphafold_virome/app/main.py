"""Read in configuration and run sections of the pipeline"""

import argparse
from api import parse_config, setup
from alphafold_virome.scripts.training_pipeline import process_fasta

dispatch = {"process_fasta": process_fasta, "setup": setup}

actions = dispatch.keys()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Kick off pipeline run")
    parser.add_argument("--config_path", help="Path to the pipeline configuration file")
    args = parser.parse_args()
    config = parse_config(config_path=args.config_path)
    action = config["action"]
    assert action in actions
    dispatch[action](**config["action_args"])
