"""Read in configuration and run sections of the pipeline"""

import argparse
from api import parse_config, setup
from alphafold_virome.scripts.training_pipeline import process_fasta
from alphafold_virome.scripts.matching_pipeline import (
    step1_diamond_searching,
    step2_create_viral_profile,
    step2b_merge_viral_profiles,
    step3_hdbscan_prediction,
)
import os
import logging
logger = logging.getLogger(__name__)

dispatch = {
    "process_fasta": process_fasta,
    "setup": setup,
    "matching_pipeline": {
        "step1_diamond_search": step1_diamond_searching,
        "step2_create_viral_profile": step2_create_viral_profile,
        "step2b_merge_viral_profiles": step2b_merge_viral_profiles,
        "step3_hdbscan_prediction": step3_hdbscan_prediction,
    },
    "diamond_search": step1_diamond_searching,
    "create_viral_profile": step2_create_viral_profile,
    "hdbscan_prediction": step3_hdbscan_prediction,
    "merge_viral_profiles" : step2b_merge_viral_profiles,
}


def dispatch_to_action(action: str):
    """Dispatch to the correct action based on the action name"""
    # check if dispatch[action] is a dict
    if isinstance(dispatch[action], dict):
        for step_name, step_func in dispatch[action].items():
            # check if step_name is in config
            if step_name not in config:
                logger.warning(f"Step {step_name} not found in config.")
                continue
            else:
                # check if all outputs exists for this step
                output_dict = config[step_name]["output_files"]
                all_outputs_exist = True
                for k, v in output_dict.items():
                    if not os.path.exists(v):
                        all_outputs_exist = False
                        break
                if all_outputs_exist:
                    logger.info(f"All output files for {step_name} already exist, skipping.")
                    continue
                else:
                    logger.warning(f"Output files for {step_name} do not exist, running step.")
                    logger.info(f"DISPATCHING TO STEP: {step_name}")
                    step_func(**config[step_name]["action_args"])
    else:
        return dispatch[action](**config["action_args"])

def main(config):
    logger.info(f"Parsed config: {config}")
    action = config["action"]
    logger.info(f"Running action: {action}")
    assert action in actions
    dispatch_to_action(action)

actions = dispatch.keys()

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Kick off pipeline run")
    parser.add_argument("--config_path", help="Path to the pipeline configuration file")
    args = parser.parse_args()
    config = parse_config(config_path=args.config_path)
    main(config)
