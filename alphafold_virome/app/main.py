"""Read in configuration and run sections of the pipeline"""

import argparse
from api import parse_config, setup
from alphafold_virome.scripts.training_pipeline import process_fasta
from alphafold_virome.scripts.matching_pipeline import step1_diamond_searching


dispatch = {"process_fasta": process_fasta, "setup": setup,
           "matching_pipeline": {'step1_diamond_search': step1_diamond_searching}}

def dispatch_to_action(action: str):
    """Dispatch to the correct action based on the action name"""
    # check if dispatch[action] is a dict
    if isinstance(dispatch[action], dict):
        for step_name, step_func in dispatch[action].items():
            return step_func(**config[step_name]["action_args"])
    else:
        return dispatch[action](**config["action_args"])

actions = dispatch.keys()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Kick off pipeline run")
    parser.add_argument("--config_path", help="Path to the pipeline configuration file")
    args = parser.parse_args()
    config = parse_config(config_path=args.config_path)
    print("Parsed config:", config)
    action = config["action"]
    print("Running action:", action)
    assert action in actions
    dispatch_to_action(action)
