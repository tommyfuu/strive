"""
updates the nextflow params.json file for running on a single virus, works with run_one_at_a_time.sh
"""
import json
import argparse
parser = argparse.ArgumentParser()
parser.add_argument('--virus_folder')
parser.add_argument('--output_dir')


if __name__ == "__main__":
    args = parser.parse_args()
    with open('nextflow_params.json', mode='r') as f:
        config = json.load(f)
    config['virus_folder'] = args.virus_folder
    config['output_dir'] = args.output_dir
    with open('nextflow_params_single_virus.json', mode='w') as f:
        json.dump(config, f)
