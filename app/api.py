"""helper code for API"""
import json
import shlex
import subprocess
from colabfold.download import download_alphafold_params

def parse_config(config_path: str):
    """Read config file to dictionary"""
    with open(config_path, mode="r") as f:
        config = json.loads(f.read())
    return config

def model_setup():
    """downloads model weights adapted from https://github.com/sokrypton/ColabFold/blob/main/colabfold/download.py"""
    download_alphafold_params("alphafold2_multimer_v3")
    download_alphafold_params("AlphaFold2-ptm")

def db_setup():
    """download alpha fold db by running https://github.com/sokrypton/ColabFold/blob/main/setup_databases.sh"""
    cmd = "/bin/bash -c 'export MMSEQS_NO_INDEX=1 && bash /app/setup_databases.sh /db'"
    subprocess.run(shlex.split(cmd))


def setup():
    """download alphafold model weights and database"""
    model_setup()
    db_setup()
