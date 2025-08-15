"""helper code for API"""

import json
import shlex
import subprocess
from alphafold_virome.app.container import build_singularity_image, build_docker_image, run_with_docker, run_with_singulairity
import logging
logger = logging.getLogger(__name__)

def parse_config(config_path: str):
    """Read config file to dictionary"""
    with open(config_path, mode="r") as f:
        config = json.loads(f.read())
    return config


def model_setup():
    """downloads model weights adapted from https://github.com/sokrypton/ColabFold/blob/main/colabfold/download.py"""
    from colabfold.download import download_alphafold_params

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

def run_with_container(
    config_path: str,
    tag: str = 0.01,
    interactive: bool = False,
    build: bool = False,
    singularity: bool = False,
):
    """thin wrapper for calling containers from either singularity or Docker"""
    if singularity:
        run_with_singulairity(
            config_path=config_path, interactive=interactive, build=build
        )
    else:
        run_with_docker(
            config_path=config_path, tag=tag, interactive=interactive, build=build
        )

def build_container(
    config_path: str,
    tag: str = 0.01,
    interactive: bool = False,
    build: bool = False,
    singularity: bool = False,
):
    """Thin wrapper for building docker and singularity containers"""
    if singularity:
        build_singularity_image()
    else:
        build_docker_image(tag = tag)
