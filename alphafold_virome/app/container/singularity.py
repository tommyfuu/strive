"""
python wrapper for running container with Singularity
"""

from subprocess import run
import os
from shlex import quote


def build_singularity_image(
    tar_path: str = os.path.join(os.getcwd(), "container", "alphafold_virome.tar")
):
    """rebuilds the singularity image from a tar archive"""
    # cmd = [
    #     "singularity",
    #     "build",
    #     # "--platform",
    #     # "linux/x86_64",
    #     quote(os.path.join(os.getcwd(), "container", "alphafold_virome.sif")),
    #     f"docker-archive:{quote(tar_path)}",
    # ]
    cmd = [
        "singularity",
        "build",
        # "--platform",
        # "linux/x86_64",
        quote(os.path.join(os.getcwd(), "container", "alphafold_virome.sif")),
        quote(os.path.join(os.getcwd(), "container", "Singularity")),
    ]
    print(f"running {cmd}")
    run(cmd)


def run_with_singulairity(
    config_path: str, build: bool = False, interactive: bool = False
):
    if build:
        build_singularity_image()
    cmd_func = "shell" if interactive else "exec"
    config_dir = os.path.dirname(config_path)
    config_dir_container = os.path.join(
        "/workspace", "alphafold_virome", "app", "configs"
    )
    config_path_container = os.path.join(
        config_dir_container, os.path.basename(config_path)
    )
    cmd = [
        "singularity",
        cmd_func,
        "-B",
        f"{os.getcwd()}/example:/app/example",
        "-B",
        f"{quote(config_dir)}:{quote(config_dir_container)}",
        "-B",
        f"{os.getcwd()}/collabfold_db:/workspace/db:rw",
        "-B",
        f"{os.getcwd()}/collabfold_cache:/workspace/cache:rw",
        "-B",
        f"{os.getcwd()}/example:/workspace/example",
        "-B",
        f"{os.getcwd()}/source_data:/workspace/source_data",
        "-B",
        f"{os.getcwd()}/pipeline_products:/workspace/pipeline_products",
        "-B",
        f"{os.getcwd()}/alphafold_virome:/workspace/alphafold_virome",
        quote(os.path.join(os.getcwd(), "container", "alphafold_virome.sif")),
    ]
    if not interactive:
        cmd += [
            "bash",
            "-c",
            f"python3 /workspace/alphafold_virome/app/main.py --config_path {config_path_container}",
        ]
    print(f"running {cmd}")
    run(cmd)
