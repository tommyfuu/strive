"""
python wrapper for running container with Docker
"""

from subprocess import check_call, run
import os
from shlex import quote


def build_docker_image(tag: str = "0.1"):
    """rebuilds the docker image with a given tag"""
    cmd = [
        "docker",
        "build",
        "--platform",
        "linux/x86_64",
        "-f",
        quote(os.path.join(os.getcwd(), "container", "Dockerfile")),
        "-t",
        quote(f"alphafold_virome:{tag}"),
        quote(os.getcwd()),
    ]
    print(f"running {cmd}")
    check_call(cmd)


def run_with_docker(
    config_path: str, tag: str = "0.1", interactive: bool = False, build: bool = False
):
    """Runs the pipeline in Docker, with a specified configuration"""
    if build:
        build_docker_image(tag=tag)
    config_path_container = os.path.join(
        "/workspace",
        "alphafold_virome",
        "app",
        "configs",
        os.path.basename(config_path),
    )
    cmd = [
        "docker",
        "run",
        "--rm",
    ]
    if interactive:
        cmd += ["-it"]
    cmd += [
        "-v",
        f"{os.getcwd()}/example:/app/example",
        "-v",
        f"{quote(config_path)}:{quote(config_path_container)}",
        "-v",
        f"{os.getcwd()}/collabfold_db:/workspace/db:rw",
        "-v",
        f"{os.getcwd()}/collabfold_cahce:/workspace/cache:rw",
        "-v",
        f"{os.getcwd()}/example:/workspace/example",
        "-v",
        f"{os.getcwd()}/source_data:/workspace/source_data",
        "-v",
        f"{os.getcwd()}/pipeline_products:/workspace/pipeline_products",
        "-v",
        f"{os.getcwd()}/alphafold_virome:/workspace/alphafold_virome",
        f"alphafold_virome:{tag}",
        "bash",
    ]
    if not interactive:
        cmd += [
            "-c",
            f"python3 /workspace/alphafold_virome/app/main.py "
            f"--config_path {config_path_container}",
        ]
    print(f"running {cmd}")
    run(cmd)
