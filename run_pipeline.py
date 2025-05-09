from alphafold_virome.app.api import run_with_container
import os

config_path = os.path.join(
    os.getcwd(), "alphafold_virome", "app", "configs", "process.json"
)
build = True
interactive = True
singularity = True
tag = "0.1"
if __name__ == "__main__":
    run_with_container(
        config_path=config_path,
        tag=tag,
        interactive=interactive,
        build=build,
        singularity=singularity,
    )
