from alphafold_virome.app.api import run_with_container, build_container

# from alphafold_virome.app.container import build_singularity_image
import os
import argparse

## replace the above options with an argparse
parser = argparse.ArgumentParser(description="Run the pipeline")
parser.add_argument(
    "-o",
    "--option",
    help="Pipeline option, match or train. Currently only match is implemented",
    default="match",
)
parser.add_argument("-b", "--build", help="Build the docker image", action="store_true")
parser.add_argument(
    "-i",
    "--interactive",
    help="Run in interactive mode within the docker or singularity env",
    action="store_true",
)
parser.add_argument(
    "-s",
    "--singularity",
    help="Run with singularity, otherwise run with docker",
    action="store_true",
    default=False,
)
parser.add_argument(
    "--config_path",
    help="Optional path to a yaml configuration file, overrides the -o argument",
    default=None,
)

tag = "0.1"
args = parser.parse_args()
option = args.option
build = args.build
interactive = args.interactive
singularity = args.singularity
config_path = args.config_path

if option == "match":
    config_path = (
        os.path.join(
            os.getcwd(), "alphafold_virome", "app", "configs", "matching_pipeline.json"
        )
        if config_path is None
        else config_path
    )
elif option == "train":
    # TODO: to change - placeholder
    config_path = (
        os.path.join(os.getcwd(), "alphafold_virome", "app", "configs", "process.json")
        if config_path is None
        else config_path
    )
else:
    raise ValueError(f"Invalid option: {option}. Choose 'match' or 'train'.")


if __name__ == "__main__":
    if build:
        build_container(
            config_path=config_path,
            tag=tag,
            interactive=interactive,
            build=build,
            singularity=singularity,
        )
    else:
        run_with_container(
            config_path=config_path,
            tag=tag,
            interactive=interactive,
            build=build,
            singularity=singularity,
        )
