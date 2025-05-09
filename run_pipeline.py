from alphafold_virome.app.api import run_with_container
import os
import argparse

# config_path = os.path.join(
#     os.getcwd(), "alphafold_virome", "app", "configs", "process.json"
# )

# ## MAYBE TODO: ARGPARSE
# build = True
# # interactive = True
# interactive = False
# # singularity = True
# singularity = False

## replace the above options with an argparse
parser = argparse.ArgumentParser(description="Run the pipeline")
parser.add_argument(
    "-o", "--option", help="Pipeline option, match or train. Currently only match is implemented", default='train'
)
parser.add_argument(
    "-b", "--build", help="Build the docker image", action="store_true", default=True
)
parser.add_argument(
    "-i", "--interactive", help="Run in interactive mode within the docker or singularity env", action="store_true", default=True
)
parser.add_argument(
    "-s", "--singularity", help="Run with singularity, otherwise run with docker", action="store_true", default=False
)

tag = "0.1"
args = parser.parse_args()
option = args.option
build = args.build
interactive = args.interactive
singularity = args.singularity

if option == 'match':
    config_path = os.path.join(
        os.getcwd(), "alphafold_virome", "app", "configs", "process.json"
    )
elif option == 'train':
    config_path = os.path.join(
        os.getcwd(), "alphafold_virome", "app", "configs", "process.json"
    )
else:
    raise ValueError(f"Invalid option: {option}. Choose 'match' or 'train'.")


if __name__ == "__main__":
    run_with_container(
        config_path=config_path,
        tag=tag,
        interactive=interactive,
        build=build,
        singularity=singularity,
    )
