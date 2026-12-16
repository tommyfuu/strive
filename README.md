# STRIVE — Structural Viral Classification

STRIVE classifies viral genomes by **protein structure** rather than sequence alone. It predicts 3Di structural tokens for viral proteins, searches them against a structural reference database with Foldseek, and places new viruses into structure-based clusters.

🌐 **Project website:** https://tommyfuu.github.io/strive/

📊 **Key findings:** https://tommyfuu.github.io/strive/findings.html

---

## Requirements

- [conda](https://docs.conda.io/) / [mamba](https://mamba.readthedocs.io/)
- [Nextflow](https://www.nextflow.io/) 25.04.7 (installed by the conda env below)
- Apptainer/Singularity **or** Docker
- *(Optional)* NVIDIA GPU with **CUDA 11.0+** for the GPU-enabled pipeline

## Quick start

```bash
# 1. Create and activate the environment
mamba create -n strive -c conda-forge -c bioconda python=3.10 nextflow==25.04.7
conda activate strive

# 2. Download the reference data from Zenodo (into ./source_data)
#    (while the Zenodo record is unpublished, an access token is required)
ZENODO_TOKEN=<your-token> bash demo/zenodo_pull.sh

# 3. Edit the paths in nextflow_params.json (see below)

# 4. Run the pipeline
nextflow run main.nf -params-file nextflow_params.json              # Apptainer/Singularity (default)
nextflow run main.nf -params-file nextflow_params.json -profile docker   # Docker
```

## Configuration

### `nextflow_params.json`

| Parameter | Description |
|---|---|
| `source_data_folder` | Folder containing the Zenodo reference data |
| `output_dir` | Where results are written (must exist and be writable) |
| `input_viruses` | FASTA file of the viral genomes to classify |
| `ref_db_dir` | Path to the 3Di reference database (`source_data/3di_reference_db`) |
| `output_summary` | Name of the summary CSV for new points |
| `tsne_threshold` | t-SNE plotting threshold |
| `extract_nonzero` / `nonzero_output` | Optionally write only non-zero hits to a separate CSV |
| `max_jaccard_distance` | Maximum Jaccard distance for cluster assignment |
| `skip_default_tsne` | Set to `1` to skip the default t-SNE plot |
| `gpu` | `1` to use the GPU, `0` for CPU only |

### `nextflow.config`

Two profiles are provided:

- **`standard`** (default): Apptainer with GPU passthrough
- **`docker`**: Docker

Both pull the container `docker://wdl2459/strive:0.1` from Docker Hub. To use a locally built image, change `process.container` (commented-out alternatives are in the file). The container definition lives in [`src/container/`](src/container/).

## Repository layout

```
main.nf                 Nextflow pipeline
nextflow.config         Runtime profiles (Apptainer / Docker)
nextflow_params.json    Pipeline parameters
src/strive/scripts/     Python scripts called by the pipeline
src/container/          Dockerfile, Singularity definition, requirements
demo/                   Example input and Zenodo download script
docs/                   Project website (GitHub Pages)
```

## Contact

For questions or bug reports, please [open an issue](https://github.com/tommyfuu/strive/issues) on GitHub or contact wol4002@med.cornell.edu / sminot@cirro.bio.

## License

See [LICENSE](LICENSE).
