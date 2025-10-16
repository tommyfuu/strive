# AlphaFold Protein Structure Prediction Pipeline

A complete automated pipeline for predicting protein structures from FASTA sequences using ColabFold/AlphaFold. Designed for high-throughput processing of viral proteomes in HPC environments.

## Overview

This pipeline automates the entire process of protein structure prediction, from raw FASTA sequences to filtered, organized PDB files. It handles long sequences, batch processing, and integrates with Singularity containers for reproducible execution.

**Key Features:**
- Automatic chunking of long protein sequences
- Batch MSA (Multiple Sequence Alignment) generation
- GPU-accelerated structure prediction with ColabFold
- Automated PDB file extraction and organization
- Quality filtering based on sequence length
- Optimized for HPC environments with shared database resources

## Pipeline Workflow

![Training Pipeline Flowchart](training_pipeline_flowchart.png)

### Core Pipeline Steps

```
1. process_fasta.py
   └─> Split long sequences into chunks (default: 2000 aa)

2. run_msa_all.py
   └─> Generate MSA for each sequence using ColabFold search

3. run_colabfold_batch.py
   └─> Predict 3D structures from MSA files (GPU-accelerated)

4. run_extract_pdb.py
   └─> Extract all PDB files from prediction directories

5. matching_0425.py
   └─> Filter by sequence length & rename PDB files
```

The flowchart above shows the complete training pipeline including downstream clustering and analysis steps. The scripts documented in this README focus on the core AlphaFold prediction workflow (steps 1-5 above).

## Prerequisites

### System Requirements
- Linux-based HPC environment
- NVIDIA GPU(s) for structure prediction
- Sufficient disk space for databases (~2TB) and outputs

### Required Software
- **Python 3.x** with packages:
  - BioPython (`pip install biopython`)
- **Singularity/Apptainer** (for container execution)
- **ColabFold** (Singularity image)
  - Default path: `/programs/colabfold-1.5.5/colabfold.sif`
- **MMseqs2** (for sequence searches)
  - Default path: `/usr/local/envs/colabfold/bin/mmseqs`

### Database Setup
The pipeline expects ColabFold databases at these locations:
- **Cache**: `/home2/shared/alphafold/colabfold_cache.tar`
- **Database**: `/home2/shared/alphafold/colabfolddb.tar`

These will be automatically extracted on first run.

## Directory Structure

```
project/
├── input_sequences.fasta          # Your input FASTA file
├── processed_sequences.fasta      # After chunking (Step 1)
├── msa_result/                    # MSA outputs (Step 2)
│   ├── seq1/
│   ├── seq2/
│   └── ...
├── predictions/                   # Structure predictions (Step 3)
│   ├── batch_1/
│   ├── batch_2/
│   └── ...
├── pdb_files/                     # Extracted PDB files (Step 4)
└── pdb_files_filtered/            # Final filtered PDBs (Step 5)
```

## Scripts Documentation

### 1. process_fasta.py

**Purpose:** Split long protein sequences into manageable chunks for prediction.

**Usage:**
```bash
python process_fasta.py <input_fasta> <output_fasta> [--chunk_size SIZE]
```

**Arguments:**
- `input_fasta` (required): Path to input FASTA file
- `output_fasta` (required): Path for output chunked FASTA file
- `--chunk_size` (optional): Maximum sequence length per chunk (default: 2000)

**Example:**
```bash
python process_fasta.py \
  input_sequences.fasta \
  processed_sequences.fasta \
  --chunk_size 2000
```

**Output:** FASTA file with sequences longer than `chunk_size` split into multiple entries named `{original_id}_chunk1`, `{original_id}_chunk2`, etc.

---

### 2. run_msa_all.py

**Purpose:** Generate Multiple Sequence Alignments for all input sequences using ColabFold search.

**Usage:**
```bash
python run_msa_all.py <input> <output_base> [OPTIONS]
```

**Arguments:**
- `input` (required): Path to a FASTA file or directory containing FASTA files
- `output_base` (required): Directory to store MSA result subdirectories
- `--install-dir, -d` (optional): Directory to extract cache/db into (default: current directory)
- `--threads, -t` (optional): Number of threads for colabfold_search (default: 88)
- `--image, -s` (optional): Path to ColabFold Singularity image (default: `/programs/colabfold-1.5.5/colabfold.sif`)
- `--mmseqs, -m` (optional): Path to mmseqs binary (default: `/usr/local/envs/colabfold/bin/mmseqs`)

**Example (single file):**
```bash
python run_msa_all.py \
  processed_sequences.fasta \
  msa_result \
  --install-dir /home2/user/project \
  --threads 88
```

**Example (directory):**
```bash
python run_msa_all.py \
  /path/to/fasta_directory \
  msa_result \
  --install-dir /home2/user/project
```

**Output:** Creates subdirectories in `output_base`, one per input sequence, containing MSA files (`.a3m` format).

**Note:** First run will extract databases from tar archives. Subsequent runs reuse extracted data.

---

### 3. run_colabfold_batch.py

**Purpose:** Run ColabFold structure prediction on MSA files using GPU acceleration.

**Usage:**
```bash
python run_colabfold_batch.py <fasta> <msa_dir> <pred_dir> <gpu_number> [OPTIONS]
```

**Arguments:**
- `fasta` (required): Path to input FASTA file (for reference)
- `msa_dir` (required): Directory containing MSA files from step 2
- `pred_dir` (required): Directory to write prediction outputs
- `gpu_number` (required): Total number of GPUs available
- `--cache-dir` (optional): Path to ColabFold cache (default: `/home2/shared/alphafold/colabfold_cache.tar`)
- `--db-dir` (optional): Path to ColabFold database (default: `/home2/shared/alphafold/colabfolddb.tar`)
- `--recycle` (optional): Number of recycle iterations (default: 1)
- `--models` (optional): Number of models to run (default: 1)
- `--image, -s` (optional): Path to ColabFold Singularity image

**Example:**
```bash
python run_colabfold_batch.py \
  processed_sequences.fasta \
  msa_result/sequence_name \
  predictions/sequence_name \
  2 \
  --recycle 3 \
  --models 5
```

**Output:** PDB files, confidence scores (pLDDT), and PAE plots in `pred_dir`.

**Note:** Uses GPU 0 by default. For batch processing across multiple GPUs, wrap with a job scheduler or loop.

---

### 4. run_extract_pdb.py

**Purpose:** Extract and collect all PDB files from prediction output directories.

**Usage:**
```bash
python run_extract_pdb.py --source-dirs <DIR1> [DIR2 ...] --target-dir <OUTPUT_DIR>
```

**Arguments:**
- `--source-dirs` (required): List of source directories to search for PDB files
- `--target-dir` (required): Directory to copy found PDB files into

**Example:**
```bash
python run_extract_pdb.py \
  --source-dirs predictions/batch_1 predictions/batch_2 predictions/batch_3 \
  --target-dir pdb_files_all
```

**Output:** All PDB files copied into a single target directory.

---

### 5. matching_0425.py

**Purpose:** Filter PDB files by sequence length and rename them based on original sequence names.

**Usage:**
```bash
python matching_0425.py --fasta-dir <FASTA_DIR> --pdb-base-dir <PDB_DIR> --incomplete-dir <INCOMPLETE_DIR> [OPTIONS]
```

**Arguments:**
- `--fasta-dir, -f` (required): Directory containing batch FASTA files (`batch_*.fasta`)
- `--pdb-base-dir, -p` (required): Base directory containing PDB subfolders (e.g., `batch_1`, `batch_2`)
- `--incomplete-dir, -i` (required): Output directory for filtered-out PDB files
- `--min-length, -m` (optional): Minimum sequence length to keep (default: 100)

**Example:**
```bash
python matching_0425.py \
  --fasta-dir /home2/user/fasta_batches \
  --pdb-base-dir /home2/user/pdb_predictions \
  --incomplete-dir /home2/user/pdb_incomplete \
  --min-length 100
```

**Output:**
- Renames PDB files to match original sequence names
- Moves sequences shorter than `min-length` to `incomplete-dir`
- Keeps valid predictions in original PDB directories

---

## Complete Pipeline Example

Here's a full end-to-end example for processing viral protein sequences:

```bash
# Set up your project directory
PROJECT_DIR="/home2/user/virome_project"
cd $PROJECT_DIR

# Step 1: Process and chunk long sequences
python process_fasta.py \
  raw_sequences.fasta \
  processed_sequences.fasta \
  --chunk_size 2000

# Step 2: Generate MSA for all sequences
python run_msa_all.py \
  processed_sequences.fasta \
  msa_results \
  --install-dir $PROJECT_DIR \
  --threads 88

# Step 3: Run structure prediction (example for one sequence)
# For batch processing, wrap this in a loop or use a job array
python run_colabfold_batch.py \
  processed_sequences.fasta \
  msa_results/processed_sequences \
  predictions/processed_sequences \
  4 \
  --recycle 3 \
  --models 5

# Step 4: Extract all PDB files
python run_extract_pdb.py \
  --source-dirs predictions/batch_1 predictions/batch_2 \
  --target-dir pdb_files_all

# Step 5: Filter and rename PDB files
python matching_0425.py \
  --fasta-dir fasta_batches \
  --pdb-base-dir pdb_files_all \
  --incomplete-dir pdb_incomplete \
  --min-length 100
```

## Configuration & Customization

### Performance Tuning

**Thread Count:**
- Default: 88 threads for MSA generation
- Adjust based on your CPU cores: `--threads <N>`
- More threads = faster MSA, but diminishing returns beyond 64-88

**GPU Configuration:**
- Prediction uses `CUDA_VISIBLE_DEVICES=0` by default
- For multi-GPU: modify `run_colabfold_batch.py` or use job arrays
- Monitor GPU memory usage with `nvidia-smi`

**Model Parameters:**
- `--recycle`: Number of refinement cycles (1-3)
  - Higher = better quality, slower
  - Recommended: 3 for publication-quality structures
- `--models`: Number of AlphaFold models (1-5)
  - More models = better confidence estimates
  - Recommended: 5 for final predictions, 1 for screening

**Sequence Chunking:**
- Default chunk size: 2000 amino acids
- Longer chunks: better for domain interactions, slower prediction
- Shorter chunks: faster, but may miss inter-domain contacts

**Filtering Thresholds:**
- Default minimum length: 100 amino acids
- Adjust based on your biological questions
- Very short sequences (<50 aa) often have poor predictions

### Resource Management

**Disk Space:**
- Databases: ~2 TB (ColabFold DB + cache)
- MSA outputs: ~100 MB per sequence
- Predictions: ~50-200 MB per sequence
- Plan for 3-5x input data size

**Memory:**
- MSA generation: 16-32 GB RAM
- Prediction: 16-40 GB GPU memory (depends on sequence length)

**Time Estimates:**
- MSA: 5-30 minutes per sequence (depends on length)
- Prediction: 10-60 minutes per sequence per model

## Troubleshooting

### Common Issues

**Issue:** "Database not found" or extraction errors
- **Solution:** Ensure `/home2/shared/alphafold/` paths are accessible
- Check disk space in `--install-dir`
- Verify tar archives are not corrupted

**Issue:** GPU out of memory
- **Solution:**
  - Reduce sequence length by increasing chunking
  - Use fewer models (`--models 1`)
  - Reduce recycles (`--recycle 1`)

**Issue:** Slow MSA generation
- **Solution:**
  - Increase `--threads` (up to available CPU cores)
  - Check database is extracted (not reading from tar)
  - Verify fast storage for database (SSD preferred)

**Issue:** "No PDB files found"
- **Solution:**
  - Check prediction logs in `log_*.log` files
  - Verify MSA files exist in input directory
  - Ensure ColabFold completed successfully (check exit codes)

**Issue:** Singularity "bind mount" errors
- **Solution:**
  - Verify all paths are absolute (not relative)
  - Check directory permissions
  - Ensure mount points exist before running

### Log Files

Each script generates log files:
- `log_<sequence_name>.log` - Contains stdout/stderr from ColabFold
- Check these first when debugging failures

## Best Practices

1. **Test with small datasets first** - Run 5-10 sequences before scaling up
2. **Monitor disk usage** - MSA and predictions consume significant space
3. **Use job schedulers** - For HPC environments, wrap scripts in SLURM/PBS jobs
4. **Backup predictions** - Keep original PDB files before filtering
5. **Version control** - Track which ColabFold version and parameters were used
6. **Validate structures** - Check pLDDT scores and PAE plots for quality
7. **Batch intelligently** - Group similar-length sequences for efficient GPU usage

## References

- **AlphaFold:** Jumper et al. (2021) Nature, doi:10.1038/s41586-021-03819-2
- **ColabFold:** Mirdita et al. (2022) Nature Methods, doi:10.1038/s41592-022-01488-1
- **ColabFold Documentation:** https://github.com/sokrypton/ColabFold
- **AlphaFold Database:** https://alphafold.ebi.ac.uk/

## License

Please ensure compliance with AlphaFold and ColabFold licenses when using this pipeline.

---

**Questions or Issues?** Check the troubleshooting section above or consult your HPC administrator for environment-specific configuration.
