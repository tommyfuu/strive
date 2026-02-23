# Foldseek GPU-Accelerated Database Creation Plan

## Overview

Create a Foldseek structural database from `/home2/chl4034/3di_matching/processed_ref_database.fasta` (1,596,860 sequences) using 2x A40 GPUs for maximum performance.

## Key Strategy

**GPU Acceleration:** Foldseek's `createdb` command supports GPU acceleration for ProstT5 inference, providing **10-100x speedup** compared to CPU. The A40 GPUs (Ampere architecture, 48GB VRAM each) are perfect for this task.

**Multi-GPU Utilization:** Foldseek can leverage both GPUs simultaneously using the `CUDA_VISIBLE_DEVICES` environment variable.

## Architecture

```mermaid
flowchart LR
    FASTA[FASTA File<br/>1.6M sequences] --> ProstT5[ProstT5 Model<br/>GPU Inference]
    ProstT5 --> GPU1[A40 GPU 0<br/>48GB VRAM]
    ProstT5 --> GPU2[A40 GPU 1<br/>48GB VRAM]
    GPU1 --> ThreeDi[3Di Structural<br/>Alphabet]
    GPU2 --> ThreeDi
    ThreeDi --> FoldseekDB[Foldseek Database]
```

## Implementation Steps

### 1. Setup on A40 GPU Node

SSH to the compute node with A40 GPUs and verify GPU availability:

```bash
nvidia-smi  # Verify both A40s are visible
```

### 2. Install GPU-Enabled Foldseek

Download and install the GPU-accelerated version (requires glibc >= 2.17, NVIDIA driver >= 525.60.13):

```bash
cd /home2/chl4034/3di_matching
wget https://mmseqs.com/foldseek/foldseek-linux-gpu.tar.gz
tar xvfz foldseek-linux-gpu.tar.gz
export PATH=$(pwd)/foldseek/bin/:$PATH

# Verify installation
foldseek --version
```

### 3. Download ProstT5 Model Weights

Download the pre-trained ProstT5 weights (~2.3 GB):

```bash
foldseek databases ProstT5 prostt5_weights tmp
```

This creates a `prostt5_weights` directory with the model files.

### 4. Create Database with Dual GPU Acceleration

**Option A: Use Both GPUs (Recommended for Maximum Speed)**

```bash
CUDA_VISIBLE_DEVICES=0,1 foldseek createdb \
    processed_ref_database.fasta \
    foldseek_output/ref_db \
    --prostt5-model prostt5_weights \
    --gpu 1 \
    --threads 16
```

**Option B: Use Single GPU (If Multi-GPU Causes Issues)**

```bash
CUDA_VISIBLE_DEVICES=0 foldseek createdb \
    processed_ref_database.fasta \
    foldseek_output/ref_db \
    --prostt5-model prostt5_weights \
    --gpu 1 \
    --threads 8
```

### 5. Monitor Progress

In a separate terminal, monitor GPU utilization:

```bash
watch -n 2 nvidia-smi
```

Expected metrics:
- **GPU Utilization:** 80-100%
- **Memory Usage:** 10-20 GB per GPU (well within 48GB limit)
- **Processing Time Estimate:** 
  - CPU-only reference: ~8.8 min for smaller dataset (Apple M1)
  - **Expected with 2x A40:** 30-90 minutes for 1.6M sequences (10-100x faster than CPU)

## Performance Considerations

**Why A40 GPUs are Optimal:**
- **Ampere Architecture:** Native FP16 tensor cores for transformer models
- **48GB VRAM:** Sufficient for ProstT5 model + large batch sizes
- **High Memory Bandwidth:** 696 GB/s enables fast inference

**Expected Speedup:**
- CPU-only (single core): ~40-80 hours estimated
- CPU (128 cores): ~8-16 hours estimated
- **1x A40 GPU: ~1-2 hours**
- **2x A40 GPUs: ~30-90 minutes**

**Thread Count Optimization:**
- Set `--threads` to 2x the number of physical CPU cores on the GPU node
- This parallelizes the sequence loading and post-processing while GPUs handle inference
- Check available cores with `nproc`

## Output

The command will create a Foldseek database in `foldseek_output/ref_db` containing:
- **3Di structural sequences** (20-letter alphabet encoding backbone geometry)
- **Database index files** for fast searching
- **Metadata** for each of the 1.6M sequences

Note: This database will **not** contain Cα coordinates, but supports:
- Structural searches
- Clustering
- Fast alignment

Features **not** available without structures:
- TM-score output
- LDDT calculation
- `--alignment-type 1` (TMalign)

## Verification

After completion, verify the database:

```bash
# Check database files
ls -lh foldseek_output/ref_db*

# Check number of entries
foldseek linsearch foldseek_output/ref_db foldseek_output/ref_db result tmp | grep "Database entries"
```

## Alternative: Cluster Submission (If Using SLURM/PBS)

If the A40 GPUs are managed by a job scheduler:

```bash
#!/bin/bash
#SBATCH --job-name=foldseek_createdb
#SBATCH --gres=gpu:a40:2
#SBATCH --cpus-per-task=16
#SBATCH --mem=100G
#SBATCH --time=4:00:00

module load cuda/11.8  # Or appropriate CUDA version

export PATH=/home2/chl4034/3di_matching/foldseek/bin:$PATH

CUDA_VISIBLE_DEVICES=0,1 foldseek createdb \
    /home2/chl4034/3di_matching/processed_ref_database.fasta \
    /home2/chl4034/3di_matching/foldseek_output/ref_db \
    --prostt5-model /home2/chl4034/3di_matching/prostt5_weights \
    --gpu 1 \
    --threads 16
```

Submit with: `sbatch job_script.sh`

## Cost-Benefit Analysis

**GPU Approach (Recommended):**
- **Time:** 30-90 minutes
- **Cost:** ~1-2 GPU-hours on A40s
- **Best for:** Your priority of maximum speed

**CPU Approach (Not Recommended):**
- **Time:** 8-16 hours (with 128 cores)
- **Cost:** 1000+ CPU-hours
- **Best for:** No GPU access scenarios

**Verdict:** Use both A40 GPUs for 10-50x speedup at minimal GPU-hour cost.

## TODO Checklist

- [ ] SSH to A40 GPU node and verify nvidia-smi shows both GPUs
- [ ] Download and install foldseek-linux-gpu.tar.gz
- [ ] Download ProstT5 model weights using foldseek databases command
- [ ] Execute createdb with --gpu 1 and CUDA_VISIBLE_DEVICES=0,1
- [ ] Verify database creation and check entry count
