# 3Di Matching Pipeline — Reproduction Instructions

This document is a single, top-to-bottom guide to reproduce the 3Di pipeline: from environment setup to the final 10×54,465 presence–absence matrix.

---

## 1. Environment and paths

- **BASE_DIR**: Your project root, e.g. `/home2/chl4034/3di_matching`. All paths below are relative to `BASE_DIR` unless noted.
- **Python**: `python3` with `pandas` (for reading Parquet).

---

## 2. Setup: Install Foldseek and ProstT5

### 2.1 Install Foldseek

**GPU version (recommended)** — use when you have an NVIDIA GPU, glibc >= 2.17, and driver >= 525.60.13. Createdb is much faster.
use any from biohpc GPU gen2 servers should be fine.


```bash
cd $BASE_DIR
wget https://mmseqs.com/foldseek/foldseek-linux-gpu.tar.gz
tar xvfz foldseek-linux-gpu.tar.gz
export PATH=$(pwd)/foldseek/bin:$PATH
foldseek --version
```

**CPU version** — fallback when no GPU is available:

```bash
cd $BASE_DIR
wget https://mmseqs.com/foldseek/foldseek-linux-avx2.tar.gz
tar xvfz foldseek-linux-avx2.tar.gz
export PATH=$(pwd)/foldseek/bin:$PATH
foldseek --version
```

### 2.2 Download ProstT5 model weights (~2.3 GB)

Required. You must run this yourself; the pipeline will not work without it.

**How to download:** From your project root, run the command below. Foldseek will fetch the ProstT5 weights (~2.3 GB) and create the directory `prostt5_weights/` in the current directory.

```bash
cd $BASE_DIR
foldseek databases ProstT5 prostt5_weights tmp
# After this finishes, you should see the directory: prostt5_weights/
```

Createdb requires `--prostt5-model prostt5_weights`; otherwise it will fail.

---

## 3. Input assets

| Asset | Path | Description |
|-------|------|-------------|
| Query virus FASTA | `10_testing_viruses_sequence.fasta` | Used to build query_db and as virus list for the matrix |
| Representative mapping | `combined_data_updated.csv` (this is in zenodo)| Maps query_id → representative (54,465 representatives) |
| Reference DB (ref_db) | See Step 0 | Download from Box and extract into `foldseek_output/` |

---

## 4. Step-by-step

### Step 0 — Get the reference database (ref_db)

- **Input**: None (ensure `foldseek_output/` exists, e.g. `mkdir -p foldseek_output`).
- **Command**:
  - Download the ref_db archive from Box:  
    **https://wcm.box.com/s/5ynle0myrx6ili356cwr7bqs82yxy1zw**
  - Extract it into `foldseek_output/` so that you have `foldseek_output/ref_db`, `foldseek_output/ref_db_ss`, and all other `ref_db*` files.
- **Output**: All `foldseek_output/ref_db*` files present.
- **Verify**: `ls foldseek_output/ref_db*` shows multiple files.

---

### Step 1 — Create the query database (query_db)

- **Input**: `10_testing_viruses_sequence.fasta`, and Setup done (Foldseek + `prostt5_weights`).
- **Command**:

```bash
./foldseek/bin/foldseek createdb 10_testing_viruses_sequence.fasta foldseek_output/query_db --prostt5-model prostt5_weights --threads 40 -v 3
```

With GPU you can add `--gpu 1` (and e.g. `CUDA_VISIBLE_DEVICES=0` if needed).

- **Output**: `foldseek_output/query_db*`; **completion signal**: file `foldseek_output/query_db_ss` exists.
- **Verify**: `test -f foldseek_output/query_db_ss && echo OK`

---

### Step 2 — Check query DB is ready

- **Input**: None (script only checks).
- **Command**: Handled inside `run_search_and_generate_matrix.sh`: it checks that `foldseek_output/query_db_ss` exists.
- **Output**: None; script exits with error if the file is missing.
- **Verify**: `test -f foldseek_output/query_db_ss`

---

### Step 3 — Foldseek search

- **Input**: `foldseek_output/query_db`, `foldseek_output/ref_db`.
- **Command**:

```bash
./foldseek/bin/foldseek search foldseek_output/query_db foldseek_output/ref_db foldseek_output/search_result tmp --max-seqs 1 --threads 40 -v 3
```

- **Output**: `foldseek_output/search_result*`
- **Verify**: `ls foldseek_output/search_result*`

---

### Step 4 — Convert results to TSV

- **Input**: `foldseek_output/query_db`, `foldseek_output/ref_db`, `foldseek_output/search_result`.
- **Command**:

```bash
./foldseek/bin/foldseek convertalis foldseek_output/query_db foldseek_output/ref_db foldseek_output/search_result search_results.tsv --format-output query,target,fident,evalue,bits --threads 40
```

- **Output**: `search_results.tsv` (no header; columns: query, target, fident, evalue, bits).
- **Verify**: `wc -l search_results.tsv`, `head -5 search_results.tsv`

---

### Step 5 — Search results summary (optional)

Done inside the script (`wc -l` and `head -10`). No new files.

---

### Step 6 — Generate presence–absence matrix

- **Input**: `10_testing_viruses_sequence.fasta`, `combined_data_updated.csv`, `search_results.tsv`.
- **Command**:

```bash
python3 generate_presence_absence_matrix.py
```

- **Output**: `10_testing_viruses_profiles.parquet`
- **Verify**:

```bash
python3 -c "import pandas as pd; df = pd.read_parquet('10_testing_viruses_profiles.parquet'); print(df.shape)"
```

Expected shape: `(10, 54466)`.

---

## 5. One-command run (after Step 0 and Step 1)

Once ref_db is in `foldseek_output/` and query_db has been created (Step 1), run:

```bash
cd $BASE_DIR
./run_search_and_generate_matrix.sh
```

This performs Steps 2–6 and produces `search_results.tsv` and `10_testing_viruses_profiles.parquet`.

---

## 6. Final output

- **File**: `10_testing_viruses_profiles.parquet`
- **Shape**: 10 rows × 54,466 columns (1 column `virus_id` + 54,465 representative columns).
- **Meaning**: Each row is a virus; each column is 0 or 1 indicating whether at least one protein from that virus matched that representative.

To inspect:

```bash
python3 -c "import pandas as pd; df = pd.read_parquet('10_testing_viruses_profiles.parquet'); print(df.shape); print(df.head())"
```

---

*For the full pipeline script, see `run_search_and_generate_matrix.sh` in this directory.*
