#!/bin/bash
# Complete pipeline: search + generate presence-absence matrix
# Full reproduction guide (setup, steps, inputs/outputs): see REPRODUCTION_INSTRUCTIONS.md

set -e  # Exit on error

BASE_DIR="/home2/chl4034/3di_matching"
cd "$BASE_DIR"

echo "=========================================="
echo "Foldseek Search and Matrix Generation"
echo "=========================================="
echo "Start time: $(date)"
echo ""

# Step 1: Check if query_db_ss exists
echo "[Step 1] Checking if query_db is ready..."
if [ ! -f "foldseek_output/query_db_ss" ]; then
    echo "ERROR: query_db_ss not found. ProstT5 processing not complete."
    echo "Please wait for 'foldseek createdb' to finish first."
    exit 1
fi
echo "✓ query_db_ss found"
echo ""

# Step 2: Run foldseek search
echo "[Step 2] Running foldseek search..."
echo "Command: foldseek search with --max-seqs 1"
./foldseek/bin/foldseek search \
    foldseek_output/query_db \
    foldseek_output/ref_db \
    foldseek_output/search_result \
    tmp \
    --max-seqs 1 \
    --threads 40 \
    -v 3

echo "✓ Search completed"
echo ""

# Step 3: Convert results to TSV
echo "[Step 3] Converting results to TSV format..."
./foldseek/bin/foldseek convertalis \
    foldseek_output/query_db \
    foldseek_output/ref_db \
    foldseek_output/search_result \
    search_results.tsv \
    --format-output query,target,fident,evalue,bits \
    --threads 40

echo "✓ TSV generated: search_results.tsv"
echo ""

# Step 4: Check search results
echo "[Step 4] Search results summary:"
echo "Total matches: $(wc -l < search_results.tsv)"
echo "Sample results:"
head -10 search_results.tsv
echo ""

# Step 5: Generate presence-absence matrix
echo "[Step 5] Generating presence-absence matrix..."
python3 generate_presence_absence_matrix.py

echo ""
echo "=========================================="
echo "Pipeline Complete!"
echo "End time: $(date)"
echo "=========================================="
echo ""
echo "Output files:"
echo "  - search_results.tsv"
echo "  - 10_testing_viruses_profiles.parquet"
echo ""
echo "To view the matrix:"
echo "  python3 -c \"import pandas as pd; df = pd.read_parquet('10_testing_viruses_profiles.parquet'); print(df.shape); print(df.head())\""
