# downloading the tool
wget http://github.com/bbuchfink/diamond/releases/download/v2.1.11/diamond-linux64.tar.gz
tar xzf diamond-linux64.tar.gz

# creating a diamond-formatted database file
./diamond makedb --in ref_database.fasta -d reference

# running a search in blastp mode
./diamond blastp -p 40 \
  --db /home2/hd374/alphafold \
  --query selected_proteins.faa \
  --top 10 \
  --max-hsps 1 \
  --max-target-seqs 1 \
  --block-size 10 \
  --very-sensitive \
  -t ./ \ 
  -o matches.tsv



