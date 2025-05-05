# downloading the tool
wget http://github.com/bbuchfink/diamond/releases/download/v2.1.11/diamond-linux64.tar.gz
tar xzf diamond-linux64.tar.gz

# creating a diamond-formatted database file
./diamond makedb --in ref_database.fasta -d reference

# running a search in blastp mode
./diamond blastp -d reference -q queries.fasta -o matches.tsv