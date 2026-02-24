```
wget --no-check-certificate  https://mmseqs.com/foldseek/foldseek-linux-gpu.tar.gz
tar xvfz foldseek-linux-gpu.tar.gz
export PATH=$(pwd)/foldseek/bin:$PATH
<!-- foldseek --version -->
echo "check_certificate = off" > ~/.wgetrc
foldseek databases ProstT5 ./source_data/prostt5_weights tmp
```