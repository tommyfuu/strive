#!/bin/bash 
echo "Served to http://localhost:8000/"
python -m http.server \
    -d docs \
    8000
