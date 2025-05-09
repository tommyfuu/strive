FROM ghcr.io/sokrypton/colabfold:1.5.5-cuda12.2.2

## install cli packages
RUN apt-get update && apt-get install -y --no-install-recommends \
    git wget vim \
    rsync \
    && rm -rf /var/lib/apt/lists/*

## copy over remaining files
WORKDIR /workspace
RUN mkdir /workspace/db  /workspace/alphafold_virome /workspace/source_data /workspace/executables /workspace/pipeline_products
COPY alphafold_virome /workspace/alphafold_virome
COPY source_data /workspace/source_data
COPY container/setup_databases.sh /workspace/setup_databases.sh
## setup python env 
COPY pyproject.toml /workspace/
RUN pip install -e /workspace
## install necessary binarys
RUN wget -P /workspace/executables http://github.com/bbuchfink/diamond/releases/download/v2.0.4/diamond-linux64.tar.gz
RUN tar xzf /workspace/executables/diamond-linux64.tar.gz -C /workspace/executables
