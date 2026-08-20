FROM ghcr.io/sokrypton/colabfold:1.5.5-cuda12.2.2

## install cli packages ##
RUN apt-get update && apt-get install -y --no-install-recommends \
    git wget vim \
    rsync \
    && rm -rf /var/lib/apt/lists/*

## set up file structure ## 
WORKDIR /workspace
RUN mkdir /workspace/db  /workspace/strive /workspace/source_data /workspace/pipeline_products
COPY src/strive /workspace/strive
COPY src/container/requirements.txt /workspace/requirements.txt


## foldseek set up ## 
RUN wget -P /workspace https://mmseqs.com/foldseek/foldseek-linux-gpu.tar.gz && \
    tar xvfz /workspace/foldseek-linux-gpu.tar.gz -C /workspace/ 
ENV PATH=/workspace/foldseek/bin:$PATH

## install python packages ##
RUN pip install --no-cache-dir -r /workspace/requirements.txt 
