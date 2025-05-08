FROM ghcr.io/sokrypton/colabfold:1.5.5-cuda12.2.2

## install cli packages
RUN apt-get update && apt-get install -y --no-install-recommends \
    git wget vim \
    rsync \
    && rm -rf /var/lib/apt/lists/*

## setup python env 
COPY container/requirements.txt .
RUN pip install -r requirements.txt

## copy over remaining files
RUN mkdir /db
WORKDIR /app
COPY app /app
COPY example /app/example
COPY scripts /app/scripts
COPY container/setup_databases.sh /app/setup_databases.sh