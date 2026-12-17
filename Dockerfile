FROM python:3.13-slim

# procps: `ps`, used by Nextflow to collect task metrics
RUN apt-get update && apt-get install -y --no-install-recommends procps && rm -rf /var/lib/apt/lists/*

WORKDIR /smurf

COPY requirements.txt .
RUN pip install --no-cache-dir --upgrade pip && pip install --no-cache-dir -r requirements.txt
COPY . .

# No ENTRYPOINT: Nextflow with Docker (Google Batch) starts the container with its own command, which Docker would
# append to an entrypoint (SMuRF then saw "/bin/bash ..." as its arguments and stopped with exit 2). Run as
#   docker run <image> python /smurf/SMuRF.py -i ... -b ...
