FROM python:3.13-slim

# procps: `ps`, used by Nextflow to collect task metrics
RUN apt-get update && apt-get install -y --no-install-recommends procps && rm -rf /var/lib/apt/lists/*

WORKDIR /smurf

COPY requirements.txt .
RUN pip install --no-cache-dir --upgrade pip && pip install --no-cache-dir -r requirements.txt
COPY . .

ENTRYPOINT [ "python", "SMuRF.py"]
