#!/usr/bin/env bash
set -euo pipefail

mkdir -p data/raw results/qc

while read -r SRR; do
  if [[ -f "data/raw/${SRR}_1.fastq.gz" && -f "data/raw/${SRR}_2.fastq.gz" ]]; then
    echo "Skipping $SRR (already downloaded)..."
  else
    echo "Downloading 2M paired-end reads for $SRR..."
    fastq-dump -X 2000000 --split-files --gzip "$SRR" -O data/raw
  fi
done < data/srr_list.txt

echo "Running FastQC on all raw paired-end FASTQ files..."
fastqc data/raw/*.fastq.gz --outdir results/qc -t 4

echo "Aggregating QC reports with MultiQC..."
multiqc results/qc -o results/qc --force
