#!/usr/bin/env bash
set -euo pipefail

mkdir -p data/trimmed results/quants

while read -r SRR; do
  echo "=========================================="
  echo "Trimming adapters for paired-end sample: $SRR"
  echo "=========================================="
  trim_galore --paired --quality 20 --cores 2 \
    -o data/trimmed \
    "data/raw/${SRR}_1.fastq.gz" "data/raw/${SRR}_2.fastq.gz"

  echo "Quantifying transcript abundance with Salmon for: $SRR"
  salmon quant -i reference/human_grch38_index \
    -l A \
    -1 "data/trimmed/${SRR}_1_val_1.fq.gz" \
    -2 "data/trimmed/${SRR}_2_val_2.fq.gz" \
    -p 4 \
    --validateMappings \
    -o "results/quants/${SRR}_quant"
done < data/srr_list.txt

echo "Updating MultiQC report to include trimming and Salmon mapping metrics..."
multiqc results/qc data/trimmed results/quants -o results/qc --force
