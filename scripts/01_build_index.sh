#!/usr/bin/env bash
set -euo pipefail

mkdir -p reference
cd reference

curl -fL -O https://ebi.ac.uk
salmon index -t gencode.v47.transcripts.fa.gz -i human_grch38_index -p 4 --gencode

gzcat gencode.v47.transcripts.fa.gz | grep '^>' | sed 's/^>//' | awk -F'|' 'BEGIN{OFS=","; print "transcript_id,gene_name"} {print $1, $6}' > tx2gene.csv
