# Transcriptome-Wide On-Target & Off-Target Profiling of Therapeutic ASO (Tofersen) in Human iPSC-Derived Neurons

## Overview
Antisense oligonucleotides (ASOs) require rigorous transcriptomic profiling to confirm on-target mRNA degradation while screening for unintended sequence-dependent or hybridization-independent off-target perturbations. This reproducible RNA-seq pipeline analyzes human iPSC-derived neuron sequencing data (**NCBI GEO: GSE297948**) comparing untreated controls (n = 3) against clinical RNase H1-active *SOD1* ASO (**Tofersen**, n = 3).

## Pipeline Architecture
1. **Reference Indexing (`scripts/01_build_index.sh`):** Built a GENCODE v47 human transcriptome index (`Salmon`) and generated a version-matched transcript-to-gene mapping table (`tx2gene.csv`).
2. **Quality Control (`scripts/02_download_qc.sh`):** Streamed paired-end reads (2 x 150 bp, 2M read pairs/sample) and verified per-base Phred quality (`Q30+` across all 12 FASTQ files) via `FastQC` and `MultiQC`.
3. **Adapter Trimming & Quantification (`scripts/03_trim_and_quant.sh`):** Trimmed Illumina adapters (`Trim Galore!`) and quantified isoform-level abundance (`Salmon --validateMappings`), achieving **>90% mapping rates** across all samples (~375 bp mean fragment length).
4. **Differential Expression & Visualization (`scripts/04_deseq2_analysis.R`):** Summarized isoform counts to gene level (`tximport`) and performed negative binomial differential expression modeling (`DESeq2`).

## Key Results
* **Confirmed On-Target *SOD1* Knockdown:** Tofersen treatment significantly reduced *SOD1* mRNA abundance by **~56%** (log2FC = -1.20, padj = 5.27e-09).
* **Secondary Transcriptional Response:** Identified significant upregulation of *CNNM3* (log2FC ~ +2.5, -log10 FDR ~ 5), illustrating transcriptome-wide off-target and cellular stress-response screening.
* **Sample Separation:** Principal Component Analysis (`PCA_plot.png`) confirms clear separation between untreated controls and Tofersen-treated neurons along PC1.

### Principal Component Analysis
![PCA Plot](results/deseq2/PCA_plot.png)

### Differential Gene Expression (Tofersen vs. Control)
![Volcano Plot](results/deseq2/Volcano_plot.png)

### Top 25 Differentially Expressed Genes
![Heatmap](results/deseq2/Top_DEGs_Heatmap.png)

## Repository Structure
```text
├── data/
│   ├── samples.csv               # Experimental design metadata
│   └── srr_list.txt              # NCBI SRA run accessions
├── scripts/
│   ├── 01_build_index.sh         # GENCODE v47 Salmon index & tx2gene setup
│   ├── 02_download_qc.sh         # SRA streaming, FastQC, and MultiQC
│   ├── 03_trim_and_quant.sh      # Trim Galore! & Salmon quantification
│   └── 04_deseq2_analysis.R      # tximport, DESeq2, PCA, Volcano, and Heatmap
├── results/
│   ├── qc/multiqc_report.html    # Aggregated sequencing & mapping QC
│   └── deseq2/                   # DEG tables & high-resolution figures
└── environment.yml               # Reproducible Conda/Mamba environment
```
