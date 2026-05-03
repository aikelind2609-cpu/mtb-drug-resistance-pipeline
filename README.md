# M. tuberculosis Drug Resistance Pipeline

An automated Snakemake pipeline integrating DESeq2, WGCNA, and dN/dS analysis
to identify evolutionarily constrained co-expressed gene modules in
*Mycobacterium tuberculosis* drug resistance.

## Pipeline overview
DESeq2 → WGCNA → dN/dS → KEGG enrichment → HTML report

## Dataset
GSE107831 — M. tuberculosis H37Rv, drug-treated vs control, 18 samples

## Requirements
- Snakemake >= 8.0
- conda/mamba

## Usage
```bash
snakemake --use-conda --cores 16
```

## Results
- 1,900 differentially expressed genes
- 956 hub genes from co-expression network
- 26 triple-filtered candidates (DEG + hub + positive selection)
- Top candidate: Rv0593 (dN/dS = 24.46)
