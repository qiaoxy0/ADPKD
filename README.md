# ADPKD Spatial Transcriptomics Analysis

This repository contains the code used for the human (Visium HD, Xenium) and mouse (Visium HD) spatial
transcriptomic analyses of autosomal dominant polycystic kidney disease (ADPKD).

## Repository structure

```
.
├── pipeline/          # Visium HD preprocessing → separate repo (visiumhd-nextflow)
├── tools/CystTool/    # Python module for histology-guided cyst analysis
├── analysis/          # analyses, run in numeric order within each folder (see each README)
│   ├── mouse/         # Visium HD: 01 integration/annotation, 02 differential abundance, 03 pseudobulk DE,
│   │                  #   04 cyst analysis, 05 snRNA-seq validation, 06 external PKD models (Miller et al.)
│   ├── human/         # Xenium: 01 QC + ResolVI/scANVI integration, 02 comparison with Dumoulin et al. atlas,
│   │                  #   03 cyst analysis and shared cyst programs;
│   │                  #   Xenium + Visium HD: 04 RCTD labels, joint embedding, cellular neighborhoods;
│   │                  #   05 fibroblast and immune subclustering, pericy
│   └── cross_species/ # mouse–human comparison of cyst-lining epithelia
```

## Preprocessing

Space Ranger processing and bin2cell cell segmentation of Visium HD data were performed with
[visiumhd-nextflow](https://github.com/qiaoxy0/visiumhd-nextflow) (v1.0.1). 

### Software

Python (≥3.10): scanpy, anndata, scvi-tools (ResolVI, scVI, scANVI), decoupler, pydeseq2, gseapy, harmonypy,
shapely, geopandas, scikit-misc, statsmodels, pySTIM.
R (≥4.3): Seurat v5, SeuratExtend, miloR, orthogene, ggplot2, dplyr.

## Data availability

| Data | Repository | Accession |
|------|------------|-----------|
| Mouse Visium HD | GEO | GSE350668 |
| Human Xenium Prime | GEO | GSE358070 |
| Human Visium HD | GEO | GSE358069 |

Published datasets reanalysed in this study:

| Data | Used in | Accession |
|------|---------|-----------|
| Mouse snRNA-seq, same *Pkd1* model and time points (Muto *et al.*, PNAS 2024) | `analysis/mouse/` | GEO GSE268494 |
| Cross-model PKD mouse scRNA-seq atlas (Miller *et al.*, JCI Insight 2026) | `analysis/mouse/06_external_validation_Miller/` | [scPKD Atlas](https://bmblx.bmi.osumc.edu/scPKD/) |
| Human kidney Xenium Prime atlas (Dumoulin *et al.*, Nature 2026) | `analysis/human/02_reference_comparison/` | [Zenodo DOI](https://doi.org/10.5281/zenodo.19868428) |
| Non-cystic human kidney Visium HD (10x Genomics) | `analysis/human/04_cellular_neighborhoods/` | [10x Genomics Dataset](https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-libraries-human-kidney-ffpe) |

