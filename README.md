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
| Mouse snRNA-seq, same *Pkd1* model and time points (Muto *et al.*, PNAS 2024) | `analysis/mouse/` 01, 03, 05 | GEO GSE268494 |
| Cross-model PKD mouse scRNA-seq atlas (Miller *et al.*, JCI Insight 2026) | `analysis/mouse/06_external_validation_Miller/` | [scPKD Atlas](https://bmblx.bmi.osumc.edu/scPKD/) |
| Human kidney Xenium Prime atlas (Dumoulin *et al.*, Nature 2026) | `analysis/human/02_reference_comparison/` | [Zenodo DOI](https://doi.org/10.5281/zenodo.19868428) |
| Non-cystic human kidney Visium HD (10x Genomics) | `analysis/human/04_cellular_neighborhoods/` | [10x Genomics Dataset](https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-libraries-human-kidney-ffpe) |

## Figure-to-script map

| Figure | Panel(s) | Script / notebook |
|--------|----------|----------|
| Fig. 1 | b | `analysis/mouse/01_VisiumHD_integration_annotation/1_build_h5ad_and_plots.ipynb` |
| | c | `analysis/mouse/01_VisiumHD_integration_annotation/3_marker_dotplot_QC.py` |
| | d | `analysis/mouse/02_differential_abundance/0_differential_abundance_miloR.ipynb` |
| | e, f | `analysis/mouse/03_pseudobulk_DE/0_pseudobulk_DE.ipynb` |
| | g–i | TBD |
| Fig. 2 | c, g | `analysis/mouse/04_cyst_analysis/1_cyst_clustering.ipynb` |
| | h | `analysis/mouse/04_cyst_analysis/2_pathway_analysis.ipynb` |
| Fig. 3 | a, d | `analysis/human/01_xenium_integration/2_atlas_plots.py` |
| | b | TBD |
| | e | `analysis/human/02_reference_comparison/2_composition_boxplots.R` |
| Fig. 4 | a, c | `analysis/human/03_cyst_analysis/1_cyst_clustering.py` |
| | d | `analysis/human/03_cyst_analysis/2_cyst_morphology.R` |
| Fig. 5 | a, b | `analysis/human/03_cyst_analysis/3_shared_cyst_programs.py` |
| | d, f | `analysis/cross_species/0_human_mouse_convergence.R` |
| Fig. 6 | b–d | `analysis/human/04_cellular_neighborhoods/2_cellular_neighborhoods.py` |
| | e, g, i | `analysis/human/04_cellular_neighborhoods/3_cn_pathway_tf.py` |
| Fig. 7 | a, b, e, f | `analysis/human/05_subclustering/0_fib_immune_subclustering.py` |
| | c, g | `analysis/human/05_subclustering/1_pericyst_niche.py` |
| Fig. S1 | a | `analysis/mouse/01_VisiumHD_integration_annotation/4_segmentation_overlay.py` |
| | b–d | `analysis/mouse/01_VisiumHD_integration_annotation/3_marker_dotplot_QC.py` |
| | e | `analysis/mouse/01_VisiumHD_integration_annotation/1_build_h5ad_and_plots.ipynb` |
| Fig. S2 | | `analysis/mouse/05_snRNA_validation/0_snRNA_reannotation.ipynb`, `analysis/mouse/01_VisiumHD_integration_annotation/2_label_transfer_snRNA.ipynb` |
| Fig. S3 | a | `analysis/mouse/02_differential_abundance/1_celltype_proportion.R` |
| | b | `analysis/mouse/03_pseudobulk_DE/0_pseudobulk_DE.ipynb` |
| | c, d | TBD |
| Fig. S5 | | `analysis/mouse/04_cyst_analysis/0_cyst_extraction.ipynb` |
| Fig. S7 | a–c | `analysis/mouse/06_external_validation_Miller/0_Miller_reanalysis.ipynb` |
| | d–f | `analysis/mouse/06_external_validation_Miller/1_Miller_label_transfer.ipynb` |
| Fig. S8 | a–c | `analysis/human/01_xenium_integration/2_atlas_plots.py` |
| Fig. S10 | a | `analysis/human/02_reference_comparison/1_composition_vs_reference.py` |
| | b | `analysis/human/02_reference_comparison/0_integration_Dumoulin2026.py` |
| | c | `analysis/human/02_reference_comparison/2_composition_boxplots.R` |
| Fig. S11 | b, c | `analysis/human/03_cyst_analysis/0_cyst_extraction.py` |
| | d | `analysis/human/03_cyst_analysis/2_cyst_morphology.R` |
| Fig. S12 | a–d | `analysis/human/04_cellular_neighborhoods/2_cellular_neighborhoods.py` (Visium HD labels from `0_rctd_xenium_reference.R`, joint embedding from `1_xenium_visiumhd_scanvi.py`) |
| Fig. S13 | a–d | `analysis/human/04_cellular_neighborhoods/2_cellular_neighborhoods.py` |
| Fig. S14 | a, b | `analysis/human/05_subclustering/1_pericyst_niche.py` |
| Supplementary Tables 9, 10 | | `analysis/human/04_cellular_neighborhoods/3_cn_pathway_tf.py` |

