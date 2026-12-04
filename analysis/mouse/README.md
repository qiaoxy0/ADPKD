| Folder | Script | Description |
|---|---|---|
| `01_VisiumHD_integration_annotation` | [0_integration_annotation.ipynb](01_VisiumHD_integration_annotation/0_integration_annotation.ipynb) | Integrates mouse Visium HD samples with Seurat and annotates cell types. |
| `01_VisiumHD_integration_annotation` | [1_build_h5ad_and_plots.ipynb](01_VisiumHD_integration_annotation/1_build_h5ad_and_plots.ipynb) | Combines per-sample AnnData objects with Seurat annotations and embeddings, and generates spatial plots. |
| `01_VisiumHD_integration_annotation` | [2_label_transfer_snRNA.ipynb](01_VisiumHD_integration_annotation/2_label_transfer_snRNA.ipynb) | Transfers paired snRNA-seq labels to Visium HD cells and assesses annotation agreement. |
| `01_VisiumHD_integration_annotation` | [3_marker_dotplot_QC.py](01_VisiumHD_integration_annotation/3_marker_dotplot_QC.py) | Plots cell-type markers and per-cell QC metrics, and compares Visium HD with snRNA-seq expression at each disease stage. |
| `01_VisiumHD_integration_annotation` | [4_segmentation_overlay.py](01_VisiumHD_integration_annotation/4_segmentation_overlay.py) | Overlays nuclear segmentation boundaries on the H&E image of each section. |
| `02_differential_abundance` | [0_differential_abundance_miloR.ipynb](02_differential_abundance/0_differential_abundance_miloR.ipynb) | Tests differential abundance of cell neighborhoods between P130 and control kidneys using miloR. |
| `02_differential_abundance` | [1_celltype_proportion.R](02_differential_abundance/1_celltype_proportion.R) | Plots the cell-type composition of each section by disease stage. |
| `03_pseudobulk_DE` | [0_pseudobulk_DE.ipynb](03_pseudobulk_DE/0_pseudobulk_DE.ipynb) | Aggregates counts by sample and cell type, performs pseudobulk differential expression, and plots results. |
| `04_cyst_analysis` | [0_cyst_extraction.ipynb](04_cyst_analysis/0_cyst_extraction.ipynb) | Uses histology annotations to select cells within 20 µm of cyst boundaries. |
| `04_cyst_analysis` | [1_cyst_clustering.ipynb](04_cyst_analysis/1_cyst_clustering.ipynb) | Subclusters cyst-associated epithelial cells and compares gene expression between Cyst1 and Cyst2. |
| `04_cyst_analysis` | [2_pathway_analysis.ipynb](04_cyst_analysis/2_pathway_analysis.ipynb) | Tests Hallmark pathway enrichment among genes enriched in each mouse cyst population. |
| `05_snRNA_validation` | [0_snRNA_reannotation.ipynb](05_snRNA_validation/0_snRNA_reannotation.ipynb) | Reannotates epithelial states in paired snRNA-seq data and compares them with spatial cyst populations. |
| `06_external_validation_Miller` | [0_Miller_reanalysis.ipynb](06_external_validation_Miller/0_Miller_reanalysis.ipynb) | Reanalyzes epithelial cells in the independent cross-model PKD atlas from Miller et al. |
| `06_external_validation_Miller` | [1_Miller_label_transfer.ipynb](06_external_validation_Miller/1_Miller_label_transfer.ipynb) | Transfers external atlas labels to spatial cyst epithelium and compares shared marker signatures. |
