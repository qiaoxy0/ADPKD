| Folder | Script | Description |
|---|---|---|
| `01_xenium_integration` | [0_qc_filter.py](01_xenium_integration/0_qc_filter.py) | Reads the Xenium Prime runs, splits the slide shared by two donors, removes excluded regions and filters low-quality cells. |
| `01_xenium_integration` | [1_resolvi_scanvi_integration.py](01_xenium_integration/1_resolvi_scanvi_integration.py) | Integrates the six donors with ResolVI, clusters and annotates cell types, and refines the embedding with scANVI. |
| `01_xenium_integration` | [2_atlas_plots.py](01_xenium_integration/2_atlas_plots.py) | Plots the annotated atlas UMAPs, cell-type composition per donor and per-donor QC metrics. |
| `02_reference_comparison` | [0_integration_Dumoulin2026.py](02_reference_comparison/0_integration_Dumoulin2026.py) | Integrates ADPKD Xenium data with the Dumoulin et al. kidney Xenium atlas on shared genes (scVI) and transfers reference labels (scANVI). |
| `02_reference_comparison` | [1_composition_vs_reference.py](02_reference_comparison/1_composition_vs_reference.py) | Embeds and re-annotates the integrated object and exports per-sample cell-type composition of ADPKD and control kidneys. |
| `02_reference_comparison` | [2_composition_boxplots.R](02_reference_comparison/2_composition_boxplots.R) | Compares per-sample cell-type proportions between ADPKD and control kidneys. |
| `03_cyst_analysis` | [0_cyst_extraction.ipynb](03_cyst_analysis/0_cyst_extraction.ipynb) | Uses histology annotations to select cells within 10 µm of cyst boundaries and builds cyst-level pseudobulk profiles. |
| `03_cyst_analysis` | [1_cyst_clustering.ipynb](03_cyst_analysis/1_cyst_clustering.ipynb) | Subclusters cyst-lining epithelial (CLE) cells, annotates CLE subtypes and exports per-cell morphology. |
| `03_cyst_analysis` | [2_cyst_morphology.ipynb](03_cyst_analysis/2_cyst_morphology.ipynb) | Compares cell and nuclear morphology across CLE subtypes. |
| `03_cyst_analysis` | [3_Cyst_markers_shared.ipynb](03_cyst_analysis/3_Cyst_markers_shared.ipynb) | Finds markers of each CLE lineage against all other cells and identifies genes shared by all four lineages. |
| `04_cellular_neighborhoods` | [0_VisiumHD_integration.R](04_cellular_neighborhoods/0_VisiumHD_integration.R) | Integration of human Visium HD ADPKD samples and one control sample from 10X Genomics. |
| `04_cellular_neighborhoods` | [1_xenium2visiumHD_RCTD.R](04_cellular_neighborhoods/1_xenium2visiumHD_RCTD.R) | Assigns cell types to human Visium HD cells by RCTD deconvolution with the Xenium atlas as reference. |
| `04_cellular_neighborhoods` | [2_human_Xenium_visium_integration.ipynb](04_cellular_neighborhoods/2_human_Xenium_visium_integration.ipynb) | Builds a joint scVI/scANVI embedding of Xenium and Visium HD cells on the shared genes. |
| `04_cellular_neighborhoods` | [3_xenium_visium_CN.ipynb](04_cellular_neighborhoods/3_xenium_visium_CN.ipynb) | Defines cellular neighborhoods across Xenium and Visium HD sections and compares them between platforms and between ADPKD and control. |
| `04_cellular_neighborhoods` | [4_cn_pathway_tf.py](04_cellular_neighborhoods/4_cn_pathway_tf.py) | Infers Hallmark pathway and transcription factor activity in each neighborhood and builds core TF–target networks. |
| `05_pericyst_niche` | [0_subclustering_integration.ipynb](05_pericyst_niche/0_subclustering_integration.ipynb) | Example of subclustering fibroblasts with ResolVI and annotates fibroblast subtypes and immune states. |
| `05_pericyst_niche` | [1_pericyst_niche.py](05_pericyst_niche/1_pericyst_niche.py) | Compares fibroblast subtypes and immune states near and far from each annotated cyst by cyst lineage. |
