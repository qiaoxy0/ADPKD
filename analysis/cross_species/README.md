| Script | Description |
|---|---|
| [0_human_mouse_convergence.R](0_human_mouse_convergence.R) | Maps mouse markers to one-to-one human orthologs and compares log2 fold changes of the PT-associated (mouse Cyst1 vs human CCN2+ CLE) and CD-associated (mouse Cyst2 vs human LCN2+ CLE) cyst-lining states. |

## Inputs

Read from `data/cross_species/`:

| File | Content |
|---|---|
| `markers_visiumhd_mouse.csv` | Markers on the mouse Visium HD atlas, by `cell_type`; each cell type vs all other cells. |
| `human_xenium_markers.csv` | Markers on the human Xenium atlas, by `celltype_level1`; each cell type vs all other cells. |

Orthologs are mapped with orthogene through the g:Profiler web service.