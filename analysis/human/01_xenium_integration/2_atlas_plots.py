"""
Human Xenium atlas: annotated scANVI UMAP, UMAP by donor, per-donor composition and QC.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc


XENIUM_H5AD = Path("../../../data/human/Human_Xenium_integrated.h5ad")   
FIG_DIR = Path("figures")
FIG_DIR.mkdir(exist_ok=True)

adata = sc.read_h5ad(XENIUM_H5AD)
color_map = dict(zip(adata.obs['celltype_level1'].cat.categories, adata.uns['celltype_level1_colors']))

# ---------------------------------------------------------------------------
# 1. Fig. 3a — scANVI UMAP coloured by cell type
# ---------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(8, 8), dpi=300)
sc.pl.embedding(adata, color='celltype_level1', basis='scanvi_umap', ax=ax, legend_loc=None,
                size=0.5, add_outline=False, frameon=False, legend_fontsize='large',
                legend_fontweight='bold', show=False)
plt.tight_layout()
plt.savefig(FIG_DIR / 'xenium_scanvi_umap2.png', dpi=300)
plt.close(fig)

# ---------------------------------------------------------------------------
# 2. Fig. S8b — scANVI UMAP coloured by donor
# ---------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(10, 8), dpi=300)
sc.pl.embedding(adata, color='replicate', basis='scanvi_umap', ax=ax,
                size=0.5, add_outline=False, frameon=False, legend_fontsize='large',
                legend_fontweight='bold', show=False)
plt.tight_layout()
plt.savefig(FIG_DIR / 'xenium_scanvi_umap_sample.png', dpi=300)
plt.close(fig)

# ---------------------------------------------------------------------------
# 3. Fig. 3d, S8c — cell type composition per donor
# ---------------------------------------------------------------------------
props = pd.crosstab(adata.obs['replicate'], adata.obs['celltype_level1'])
props = props.div(props.sum(axis=1), axis=0)

fig, ax = plt.subplots(figsize=(6, 3))
props.plot.barh(stacked=True, ax=ax, width=0.75, legend=False,
                color=[color_map[c] for c in props.columns], edgecolor='none')
ax.set_xlabel('Mean proportion')
ax.set_ylabel('')
ax.yaxis.tick_right()
ax.yaxis.set_label_position("right")
ax.tick_params(axis='y', left=False, right=True)
plt.tight_layout()
plt.savefig(FIG_DIR / 'celltype_proportions_stacked2.pdf', bbox_inches='tight')
plt.close(fig)

# ---------------------------------------------------------------------------
# 4. Fig. S8a — transcripts and genes per cell, by donor
# ---------------------------------------------------------------------------

sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=None, use_raw=True, inplace=True)

fig, axes = plt.subplots(1, 2, figsize=(8, 3.5))
for ax, m, t in zip(axes, ["total_counts", "n_genes_by_counts"], ["Total transcripts", "Genes detected"]):
    sc.pl.violin(adata, keys=m, groupby="replicate", ax=ax, show=False,
                 rotation=90, stripplot=False, inner="box")
    ax.set_title(t)
    ax.set_ylabel("")
plt.tight_layout()
fig.savefig(FIG_DIR / 'QC_Xenium.pdf', dpi=300, bbox_inches="tight", format='pdf')
plt.close(fig)

for m in ["total_counts", "n_genes_by_counts"]:
    per_donor = adata.obs.groupby('replicate', observed=True)[m].mean()
    print(f"{m}: {np.mean(per_donor):.0f} ± {np.std(per_donor):.0f}")   
