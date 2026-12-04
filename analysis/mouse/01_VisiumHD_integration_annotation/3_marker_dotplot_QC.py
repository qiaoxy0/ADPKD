"""
Mouse Visium HD atlas: marker dot plot, per-cell QC, and Visium HD vs snRNA-seq concordance.
"""
from pathlib import Path

import anndata
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import io
from scipy.stats import pearsonr


DATA_DIR = Path("../../../data/mouse")
HD_H5AD = DATA_DIR / "mouse_HD_all.h5ad"
SN_DIR = DATA_DIR / "snRNA"                 
FIG_DIR = Path("figures")
FIG_DIR.mkdir(exist_ok=True)

SAMPLE_MAP = {
    "70_P130": "P130_rep2",
    "200_P130": "P130_rep3",
    "100_P130": "P130_rep1",
    "10_P100": "P100_rep1",
    "40_P100": "P100_rep3",
    "4_P100": "P100_rep2",
    "1_P66": "P66_rep2",
    "20_P66": "P66_rep3",
    "400_P66": "P66_rep1",
    "700_Control": "Cont_rep2",
    "20_Control": "Cont_rep1",
}
REPLICATE_ORDER = ["Cont_rep1", "Cont_rep2",
                   "P66_rep1", "P66_rep2", "P66_rep3",
                   "P100_rep1", "P100_rep2", "P100_rep3",
                   "P130_rep1", "P130_rep2", "P130_rep3"]

adata = sc.read_h5ad(HD_H5AD)

# ---------------------------------------------------------------------------
# 1. Fig. 1c — marker gene dot plot
# ---------------------------------------------------------------------------
genes = ['Nphs2', 'Podxl', 'Ehd3', 'Epas1',
         'Slc34a1', 'Cyp4b1', 'Napsa', 'Acsm3',
         'Havcr1', 'Vcam1', 'C3',
         'Akap12', 'Stc2', 'Serpina10',
         'Clu', 'Lcn2', 'Mt2', 'Krt7', 'Tacstd2', 'Timp1', 'Slc14a2', 'Angpt2',
         'Nccrp1', 'Slc12a1', 'Slc12a3', 'Pvalb', 'Atp6v1g3', 'Slc4a9', 'Aqp2', 'Egfl7', 'Ptprb', 'Pecam1',
         'Acta2', 'Myh11', 'Ren1', 'Akr1b7', 'Col1a1', 'Dcn', 'Fn1', 'Tnc', 'Spon1', 'Lyz2', 'Ptprc', 'Jchain', 'Ighm',
         'Krt19', 'Sprr1a']

hvg = adata[:, genes].copy()
hvg.layers["scaled"] = sc.pp.scale(hvg, max_value=10, copy=True).X

with plt.rc_context({"figure.dpi": 300}):
    dp = sc.pl.dotplot(hvg, genes, 'cell_type', cmap='RdBu_r', figsize=(12, 4), show=False, return_fig=True,
                       layer='scaled', vmax=1.5, vmin=-1.5, dendrogram=False)
    dp.legend(colorbar_title='Scaled expression', size_title="Percent expr.")
    dp.savefig(FIG_DIR / "CellType_Dotplot.pdf", transparent=True, bbox_inches="tight")
    plt.close("all")

# ---------------------------------------------------------------------------
# 2. Fig. S1b,c — genes and counts per cell, by replicate and by cell type
# ---------------------------------------------------------------------------
adata.obs['replicate'] = adata.obs['sample'].map(SAMPLE_MAP).astype('category')
adata.obs['replicate'] = adata.obs['replicate'].cat.reorder_categories(REPLICATE_ORDER)

with plt.rc_context({"figure.figsize": (4, 3), "figure.dpi": 300, "savefig.dpi": 300}):
    ax = sc.pl.violin(adata, ['n_genes_by_counts', 'total_counts'], jitter=False, rotation=90,
                      groupby="replicate", show=False)
    ax[0].set_ylabel("Genes per cell")
    ax[1].set_ylabel("Counts per cell")
    plt.savefig(FIG_DIR / "QC.pdf", transparent=True, bbox_inches='tight')
    plt.close("all")

with plt.rc_context({"figure.figsize": (8, 3), "figure.dpi": 300, "savefig.dpi": 300}):
    ax = sc.pl.violin(adata, ['n_genes_by_counts', 'total_counts'], jitter=False, rotation=90,
                      groupby="cell_type", show=False)
    ax[0].set_ylabel("Genes per cell")
    ax[1].set_ylabel("Counts per cell")
    plt.savefig(FIG_DIR / "QC2.png", transparent=True, bbox_inches='tight')
    plt.close("all")

# ---------------------------------------------------------------------------
# 3. Fig. S1d — pseudobulk CPM, Visium HD vs snRNA-seq, per disease stage
# ---------------------------------------------------------------------------
def pseudobulk_cpm(X, groups, var_names, sep):
    """Sum counts per group, convert to CPM; index = (condition, replicate)."""
    rows = []
    for g in groups.unique():
        mask = (groups == g).values
        summed = np.asarray(X[mask].sum(axis=0)).ravel()
        cpm = summed / summed.sum() * 1e6 if summed.sum() > 0 else summed
        rows.append(pd.Series(cpm, index=var_names, name=g))
    out = pd.DataFrame(rows)
    out.index = pd.MultiIndex.from_tuples([tuple(x.split(sep)) for x in out.index],
                                          names=('condition', 'replicate'))
    return out

hd = pseudobulk_cpm(adata.raw.X, adata.obs['replicate'].astype(str), adata.var_names, sep="_")
hd_cpm = hd.groupby(level="condition").mean()         
# snRNA-seq
counts = io.mmread(SN_DIR / "sc_counts.mtx").T.tocsr()
meta = pd.read_csv(SN_DIR / "sc_metadata.csv", index_col=0)
sc_adata = anndata.AnnData(X=counts, obs=meta)
sc_adata.obs_names = pd.read_csv(SN_DIR / "sc_obsnames.csv", header=None)[0].values
sc_adata.var_names = pd.read_csv(SN_DIR / "sc_varnames.csv", header=None)[0].values

sn_groups = sc_adata.obs[['disease_state', 'sample_class']].astype(str).agg("__".join, axis=1)
sn = pseudobulk_cpm(sc_adata.X, sn_groups, sc_adata.var_names, sep="__")
sc_cpm = sn.groupby(level="condition").mean()

sc_cpm.index = ['P100', 'P130', 'P66', 'Cont']

shared_genes = np.intersect1d(hd_cpm.columns, sc_cpm.columns)
all_df = hd_cpm[shared_genes]
sc_df = sc_cpm[shared_genes]

for g in sc_cpm.index.unique():
    x = all_df.loc[g].values
    y = sc_df.loc[g].values
    mask = (x > 1) | (y > 1)
    x_log = np.log10(x[mask] + 1)
    y_log = np.log10(y[mask] + 1)

    r_p, _ = pearsonr(x_log, y_log)
    print(f"{g}: Pearson r = {r_p:.2f}")        # manuscript: Pearson r 0.70–0.82

    fig, ax = plt.subplots(figsize=(5, 4), dpi=150)
    hb = ax.hexbin(x_log, y_log, gridsize=30, mincnt=1, cmap="viridis")
    cb = fig.colorbar(hb, ax=ax)
    cb.set_label("Density")
    ax.set_xlabel("Visium HD")
    ax.set_ylabel("snRNA-seq")
    ax.set_title(f"{g}: Pearson r={r_p:.2f}", fontsize=14)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    lim = [min(x_log.min(), y_log.min()), max(x_log.max(), y_log.max())]
    ax.plot(lim, lim, "--", color="white", linewidth=1)
    plt.savefig(FIG_DIR / f'{g}_sn_HD_corrlation.pdf', dpi=300, transparent=True, bbox_inches='tight')
    plt.close(fig)
