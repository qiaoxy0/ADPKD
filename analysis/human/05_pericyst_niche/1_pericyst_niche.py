"""
Fibroblast subtypes and immune states around cysts of each lineage .
"""
from pathlib import Path

import geopandas as gpd
import h5py
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import shapely
from anndata.io import read_elem

DATA_DIR = Path("../../../data/human")
XENIUM_DIR = DATA_DIR / "xenium"
CYST_DIR = Path("../03_cyst_analysis/result_data")
RESULT_DIR = Path("result_data"); FIG_DIR = Path("figures")
RESULT_DIR.mkdir(exist_ok=True); FIG_DIR.mkdir(exist_ok=True)

# 25N021 and 25N005 share one Xenium slide and PAS image
SECTIONS = {"24N021": ["24N021"], "25N014": ["25N014"], "25N021_25N005": ["25N021", "25N005"]}
DONORS = {"24N021": "ADPKD1", "25N014": "ADPKD2", "25N005": "ADPKD3", "25N021": "ADPKD5"}
PAS_UM_PER_PX, XENIUM_UM_PER_PX = 0.2748, 0.2125
MAX_DIST, NEAR, FAR = 200, (0, 50), (150, 200)
MIN_CELLS, PSEUDOCOUNT = 20, 0.5

CLE = ["CCN2+ CLE", "LCN2+ CLE"]
LINEAGE = {"Cyst-PT-CCN2": "Cyst-PT", "Cyst-dedif": "Cyst-Dedif", "Cyst-TAL": "Cyst-TAL", "Cyst-DCT": "Cyst-DCT-CNT",
           "Cyst-CNT": "Cyst-DCT-CNT", "Cyst-PC": "Cyst-CD", "Cyst-IC": "Cyst-CD", "Cyst-PC-LCN2": "Cyst-CD"}
LINEAGE_COLORS = {"Cyst-PT": "#6250d6", "Cyst-Dedif": "#9085e9", "Cyst-TAL": "#008300", "Cyst-DCT-CNT": "#1baf7a",
                  "Cyst-CD": "#e34948"}
LINEAGES = list(LINEAGE_COLORS)
FIB_STATES = ["CNN1+ FIB", "AEBP1+ FIB", "VCAN+ FIB", "CCN1+ FIB", "PI16+ FIB"]
IMMUNE_STATES = ["Macrophage", "Mono/Neut", "NK", "pDC", "Cycling", "cDC2", "Mast", "CD8+ Trm", "Plasma",
                 "cDC1/mregDC", "CD8+ Tmem", "B", "CD4+ Treg", "CD4+ Tmem"]          # Fig. 7g row order
IMMUNE_CMAP = mpl.colors.LinearSegmentedColormap.from_list(
    "immune", ["#43861e", "#cae9a5", "#ffffff", "#fdc171", "#b20d26", "#710220"], N=256)
BAR_STYLE = {"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"], "font.size": 7,
             "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "axes.linewidth": 0.6,
             "xtick.major.width": 0.6, "axes.spines.top": False, "axes.spines.right": False,
             "axes.spines.left": False, "pdf.fonttype": 42}


def read_obs(path):
    with h5py.File(path, "r") as f:
        return read_elem(f["obs"])


def read_states(path):
    """celltype_level2 of each cell and {state: color} in the category order of the subclustering."""
    with h5py.File(path, "r") as f:
        state = read_elem(f["obs"])["celltype_level2"]
        colors = dict(zip(state.cat.categories, read_elem(f["uns/celltype_level2_colors"])))
    return state.astype(str), colors


# ---- Cyst lineage: most frequent lining identity of each cyst ----
lining = read_obs(CYST_DIR / "Human_ADPKD_cyst.h5ad")[["sample_id", "Cyst_celltype"]].astype(str)
cyst_cells = pd.read_csv(CYST_DIR / "cyst_cells_r10.csv").drop_duplicates("cell_id").set_index("cell_id")
lining["cyst_id"] = cyst_cells.cyst_id.reindex(lining.index)
cysts = lining.groupby("cyst_id").agg(
    lineage=("Cyst_celltype", lambda s: LINEAGE[s.value_counts().index[0]]),
    donor=("sample_id", lambda s: DONORS[s.value_counts().index[0]]))

# ---- Distance of every cell to its nearest cyst contour (PAS frame) ----
atlas = read_obs(DATA_DIR / "Human_Xenium.h5ad")
niche = []
for section, samples in SECTIONS.items():
    obs = atlas[atlas.sample_id.isin(samples)]
    M = pd.read_csv(XENIUM_DIR / "PAS" / "alignment" / f"{section}_matrix.csv", header=None).to_numpy(float)
    xy = obs[["x_centroid", "y_centroid"]].to_numpy(float) / XENIUM_UM_PER_PX
    points = shapely.points((np.c_[xy, np.ones(len(xy))] @ np.linalg.inv(M).T)[:, :2])
    contours = gpd.read_file(XENIUM_DIR / "Cystannotations" / section / f"{section}.geojson").dropna(subset=["geometry"])
    geoms = np.array([g if g.is_valid else g.buffer(0) for g in contours.geometry], dtype=object)
    (i_cell, i_cyst), dist = shapely.STRtree(geoms).query_nearest(
        points, max_distance=MAX_DIST / PAS_UM_PER_PX, return_distance=True, all_matches=False)
    niche.append(pd.DataFrame({
        "obs_name": obs.index[i_cell],
        "cyst_id": (section + "_cyst_" + contours["name"].astype(str)).to_numpy()[i_cyst],
        "distance_um": dist * PAS_UM_PER_PX,
        "celltype": obs.celltype_level1.astype(str).to_numpy()[i_cell]}))
niche = pd.concat(niche, ignore_index=True)
niche = niche[(niche.distance_um <= MAX_DIST) & ~niche.celltype.isin(CLE) & ~niche.obs_name.isin(lining.index)
              & niche.cyst_id.isin(cysts.index)]


def zone_counts(states, order):
    """Cells of each state per cyst in the near and far zones (cyst x state)."""
    d = niche.assign(state=niche.obs_name.map(states))
    return [d[d.distance_um.between(*zone)].groupby(["cyst_id", "state"]).size().unstack(fill_value=0)
            .reindex(columns=pd.Index(order, name="state"), fill_value=0) for zone in (NEAR, FAR)]


def near_far_enrichment(near, far, name):
    ids = near.index.intersection(far.index)
    near, far = near.loc[ids], far.loc[ids]
    keep = (near.sum(1) >= MIN_CELLS) & (far.sum(1) >= MIN_CELLS)
    near, far = near[keep], far[keep]
    log2_frac = lambda c: np.log2((c + PSEUDOCOUNT).div(c.sum(1) + 2 * PSEUDOCOUNT, axis=0))

    per_cyst = pd.concat({"n_near": near.stack(), "n_far": far.stack(),
                          "log2_near_far": (log2_frac(near) - log2_frac(far)).stack()}, axis=1).reset_index()
    per_cyst.insert(3, "N_near", per_cyst.cyst_id.map(near.sum(1)))
    per_cyst.insert(5, "N_far", per_cyst.cyst_id.map(far.sum(1)))
    per_cyst = per_cyst.join(cysts, on="cyst_id")

    def summarise(v):
        donor_mean = v.groupby("donor").log2_near_far.mean()
        mean = v.log2_near_far.mean()
        return pd.Series({"n_cysts": len(v), "n_donors": len(donor_mean), "mean": mean,
                          "donors_same_sign": int((np.sign(donor_mean) == np.sign(mean)).sum())})

    summary = (per_cyst.groupby(["lineage", "state"])[["donor", "log2_near_far"]].apply(summarise).reset_index()
               .astype({"n_cysts": int, "n_donors": int, "donors_same_sign": int}))
    per_cyst.to_csv(RESULT_DIR / f"{name}_near_far_per_cyst.csv", index=False)
    summary.to_csv(RESULT_DIR / f"{name}_near_far_summary.csv", index=False)
    return summary


def composition(near, name):
    near = near[near.sum(1) >= MIN_CELLS]
    pct = near.div(near.sum(1), axis=0).mul(100).join(cysts.lineage)
    comp = pct.groupby("lineage").mean().reindex(LINEAGES)
    comp.insert(0, "n_cysts", pct.groupby("lineage").size())
    comp.to_csv(RESULT_DIR / f"{name}_composition_50um.csv")
    return comp


def heatmap(summary, index, columns, rows, cols, cmap, vmax, ticks, shrink, figsize, name):
    mat = summary.pivot(index=index, columns=columns, values="mean").reindex(index=rows, columns=cols)
    fig, ax = plt.subplots(figsize=figsize)
    sns.heatmap(mat, ax=ax, cmap=cmap, center=0, vmin=-2, vmax=vmax, linewidths=1, linecolor="white",
                annot=mat.round(2).values, fmt=".2f", annot_kws=dict(size=8),
                cbar_kws=dict(label="log2 enrichment\n0-50 vs 150-200 um", shrink=shrink))
    cbar = ax.collections[0].colorbar
    cbar.set_ticks(ticks)
    cbar.ax.yaxis.label.set_size(10)
    cbar.ax.tick_params(labelsize=8)
    ax.set_yticklabels(rows, rotation=0, fontsize=12)
    ax.set_xticklabels(cols, rotation=90, fontsize=12)
    for t in ax.get_xticklabels() + ax.get_yticklabels():
        t.set_color(LINEAGE_COLORS.get(t.get_text(), "black"))
    ax.set(xlabel="", ylabel="")
    fig.savefig(FIG_DIR / f"{name}.pdf", bbox_inches="tight", transparent=True)
    plt.close(fig)


def composition_bars(comp, colors, xlabel, figsize, name):
    """Stacked bars, one per lineage; segments >= 6% are labelled."""
    with mpl.rc_context(BAR_STYLE):
        fig = plt.figure(figsize=figsize)
        ax = fig.add_axes([0.30, 0.42, 0.66, 0.46])
        y, left = np.arange(len(comp))[::-1], np.zeros(len(comp))
        for s, color in colors.items():
            w = comp[s].to_numpy()
            ax.barh(y, w, left=left, height=0.72, color=color, edgecolor="white", linewidth=0.5, label=s)
            ink = "white" if np.dot(mpl.colors.to_rgb(color), [0.299, 0.587, 0.114]) < 0.55 else "#0b0b0b"
            for yi, x0, wi in zip(y, left, w):
                if wi >= 6:
                    ax.text(x0 + wi / 2, yi, f"{wi:.0f}", ha="center", va="center", fontsize=5.5, color=ink)
            left += w
        ax.barh(y, left, height=0.72, color="none", edgecolor="#b7b6ae", linewidth=0.4)
        ax.set_yticks(y, [f"{lin} (n={n})" for lin, n in zip(comp.index, comp.n_cysts)])
        for t in ax.get_yticklabels():
            t.set_color(LINEAGE_COLORS[t.get_text().split(" ")[0]])
        ax.set(xlim=(0, 100), xticks=[0, 25, 50, 75, 100], xlabel=xlabel)
        ax.tick_params(axis="y", length=0)
        ax.legend(loc="upper left", bbox_to_anchor=(-0.42, -0.33), ncol=5, frameon=False, fontsize=6,
                  handlelength=0.9, handleheight=0.9, columnspacing=0.8, handletextpad=0.4)
        fig.savefig(FIG_DIR / f"{name}.pdf", bbox_inches="tight", transparent=True)
        plt.close(fig)


# ---- Fibroblast subtypes ----
fib_states, fib_colors = read_states(RESULT_DIR / "FIB_subtype.h5ad")
near, far = zone_counts(fib_states, list(fib_colors))
fib = near_far_enrichment(near, far, "FIB")
heatmap(fib, "lineage", "state", LINEAGES, FIB_STATES, "PRGn_r", 1, [-2, -1, 0, 1], 0.8, (5, 5.5),
        "Fig7c_FIB_near_far")
composition_bars(composition(near, "FIB"), fib_colors, "% of fibroblasts within 50 μm", (3.4, 1.9),
                 "FigS14a_FIB_composition_50um")

# ---- Immune states ----
immune_states, immune_colors = read_states(RESULT_DIR / "Immune_subtype.h5ad")
near, far = zone_counts(immune_states, list(immune_colors))
immune = near_far_enrichment(near, far, "Immune")
heatmap(immune, "state", "lineage", IMMUNE_STATES, LINEAGES, IMMUNE_CMAP, 2, [-2, 0, 2], 0.5, (5, 6),
        "Fig7g_Immune_near_far")
composition_bars(composition(near, "Immune"), immune_colors, "% of immune cells within 50 μm", (3.8, 1.9),
                 "FigS14b_Immune_composition_50um")
