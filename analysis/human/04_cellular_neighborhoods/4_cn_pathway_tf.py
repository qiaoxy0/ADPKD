import contextlib
import io
from pathlib import Path

import anndata as ad
import decoupler as dc
import h5py
import matplotlib as mpl
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata.io import read_elem
from matplotlib.lines import Line2D
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy import stats
from statsmodels.stats.multitest import multipletests

DATA_DIR = Path("../../../data/human")
H5AD = DATA_DIR / "Human_VisiumHD.h5ad"
RESULT_DIR = Path("result_data"); FIG_DIR = Path("figures")
RESULT_DIR.mkdir(exist_ok=True); FIG_DIR.mkdir(exist_ok=True)

CONTROL = "VisiumHD_Control"
CN_ORDER = ["CN1: Glomerular", "CN2: Proximal tubular", "CN3: Distal nephron", "CN4: Thin limb",
            "CN5: Collecting duct", "CN6: Injured TAL", "CN7: LCN2+ cyst lining", "CN8: Fibrotic stroma",
            "CN9: Arterial", "CN10: Microvascular-adipose", "CN11: Immune aggregate"]
MIN_CELLS, N_CPUS = 100, 16
D_MIN, MIN_EXPR = 0.2, 0.05
TARGET_LFC, TARGET_MIN_CPM, TF_LFC, MIN_TARGETS = 0.5, 10, 0.5, 3
HALLMARK_LABELS = {
    "Tgf_beta_signaling": "TGF-β signaling", "Fatty_acid_metabolism": "Fatty acid metabolism",
    "Xenobiotic_metabolism": "Xenobiotic metabolism", "Peroxisome": "Peroxisome",
    "Bile_acid_metabolism": "Bile acid metabolism", "Oxidative_phosphorylation": "Oxidative phosphorylation",
    "Myc_targets_v1": "MYC targets V1", "Protein_secretion": "Protein secretion", "Dna_repair": "DNA repair",
    "Mtorc1_signaling": "mTORC1 signaling", "P53_pathway": "p53 pathway", "Glycolysis": "Glycolysis",
    "E2f_targets": "E2F targets", "Epithelial_mesenchymal_transition": "EMT", "Angiogenesis": "Angiogenesis",
    "Myogenesis": "Myogenesis", "Apical_junction": "Apical junction", "Hypoxia": "Hypoxia",
    "Mitotic_spindle": "Mitotic spindle", "Wnt_beta_catenin_signaling": "Wnt/β-catenin signaling",
    "Notch_signaling": "Notch signaling", "Allograft_rejection": "Allograft rejection",
    "Interferon_gamma_response": "IFN-γ response", "Interferon_alpha_response": "IFN-α response",
    "Il6_jak_stat3_signaling": "IL-6/JAK/STAT3 signaling", "Complement": "Complement",
    "Tnfa_signaling_via_nfkb": "TNF-α signaling via NF-κB", "Il2_stat5_signaling": "IL-2/STAT5 signaling",
    "G2m_checkpoint": "G2/M checkpoint", "Pi3k_akt_mtor_signaling": "PI3K/AKT/mTOR signaling"}
NETWORKS = {"Fig6g_CN7_TF_network": ("CN7: LCN2+ cyst lining", ["STAT3", "STAT1", "NFKB1", "FOSL2", "GRHL2"], 10, 9),
            "Fig6i_CN11_TF_network": ("CN11: Immune aggregate", ["NFKB2", "RELB", "SPI1", "IRF1", "IKZF1", "EBF1"], 9, 23)}
TF_CMAP = mpl.colors.LinearSegmentedColormap.from_list("tf", ["#ffffff", "#CCE6F4", "#8CC5DC", "#4BA3C3"], N=256)
TARGET_CMAP = mpl.colors.LinearSegmentedColormap.from_list("target", ["#eae2b7", "#fcbf49", "#f77f00", "#d62828"], N=256)

lab = pd.read_csv(RESULT_DIR / "CN_final_labels.csv", usecols=["cell_id", "sample", "platform", "CN_label"])
lab = lab[lab.platform == "VisiumHD"].dropna(subset=["CN_label"])
with h5py.File(H5AD, "r") as f:
    row = pd.Index(read_elem(f["obs/_index"])).get_indexer(lab.cell_id.str.removeprefix("VisiumHD_"))
    lab = lab.assign(row=row)[row >= 0].reset_index(drop=True)
    counts = read_elem(f["raw/X"]).tocsr()
    genes = pd.Index(read_elem(f["raw/var/_index"]))
    lognorm = read_elem(f["X"]).tocsr()[lab.row.to_numpy()]
    genes_x = pd.Index(read_elem(f["var/_index"]))


def sum_counts(rows, codes, n):
    G = sp.csr_matrix((np.ones(len(codes), np.float32), (codes, rows)), shape=(n, counts.shape[0]))
    return np.asarray((G @ counts).todense())


adpkd = lab[lab["sample"] != CONTROL].reset_index(drop=True)
stats_niche = {}
for cn in CN_ORDER:
    d = adpkd.assign(group=np.where(adpkd.CN_label == cn, "focus", "rest"))
    n = d.groupby(["sample", "group"]).size().unstack(fill_value=0)
    d = d[d["sample"].isin(n.index[n.min(axis=1) >= MIN_CELLS])]
    key = d["sample"] + "|" + d.group
    cats = pd.Index(sorted(key.unique()))
    pb = pd.DataFrame(sum_counts(d.row.to_numpy(), cats.get_indexer(key), len(cats)), index=cats, columns=genes)
    meta = pd.DataFrame({"section": cats.str.split("|").str[0], "group": cats.str.split("|").str[1]}, index=cats)
    with contextlib.redirect_stdout(io.StringIO()):
        dds = DeseqDataSet(counts=pb.loc[:, (pb >= 10).sum() >= 3].round().astype(int), metadata=meta,
                           design="~section + group", n_cpus=N_CPUS, quiet=True)
        dds.deseq2()
        ds = DeseqStats(dds, contrast=["group", "focus", "rest"], n_cpus=N_CPUS, quiet=True)
        ds.summary()
    de = ds.results_df.dropna(subset=["stat"])
    de.to_csv(RESULT_DIR / f"DE_niche_{cn.split(':')[0]}.csv")
    stats_niche[cn] = de["stat"]

hallmark = dc.op.hallmark(organism="human")
es, pv = zip(*[dc.mt.ulm(s.dropna().to_frame(c).T, hallmark, tmin=5) for c, s in pd.DataFrame(stats_niche).items()])
enr = pd.concat(es).stack().rename("score").to_frame().join(pd.concat(pv).stack().rename("p"))
enr["fdr"] = multipletests(enr.p.fillna(1), method="fdr_bh")[1]
enr = enr.reset_index(names=["contrast", "source"])
enr.to_csv(RESULT_DIR / "CN_hallmark_enrichment.csv", index=False)
enr[(enr.fdr < 0.05) & (enr.score > 0)].to_csv(RESULT_DIR / "Supplementary_table9_CN_hallmark.csv", index=False)

d = enr[(enr.fdr < 0.05) & (enr.score > 0)].assign(source=lambda x: x.source.str.capitalize())
d = d[d.source.isin(HALLMARK_LABELS)]
S = d.pivot_table(index="source", columns="contrast", values="score")
P = d.pivot_table(index="source", columns="contrast", values="fdr")
cols = sorted(S.columns, key=lambda c: int(c.split(":")[0][2:]))
best = S[cols].idxmax(axis=1).map(cols.index)
rows = pd.DataFrame({"b": best, "s": S.max(axis=1)}).sort_values(["b", "s"], ascending=[True, False]).index
S, P = S.loc[rows, cols], P.loc[rows, cols]
vmax = np.nanpercentile(np.abs(S.values), 95)
yy, xx = np.meshgrid(range(len(rows)), range(len(cols)), indexing="ij")
size = 4 + 70 * np.clip(-np.log10(P.values.clip(1e-300)), 0, 10) / 10
fig, ax = plt.subplots(figsize=(10, 2))
dots = ax.scatter(yy.ravel(), xx.ravel(), s=size.ravel(), c=S.values.ravel(), cmap="RdBu_r", vmin=-vmax, vmax=vmax,
                  edgecolors=np.where(P.values.ravel() < 0.05, "k", "none"), linewidths=0.4)
ax.set_xticks(range(len(rows)), [HALLMARK_LABELS[r] for r in rows], rotation=45, ha="right", rotation_mode="anchor",
              fontsize=8)
ax.set_yticks(range(len(cols)), [c.split(":")[0] for c in cols], fontsize=8)
ax.set(xlim=(-0.6, len(rows) - 0.4), ylim=(len(cols) - 0.4, -0.6))
ax.grid(color="0.92", lw=0.4)
ax.set_axisbelow(True)
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)
cb = fig.colorbar(dots, ax=ax, shrink=0.35, aspect=6, pad=0.01, anchor=(0.1, 0.8))
cb.set_label("Hallmark score", fontsize=6)
cb.ax.tick_params(labelsize=5.5)
ax.legend([Line2D([], [], ls="", marker="o", mfc="0.6", mec="k", mew=0.4, ms=np.sqrt(4 + 70 * v / 10))
           for v in (2, 5, 10)], ["2", "5", "≥10"], title="−log10 FDR", loc="lower left",
          bbox_to_anchor=(1.01, -0.1), frameon=False, fontsize=5.5, title_fontsize=6)
fig.savefig(FIG_DIR / "Fig6e_CN_hallmark.pdf", bbox_inches="tight", transparent=True)
plt.close(fig)

a = ad.AnnData(lognorm, var=pd.DataFrame(index=genes_x))
dc.mt.ulm(a, dc.op.collectri(organism="human"), tmin=5, verbose=False)
scores = pd.DataFrame(np.asarray(a.obsm["score_ulm"], dtype=np.float32), columns=a.obsm["score_ulm"].columns)
cells = pd.concat([lab[["cell_id", "sample", "CN_label"]], scores], axis=1)
tfs_x = scores.columns.intersection(genes_x)
expressed = lognorm[:, genes_x.get_indexer(tfs_x)] > 0
frac = pd.DataFrame({cn: np.asarray(expressed[idx].mean(0)).ravel()
                     for cn, idx in cells.groupby("CN_label").indices.items()}, index=tfs_x)
del a, lognorm, expressed

TFS = cells.columns[3:]
A = cells[TFS].to_numpy()
n, s1, s2 = len(A), A.sum(0, dtype=np.float64), (A.astype(np.float64) ** 2).sum(0)
res = []
for cn, idx in cells.groupby("CN_label").indices.items():
    x = A[idx].astype(np.float64)
    n1, m1, v1 = len(x), x.mean(0), x.var(0, ddof=1)
    n0 = n - n1
    m0 = (s1 - x.sum(0)) / n0
    v0 = ((s2 - (x ** 2).sum(0)) - n0 * m0 ** 2) / (n0 - 1)
    se = np.sqrt(v1 / n1 + v0 / n0)
    t = (m1 - m0) / se
    df = se ** 4 / ((v1 / n1) ** 2 / (n1 - 1) + (v0 / n0) ** 2 / (n0 - 1))
    res.append(pd.DataFrame({"CN": cn, "TF": TFS, "mean_CN": m1, "mean_rest": m0, "diff": m1 - m0,
                             "cohen_d": (m1 - m0) / np.sqrt((v1 + v0) / 2), "t": t,
                             "p": 2 * stats.t.sf(np.abs(t), df), "n_cells": n1}))
res = pd.concat(res, ignore_index=True)
res["fdr"] = res.groupby("CN").p.transform(lambda p: multipletests(p, method="fdr_bh")[1])
res["frac_expr"] = [frac.at[t, c] if t in frac.index else np.nan for t, c in zip(res.TF, res.CN)]
res["call_expr"] = (res.fdr < 0.05) & (res.cohen_d >= D_MIN) & (res.frac_expr >= MIN_EXPR)

ps = []
for s, g in cells.groupby("sample"):
    Sg = g[TFS].to_numpy(np.float32)
    for cn, idx in g.groupby("CN_label").indices.items():
        if len(idx) < MIN_CELLS:
            continue
        m = np.zeros(len(g), bool)
        m[idx] = True
        ps.append(pd.DataFrame({"CN": cn, "TF": TFS, "sample": s,
                                "d": (Sg[m].mean(0) - Sg[~m].mean(0)) / np.sqrt((Sg[m].var(0) + Sg[~m].var(0)) / 2)}))
ps = pd.concat(ps)
agree = ps.assign(ok=ps.d >= D_MIN).groupby(["CN", "TF"]).ok.sum().rename("n_sec_d").reset_index()
res = res.merge(agree, on=["CN", "TF"], how="left").assign(n_sec=lambda x: x.CN.map(ps.groupby("CN")["sample"].nunique()))
res["call_consistent"] = res.call_expr & (res.n_sec_d >= np.ceil(res.n_sec / 2).clip(lower=2))
res.to_csv(RESULT_DIR / "TF_activity_CN_vs_rest.csv", index=False)
del cells, A

key = lab["sample"] + "|" + lab.CN_label
cats = pd.Index(sorted(key.unique()))
C = pd.DataFrame(sum_counts(lab.row.to_numpy(), cats.get_indexer(key), len(cats)), index=cats, columns=genes)
n_cells = key.value_counts().reindex(cats)
sec, cn_of = cats.str.split("|").str[0], cats.str.split("|").str[1]
cpm = lambda v: v / v.sum() * 1e6
expr = []
for cn in sorted(set(cn_of)):
    cpm_a = cpm(C[cn_of == cn].sum())
    lfc = np.log2((cpm_a + 1) / (cpm(C[cn_of != cn].sum()) + 1))
    n_up, n_sec = 0, 0
    for s in sorted(set(sec)):
        m = (sec == s) & (cn_of == cn)
        if not m.any() or n_cells[m].iloc[0] < MIN_CELLS:
            continue
        n_sec += 1
        n_up = n_up + (np.log2((cpm(C[m].sum()) + 1) / (cpm(C[(sec == s) & (cn_of != cn)].sum()) + 1)) > 0)
    expr.append(pd.DataFrame({"CN": cn, "gene": genes, "log2FC": lfc.to_numpy(), "cpm_CN": cpm_a.to_numpy(),
                              "n_sec_up": np.asarray(n_up), "n_sec": n_sec}))
expr = pd.concat(expr, ignore_index=True).assign(consistent=lambda x: x.n_sec_up >= np.ceil(x.n_sec / 2).clip(lower=2))

net = dc.op.collectri(organism="human")
net = net[(net.weight > 0) & (net.source != net.target)]
e_idx = expr.set_index(["CN", "gene"])
up = expr[(expr.log2FC > TARGET_LFC) & (expr.cpm_CN >= TARGET_MIN_CPM) & expr.consistent]
called = res[res.call_consistent]
n_cn = called.groupby("TF").size()
cores, edges = [], []
for cn, r in called.groupby("CN"):
    u = up[up.CN == cn].set_index("gene")
    ed = net[net.source.isin(r.TF) & net.target.isin(u.index)].copy()
    n_t = ed.groupby("source").size()
    r = r.set_index("TF").loc[lambda x: x.index.isin(n_t.index[n_t >= MIN_TARGETS])]
    if r.empty:
        continue
    ed = ed[ed.source.isin(r.index)]
    tf_lfc = e_idx.loc[cn].log2FC.reindex(r.index)
    core = pd.DataFrame({"activity": r.cohen_d, "cohen_d": r.cohen_d, "mean_diff": r["diff"], "fdr": r.fdr,
                         "frac_expr": r.frac_expr, "n_sec_d": r.n_sec_d, "n_sec": r.n_sec,
                         "n_up_targets": n_t.reindex(r.index), "n_CNs_called": n_cn.reindex(r.index),
                         "TF_log2FC": tf_lfc,
                         "TF_induced": (tf_lfc > TF_LFC) & e_idx.loc[cn].consistent.reindex(r.index).fillna(False),
                         "CN": cn}).sort_values("activity", ascending=False)
    core.index.name = "source"
    cores.append(core)
    edges.append(ed.assign(CN=cn, TF_activity=ed.source.map(core.activity), TF_log2FC=ed.source.map(core.TF_log2FC),
                           target_log2FC=ed.target.map(u.log2FC), target_cpm=ed.target.map(u.cpm_CN),
                           target_n_sec_up=ed.target.map(u.n_sec_up), contribution=ed.weight * ed.target.map(u.log2FC))
                 .sort_values(["source", "contribution"], ascending=[True, False]))
core, edges = pd.concat(cores), pd.concat(edges, ignore_index=True)
core.to_csv(RESULT_DIR / "core_TFs.csv")
edges.to_csv(RESULT_DIR / "core_TF_target_edges.csv", index=False)

t10 = edges[(edges.TF_log2FC > 0.5) & (edges.target_log2FC > 0.5)]
t10 = t10[["source", "target", "weight", "CN", "TF_activity", "TF_log2FC", "target_log2FC", "target_cpm"]]
t10 = (t10.assign(CN_int=t10.CN.str.split(":").str[0].str[2:].astype(int))
       .sort_values(["CN_int", "TF_log2FC"], ascending=[True, False]).groupby("CN").head(800).drop(columns="CN_int"))
t10.to_csv(RESULT_DIR / "Supplementary_table10_TF_target.csv", index=False)

s_norm, t_norm = (0, core.activity.max()), (0, edges.target_log2FC.quantile(0.95))
for name, (cn, sel, n_top, seed) in NETWORKS.items():
    tfs = core[(core.CN == cn) & core.index.isin(sel)]
    e = (edges[(edges.CN == cn) & edges.source.isin(sel)].sort_values("target_log2FC", ascending=False)
         .groupby("source").head(n_top))
    G = nx.from_pandas_edgelist(e, "source", "target", ["weight"])
    targets = [x for x in G if x not in tfs.index]
    pos = nx.spring_layout(G, k=1.4 / np.sqrt(max(len(G), 1)), seed=seed)
    w = nx.get_edge_attributes(G, "weight")
    fig, ax = plt.subplots(figsize=(7, 3))
    nx.draw_networkx_edges(G, pos, ax=ax, width=0.6, alpha=0.65, edge_color=["0.6" if w[x] > 0 else "#c0392b" for x in G.edges])
    nx.draw_networkx_nodes(G, pos, nodelist=list(tfs.index), node_shape="s", node_size=420, ax=ax,
                           node_color=tfs.activity.to_numpy(), cmap=TF_CMAP, vmin=s_norm[0], vmax=s_norm[1],
                           edgecolors="k", linewidths=0.4)
    nx.draw_networkx_nodes(G, pos, nodelist=targets, node_size=100, ax=ax,
                           node_color=e.drop_duplicates("target").set_index("target").target_log2FC.reindex(targets).to_numpy(),
                           cmap=TARGET_CMAP, vmin=t_norm[0], vmax=t_norm[1], edgecolors="0.3", linewidths=0.4)
    nx.draw_networkx_labels(G, pos, labels={t: t for t in tfs.index}, font_size=5, font_weight="bold", ax=ax)
    for t in targets:
        ax.text(pos[t][0] + 0.01, pos[t][1] - 0.03, t, fontsize=5, style="italic", ha="center", va="bottom")
    xs, ys = zip(*pos.values())
    px, py = (max(xs) - min(xs)) * 0.15 or 0.2, (max(ys) - min(ys)) * 0.15 or 0.2
    ax.set(xlim=(min(xs) - px, max(xs) + px), ylim=(min(ys) - py, max(ys) + py), aspect="equal")
    ax.set_title(cn, fontsize=7.5)
    ax.axis("off")
    for cmap, norm, label, x0 in ((TF_CMAP, s_norm, "TF activity", 0.2), (TARGET_CMAP, t_norm, "Target log2FC", 0.55)):
        fig.colorbar(mpl.cm.ScalarMappable(mpl.colors.Normalize(*norm), cmap), cax=fig.add_axes([x0, 0.1, 0.15, 0.02]),
                     orientation="horizontal", label=label)
    fig.savefig(FIG_DIR / f"{name}.pdf", bbox_inches="tight", transparent=True)
    plt.close(fig)
