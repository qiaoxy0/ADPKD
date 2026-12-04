"""Plots of individual cysts and of cyst size distributions from a CystData object."""
import logging
from typing import Optional, Tuple, Union

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

METRIC_LABELS = {"area_um2": "Area (µm²)", "perimeter_um": "Perimeter (µm)", "diameter_um": "Diameter (µm)",
                 "circularity": "Circularity"}


def visualize_cyst(
    cystdata,
    cyst_id: str,
    expand_dist: float = 0,
    show_image: bool = True,
    show_cell_type: bool = False,
    gene: Optional[str] = None,
    bbox_margin: float = 10,
    pt_size: float = 10,
    pt_color: str = "red",
    cmap: str = "Reds",
    ticks: bool = False,
    save: Union[bool, str] = False,
    vmax: Optional[float] = None,
    vmin: Optional[float] = None,
    figsize: Tuple[float, float] = (8, 8),
    dpi: int = 300,
    alpha: float = 1.0,
    show_colorbar: bool = True,
    boundary_color: str = "gray",
    boundary_linewidth: float = 1,
    expand_linestyle: str = "dashed",
    log_transform: bool = True,
) -> Tuple[plt.Figure, plt.Axes]:
    """
    Plot one cyst contour and its assigned cells over the section image.

    Cells are drawn in `pt_color`, coloured by `gene` expression (adata.X, log1p-transformed if `log_transform`),
    or by obs["celltype"] if `show_cell_type`. `expand_dist` (µm) adds a dashed contour expanded by that distance.
    `save` is a file path, or True for "<cyst_id>.png".
    """
    if cyst_id not in cystdata.cyst_dict:
        raise ValueError(f"Cyst ID '{cyst_id}' not found in cyst_dict.")
    info = cystdata.cyst_dict[cyst_id]
    sample_id, polygon = info["sample_id"], info["geometry"]

    polygon_expand = polygon.buffer(expand_dist / cystdata.mpp) if expand_dist > 0 else None
    minx, miny, maxx, maxy = (polygon if polygon_expand is None else polygon_expand).bounds
    minx, miny, maxx, maxy = minx - bbox_margin, miny - bbox_margin, maxx + bbox_margin, maxy + bbox_margin

    cropped_img = None
    if show_image:
        img = cystdata.imagedata.get(sample_id)
        if img is not None:
            minx, miny = max(0, int(minx)), max(0, int(miny))
            maxx, maxy = min(img.shape[1], int(maxx)), min(img.shape[0], int(maxy))
            cropped_img = img[miny:maxy, minx:maxx]
        else:
            logger.warning("No image available for sample %s", sample_id)

    adata = cystdata.data_set[sample_id]
    cells = adata.obs.loc[info["cell_indices"]]
    cells = cells[(cells["nuclei_col"] >= minx) & (cells["nuclei_col"] <= maxx) &
                  (cells["nuclei_row"] >= miny) & (cells["nuclei_row"] <= maxy)]

    fig, ax = plt.subplots(figsize=figsize, dpi=dpi)
    if cropped_img is not None:
        ax.imshow(cropped_img, origin="upper", extent=[minx, maxx, maxy, miny])
    ax.plot(*polygon.exterior.xy, color=boundary_color, linewidth=boundary_linewidth, zorder=10)
    if polygon_expand is not None:
        ax.plot(*polygon_expand.exterior.xy, color=boundary_color, linewidth=boundary_linewidth,
                linestyle=expand_linestyle, zorder=10)

    if gene is not None:
        if gene not in adata.var_names:
            raise ValueError(f"Gene '{gene}' not found in sample {sample_id}")
        expr = adata[cells.index, gene].X
        expr = (expr.toarray() if hasattr(expr, "toarray") else np.asarray(expr)).flatten()
        if log_transform:
            expr = np.log1p(expr)
        sca = ax.scatter(cells["nuclei_col"], cells["nuclei_row"], c=expr, cmap=cmap, s=pt_size, alpha=alpha,
                         vmin=np.min(expr) if vmin is None else vmin, vmax=np.max(expr) if vmax is None else vmax,
                         zorder=5)
        if show_colorbar:
            cbar = plt.colorbar(sca, ax=ax, fraction=0.046, pad=0.04)
            cbar.set_label(f"{gene} {'(log1p)' if log_transform else ''}", rotation=270, labelpad=20)
        ax.set_title(f"{cyst_id}\n{gene} expression", fontsize=12, fontweight="bold")
    elif show_cell_type:
        for cell_type, df in cells.groupby("celltype"):
            ax.scatter(df["nuclei_col"], df["nuclei_row"], s=pt_size, label=cell_type, alpha=alpha, zorder=5)
        ax.legend(bbox_to_anchor=(1.05, 1), loc="upper left", frameon=True)
        ax.set_title(f"{cyst_id}\nCell types", fontsize=12, fontweight="bold")
    else:
        ax.scatter(cells["nuclei_col"], cells["nuclei_row"], s=pt_size, color=pt_color, alpha=alpha, zorder=5)
        ax.set_title(cyst_id, fontsize=12, fontweight="bold")

    ax.set_xlim(minx, maxx)
    ax.set_ylim(maxy, miny)   # image coordinates
    ax.axis("scaled")
    if ticks:
        ax.set(xlabel="X (pixels)", ylabel="Y (pixels)")
    else:
        ax.axis("off")
    plt.tight_layout()
    if save:
        fig.savefig(f"{cyst_id}.png" if save is True else save, dpi=dpi, bbox_inches="tight", facecolor="white")
    return fig, ax


def plot_cyst_size_distribution(
    cystdata,
    sample_ids: Optional[list] = None,
    metric: str = "area_um2",
    bins: int = 30,
    figsize: Tuple[float, float] = (10, 6),
    save: Union[bool, str] = False,
) -> Tuple[plt.Figure, plt.Axes]:
    """Histogram of one cyst metric (area_um2, perimeter_um, diameter_um or circularity), one colour per sample
    when several `sample_ids` are given."""
    df = pd.DataFrame([{"sample_id": c["sample_id"], metric: c[metric]} for c in cystdata.cyst_dict.values()
                       if sample_ids is None or c["sample_id"] in sample_ids])
    label = METRIC_LABELS.get(metric, metric)
    fig, ax = plt.subplots(figsize=figsize)
    if sample_ids is None or len(sample_ids) == 1:
        ax.hist(df[metric], bins=bins, edgecolor="black", alpha=0.7)
    else:
        for sample_id, sub in df.groupby("sample_id", sort=False):
            ax.hist(sub[metric], bins=bins, alpha=0.5, label=sample_id, edgecolor="black")
        ax.legend()
    ax.set_xlabel(label, fontsize=12)
    ax.set_ylabel("Count", fontsize=12)
    ax.set_title(f"Distribution of Cyst {label}", fontsize=14, fontweight="bold")
    plt.tight_layout()
    if save:
        fig.savefig(f"cyst_{metric}_distribution.png" if save is True else save, dpi=300, bbox_inches="tight")
    return fig, ax
