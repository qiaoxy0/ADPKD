"""
CystData: annotated cyst contours matched to segmented spatial transcriptomics cells.

For each cyst contour (QuPath GeoJSON), area, perimeter, equivalent diameter and circularity are computed from the
polygon, and the cells whose nuclei lie within `radius_um` of the cyst boundary (inside or outside) are recorded.
"""
import logging
from pathlib import Path
from typing import Dict, Optional, Union

import anndata
import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import shapely
from scipy import sparse
from tifffile import tifffile
from tqdm import tqdm

logger = logging.getLogger(__name__)

XENIUM_UM_PER_PX = 0.2125   # Xenium morphology image resolution


def _affine_points(xy: np.ndarray, M: np.ndarray) -> np.ndarray:
    """Apply a 3x3 affine matrix to an (N, 2) array of points."""
    hom = np.hstack([np.asarray(xy, dtype=float), np.ones((len(xy), 1))])
    return (hom @ M.T)[:, :2]


class CystData:
    """
    Cysts and the cells around them, for one or more tissue sections.

    Parameters
    ----------
    radius_um : cells whose nuclei lie within this distance of a cyst boundary are assigned to that cyst
    mpp : µm per pixel of the image the cyst contours were drawn on

    Attributes
    ----------
    data_set : {sample_id: AnnData}; raw counts are kept in `.raw`
    cyst_dict : {cyst_id: {"sample_id", "area_um2", "perimeter_um", "diameter_um", "circularity", "geometry",
                 "cell_indices"}}, with geometry in image pixels and cell_indices the obs names of assigned cells
    imagedata : {sample_id: image array, or None}
    metadata : {sample_id: {"time_point": ...}}
    """

    def __init__(self, radius_um: float, mpp: float) -> None:
        if radius_um <= 0 or mpp <= 0:
            raise ValueError("radius_um and mpp must be > 0")
        self._radius_um = float(radius_um)
        self._mpp = float(mpp)
        self.data_set: Dict[str, anndata.AnnData] = {}
        self.cyst_dict: Dict[str, dict] = {}
        self.metadata: Dict[str, dict] = {}
        self.imagedata: Dict[str, Optional[np.ndarray]] = {}

    @property
    def radius_um(self) -> float:
        return self._radius_um

    @property
    def mpp(self) -> float:
        return self._mpp

    def __len__(self) -> int:
        return len(self.cyst_dict)

    def __repr__(self) -> str:
        return (f"{self.__class__.__name__}(radius_um={self._radius_um}, mpp={self._mpp}, "
                f"samples: {', '.join(self.data_set) or 'none'}, cysts: {len(self.cyst_dict)})")

    def add_sample(
        self,
        sample_id: str,
        data_path: Union[str, Path],
        annotation_path: Union[str, Path],
        image_path: Optional[Union[str, Path]] = None,
        time_point: Optional[str] = None,
        normalize: bool = True,
        transform_matrix: Optional[np.ndarray] = None,
        visualize: bool = False,
    ) -> None:
        """
        Load one section and assign its cells to the annotated cysts.

        Parameters
        ----------
        sample_id : section name; contours are read from `<annotation_path>/<sample_id>.geojson`
        data_path : h5ad with nuclei coordinates in obs["nuclei_col"], obs["nuclei_row"] (image pixels, or Xenium µm
            when `transform_matrix` is given)
        annotation_path : folder with the QuPath GeoJSON cyst contours
        image_path : image the contours were drawn on; used only for plotting
        time_point : stored in `metadata`
        normalize : apply normalize_total + log1p to `adata.X` (raw counts stay in `adata.raw`)
        transform_matrix : 3x3 affine from contour-image pixels to Xenium pixels (0.2125 µm/px). Nuclei coordinates
            are mapped into the contour image with its inverse (human Xenium, contours drawn on post-Xenium PAS).
        visualize : save `<sample_id>_cyst.png`, the contours over the image
        """
        adata = sc.read_h5ad(str(data_path))
        if adata.raw is None:
            adata.raw = adata.copy()
        if normalize:
            sc.pp.normalize_total(adata)
            sc.pp.log1p(adata)
        if transform_matrix is not None:
            xy_px = adata.obs[["nuclei_col", "nuclei_row"]].to_numpy() / XENIUM_UM_PER_PX
            xy = _affine_points(xy_px, np.linalg.inv(np.asarray(transform_matrix, dtype=float)))
            adata.obs["nuclei_col"], adata.obs["nuclei_row"] = xy[:, 0], xy[:, 1]
        self.data_set[sample_id] = adata
        if time_point:
            self.metadata[sample_id] = {"time_point": time_point}

        boundaries = gpd.read_file(Path(annotation_path) / f"{sample_id}.geojson")
        image = None
        if image_path:
            if Path(image_path).exists():
                image = tifffile.imread(str(image_path))
            else:
                logger.warning("Image path not found: %s", image_path)
        self.imagedata[sample_id] = image
        self._process_cysts(sample_id, boundaries, image, visualize)

    def _process_cysts(self, sample_id: str, boundaries: gpd.GeoDataFrame, image: Optional[np.ndarray],
                       visualize: bool) -> None:
        adata = self.data_set[sample_id]
        coords = adata.obs[["nuclei_col", "nuclei_row"]].to_numpy()
        buffer_px = self._radius_um / self._mpp

        for idx in tqdm(boundaries.index, desc=f"Processing cysts [{sample_id}]"):
            geom = boundaries.loc[idx, "geometry"]
            if geom is None:
                continue
            if not geom.is_valid:
                geom = geom.buffer(0)
            name = boundaries.loc[idx, "name"] if "name" in boundaries.columns else idx
            area_um2 = geom.area * self._mpp ** 2
            perimeter_um = geom.length * self._mpp

            # cells within radius_um of the boundary, on either side
            minx, miny, maxx, maxy = geom.buffer(buffer_px).bounds
            in_box = np.flatnonzero((coords[:, 0] >= minx) & (coords[:, 0] <= maxx) &
                                    (coords[:, 1] >= miny) & (coords[:, 1] <= maxy))
            d_um = shapely.distance(geom.boundary, shapely.points(coords[in_box])) * self._mpp
            self.cyst_dict[f"{sample_id}_cyst_{name}"] = {
                "sample_id": sample_id,
                "area_um2": area_um2,
                "perimeter_um": perimeter_um,
                "diameter_um": (4.0 * area_um2 / np.pi) ** 0.5,
                "circularity": 4.0 * np.pi * area_um2 / perimeter_um ** 2 if perimeter_um > 0 else np.nan,
                "geometry": geom,
                "cell_indices": adata.obs_names[in_box[d_um <= self._radius_um]].tolist(),
            }

        cysts = pd.DataFrame([c for c in self.cyst_dict.values() if c["sample_id"] == sample_id])
        n = len(cysts)
        print(f"Sample: {sample_id}\n"
              f"Total Cysts: {n}\n"
              f"Average Area (mm²): {cysts['area_um2'].mean() / 1e6 if n else np.nan:.2f}\n"
              f"Average Perimeter (mm): {cysts['perimeter_um'].mean() / 1e3 if n else np.nan:.2f}\n"
              f"Average Equivalent Diameter (mm): {cysts['diameter_um'].mean() / 1e3 if n else np.nan:.2f}\n"
              f"Radius (µm): {self._radius_um:.1f}\n")

        if visualize and image is not None:
            fig, ax = plt.subplots(dpi=200)
            boundaries.plot(column="name" if "name" in boundaries.columns else None, edgecolor="red",
                            facecolor="none", linewidth=0.5, ax=ax, legend=False, aspect=1)
            ax.imshow(_adjust_white_balance(image))
            ax.axis("scaled")
            ax.axis("off")
            fig.savefig(f"{sample_id}_cyst.png", transparent=True, bbox_inches="tight", pad_inches=0)
            plt.close(fig)

    def compute_average_expression(self, sigma_um: float = 0.0, min_cells: int = 3) -> anndata.AnnData:
        """
        Cyst-level pseudobulk profiles (cysts x genes).

        Raw counts of each cell are scaled to 1,000 per cell and averaged over the cyst's cells, weighted by
        exp(-d^2 / (2 sigma_um^2)), where d is the distance (µm) of the nucleus from the cyst polygon (0 inside).
        sigma_um = 0 gives equal weights. Cysts with fewer than `min_cells` cells are skipped.
        """
        var_names = next(iter(self.data_set.values())).var_names
        profiles, obs = [], {}
        for cyst_id, info in self.cyst_dict.items():
            cells = info["cell_indices"]
            if len(cells) < min_cells:
                continue
            subset = self.data_set[info["sample_id"]][cells, :]
            X = subset.raw.X.toarray() if sparse.issparse(subset.raw.X) else subset.raw.X.copy()
            row_sums = X.sum(axis=1, keepdims=True)
            row_sums[row_sums == 0] = 1
            X = X / row_sums * 1e3
            if sigma_um > 0:
                xy = subset.obs[["nuclei_col", "nuclei_row"]].to_numpy()
                d_um = shapely.distance(info["geometry"], shapely.points(xy)) * self._mpp
                w = np.exp(-d_um ** 2 / (2.0 * sigma_um ** 2))
            else:
                w = np.ones(X.shape[0])
            profiles.append((X * (w / w.sum())[:, None]).sum(axis=0))
            obs[cyst_id] = {k: info[k] for k in ("sample_id", "area_um2", "perimeter_um", "diameter_um",
                                                  "circularity")} | {"n_cells": len(cells)}
        return anndata.AnnData(X=np.vstack(profiles), obs=pd.DataFrame.from_dict(obs, orient="index"),
                               var=pd.DataFrame(index=var_names))

    def print_features(self, cyst_id: str) -> None:
        """Print the morphology of one cyst."""
        if cyst_id not in self.cyst_dict:
            print(f"Cyst ID {cyst_id} not found.")
            return
        c = self.cyst_dict[cyst_id]
        print(f"--- Features for Cyst ID: {cyst_id} ---\n"
              f"Sample ID         : {c['sample_id']}\n"
              f"Area (µm²)        : {c['area_um2']}\n"
              f"Perimeter (µm)    : {c['perimeter_um']}\n"
              f"Diameter (µm)     : {c['diameter_um']}\n"
              f"Circularity       : {c['circularity']}\n"
              f"Number of cells   : {len(c['cell_indices'])}\n"
              f"Polygon bounds    : {c['geometry'].bounds}")


def _adjust_white_balance(img: np.ndarray, percentile: float = 99.9) -> np.ndarray:
    """Scale each channel so that its `percentile` maps to white (brightfield background correction)."""
    max_val = 255.0 if img.dtype == np.uint8 else 1.0
    white = np.percentile(img.astype(float), percentile, axis=(0, 1))
    white[white == 0] = 1e-5
    return np.clip(img.astype(float) / white * max_val, 0, max_val).astype(img.dtype)
