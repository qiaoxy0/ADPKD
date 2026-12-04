"""
Overlay bin2cell/StarDist nuclear segmentation boundaries on the H&E image of each mouse section.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse
import skimage.segmentation
from tifffile import tifffile


SEG_DIR = Path("../../../data/mouse/Seg_out")     # visiumhd-nextflow bin2cell output
FIG_DIR = Path("figures")
FIG_DIR.mkdir(exist_ok=True)

SAMPLES = ["10_P100", "40_P100", "4_P100",
           "1_P66", "400_P66", "20_P66",
           "70_P130", "200_P130", "100_P130",
           "20_Control", "700_Control"]
BORDER_COLOR = [255, 0, 0]

# ---------------------------------------------------------------------------
# 1. Draw segmentation boundaries on H&E
# ---------------------------------------------------------------------------
for sample_id in SAMPLES:
    img = tifffile.imread(SEG_DIR / f"VisiumHD_{sample_id}" / "HE.tiff")
    labels = scipy.sparse.load_npz(SEG_DIR / f"VisiumHD_{sample_id}" / "HE.npz")

    border = scipy.sparse.coo_matrix(
        skimage.segmentation.find_boundaries(np.array(scipy.sparse.coo_matrix(labels).todense()))
    )
    img[border.row, border.col, :] = BORDER_COLOR

    fig, ax = plt.subplots(figsize=(20, 20), dpi=100)
    ax.imshow(img)
    ax.axis('off')
    plt.tight_layout()
    plt.savefig(FIG_DIR / f'{sample_id}_segmentation.png', dpi=300, bbox_inches='tight')
    plt.close(fig)
