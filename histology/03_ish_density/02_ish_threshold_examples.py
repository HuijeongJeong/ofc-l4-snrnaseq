""" Created on 10/30/2026 @author: huijeong

Example panels for choosing the threshold that turns Allen's ISH expression mask into a binary
map: raw ISH | expression mask | binary maps at THRESHOLDS, for two sections per gene, in a crop
of the OFC (ORB) of one hemisphere. The mask value is TIFF ch2 (max RGB of the expression mask).
Crop center: centroid of ORB on the section plane, mapped to image pixels with the ABBA transform.

The percentages are detected pixels in the crop (not in tissue).
Value > 0 is dominated by JPEG blocks, so it is not a usable threshold.

RUN FIRST: 01_ish_density.py (annotation on the section plane)

OUTPUT (SAVE_DIR):
  {gene}_threshold_examples.png
"""
import json
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import tifffile
from PIL import Image
from scipy.interpolate import RBFInterpolator

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from allen_utils import HIST_DIR, RESULTS_DIR, base, cached, descendants_mask, structure_tree

QP = os.path.join(HIST_DIR, "qupath_pool")
TIF = os.path.join(HIST_DIR, "ish_pool")
DENSITY_DIR = os.path.join(RESULTS_DIR, "ish_density")
SAVE_DIR = os.path.join(RESULTS_DIR, "ish_threshold_examples")
os.makedirs(SAVE_DIR, exist_ok=True)
ATLAS = "allen_mouse_10um_java"
PICK = {"Rorb": [425, 409], "Etv1": [424, 416], "Stard8": [416, 400], "Otof": [418, 406]}   # gene: section numbers
THRESHOLDS = [1, 10, 20, 50]    # mask value >= t
HALF = 250                      # crop half-width, px
PIXEL_UM = 2.098                # TIFF / downsample=1 pixel size


# ---- ABBA transform (imglib2 RealTransformSequence serialized by ABBA) ----
def affine(m):
    return np.r_[np.array(m, float).reshape(3, 4), [[0, 0, 0, 1]]]


def tps(t):
    """2D thin-plate spline srcPts -> tgtPts (imglib2 ThinplateSplineTransform), None if empty"""
    while "wrappedTransform" in t:
        t = t["wrappedTransform"]
    src, tgt = np.array(t["srcPts"], float).T, np.array(t["tgtPts"], float).T
    return RBFInterpolator(src, tgt, kernel="thin_plate_spline", degree=1) if len(src) else None


def load_sequence(path):
    d = json.load(open(path))
    seq = []
    for i in range(d["size"]):
        t = d[f"realTransform_{i}"]
        if t["type"] == "AffineTransform3D":
            seq.append(("affine", affine(t["affinetransform3d"])))
        elif t["type"] == "BoundedRealTransform":
            f = tps(t["realTransform"])
            if f is not None:
                seq.append(("tps", (f, np.array(t["interval_min"]), np.array(t["interval_max"]))))
        else:
            raise ValueError(t["type"])
    return seq


def apply(seq, pts):
    """atlas (N, 3) mm -> image pixel (N, 3); bounded TPS act only inside their interval"""
    pts = pts.copy()
    for kind, t in seq:
        if kind == "affine":
            pts = pts @ t[:3, :3].T + t[:3, 3]
        else:
            f, lo, hi = t
            inside = np.all((pts >= lo) & (pts <= hi), axis=1)
            pts[inside, :2] = f(pts[inside, :2])
    return pts


def section_plane(seq):
    """the section plane as atlas AP (mm) = a * ML + b * DV + c (pixel z = 0)"""
    first, rest = seq[0][1], [t for k, t in seq[1:] if k == "affine"]
    # after the first affine only the z row matters, and it must not depend on x, y
    z_row = np.array([0, 0, 1, 0.])
    for t in rest[::-1]:
        assert np.allclose(t[2, :2], 0), "in-plane transform mixes z"
        z_row = z_row @ t
    # pixel z = z_row[2] * (first[2] @ [x, y, z, 1]) + z_row[3] = 0
    k = first[2]
    target = -z_row[3] / z_row[2]
    return -k[0] / k[2], -k[1] / k[2], (target - k[3]) / k[2]


def allen_image(image_id, view=None):
    """downsample=1 Allen image (same pixels as the ish_pool TIFF), RGB"""
    params = {"downsample": 1, **({"view": view} if view else {})}
    path = cached(f"{base}/api/v2/image_download/{image_id}", f"ish_img{image_id}_ds1_{view or 'raw'}.jpg", params)
    return np.array(Image.open(path).convert("RGB"))


tree = structure_tree()
entries = {im["imageName"]: im["entryID"] for im in json.load(open(os.path.join(QP, "project.qpproj")))["images"]}

for gene, secs in PICK.items():
    fig, ax = plt.subplots(2, len(THRESHOLDS) + 2, figsize=(16.5, 5.9))
    for r, sec in enumerate(secs):
        fname = next(k for k in entries if k.startswith(f"{gene}_s{sec}_"))
        image_id = int(re.search(r"img(\d+)", fname).group(1))
        seq = load_sequence(os.path.join(QP, "data", str(entries[fname]), f"ABBA-Transform-{ATLAS}.json"))
        a, b, c = section_plane(seq)

        # crop center: ORB centroid (one hemisphere) -> image pixel
        an = np.load(os.path.join(DENSITY_DIR, f"{gene}_s{sec}_anno.npy"))
        orb = descendants_mask(an, tree, "ORB")
        orb[:, :an.shape[1] // 2] = False
        y, x = np.where(orb)
        ml, dv = (x.mean() + .5) * .025, (y.mean() + .5) * .025
        cx, cy = apply(seq, np.array([[ml, dv, a * ml + b * dv + c]]))[0, :2].astype(int)

        raw, col = allen_image(image_id), allen_image(image_id, "expression")
        mask = tifffile.imread(os.path.join(TIF, fname))[1]
        assert raw.shape[:2] == mask.shape == col.shape[:2], (raw.shape, mask.shape, col.shape)
        cy, cx = np.clip(cy, HALF, mask.shape[0] - HALF), np.clip(cx, HALF, mask.shape[1] - HALF)
        crop = (slice(cy - HALF, cy + HALF), slice(cx - HALF, cx + HALF))

        ax[r, 0].imshow(raw[crop])
        ax[r, 0].plot([20, 20 + 500 / PIXEL_UM], [475, 475], "k", lw=3)     # 500 um
        ax[r, 0].set_title(f"{gene} s{sec}  raw ISH", fontsize=10)
        ax[r, 1].imshow(col[crop])
        ax[r, 1].set_title("expression mask", fontsize=10)
        for j, t in enumerate(THRESHOLDS):
            binary = mask[crop] >= t
            ax[r, 2 + j].imshow(binary, cmap="gray", vmin=0, vmax=1, interpolation="nearest")
            label = "value > 0" if t == 1 else f"value ≥ {t}"
            ax[r, 2 + j].set_title(f"{label}  ({100 * binary.mean():.1f}%)", fontsize=10)
        for x_ in ax[r]:
            x_.axis("off")
        print(f"{gene} s{sec} image {image_id}, crop center {cx}, {cy}")
    plt.tight_layout()
    fig.savefig(os.path.join(SAVE_DIR, f"{gene}_threshold_examples.png"), dpi=130)
    plt.close(fig)

print(f"saved to {SAVE_DIR}")
