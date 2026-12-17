""" Created on 10/30/2026 @author: huijeong

ISH expression density maps of all ABBA-registered sections. For each section, the expression channel is sampled on the section's tilted plane on the 25 um
CCF DV x ML grid (SS^2 sub-samples per voxel, block mean).

The value is the mean of Allen's expression mask (TIFF ch2, 0-1) per voxel: not Allen's 200 um
gridded data and not a fraction of expressing pixels. Colors are scaled per gene (99.5th
percentile in brain), so compare AP levels within a gene, not brightness between genes.

RUN FIRST: 01_ish_data/02_build_ish_pool.py + ABBA registration (qupath_pool/)

OUTPUT (SAVE_DIR):
  {gene}_s{section}_expr.npy    expression on the CCF DV x ML grid of the section plane
  {gene}_s{section}_anno.npy    CCF annotation on the same plane (nearest)
  {gene}_all_sections.png       all sections of one gene, anterior to posterior
  ISH_density_by_AP.png         genes x CCF AP (nearest section within 150 um)
"""
import json
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import tifffile
from scipy.interpolate import RBFInterpolator
from scipy.ndimage import map_coordinates

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from allen_utils import BREGMA_CCF, HIST_DIR, RESULTS_DIR, annotation_volume

QP = os.path.join(HIST_DIR, "qupath_pool")
TIF = os.path.join(HIST_DIR, "ish_pool")
SAVE_DIR = os.path.join(RESULTS_DIR, "ish_density")
os.makedirs(SAVE_DIR, exist_ok=True)
ATLAS = "allen_mouse_10um_java"
RES = 25
SS = 5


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


anno = annotation_volume(RES); n_ap, n_dv, n_ml = anno.shape
step = RES / SS / 1000
ml_f, dv_f = np.meshgrid((np.arange(n_ml * SS) + .5) * step, (np.arange(n_dv * SS) + .5) * step)
ml_c, dv_c = np.meshgrid((np.arange(n_ml) + .5) * RES / 1000, (np.arange(n_dv) + .5) * RES / 1000)
res = []
for im in json.load(open(os.path.join(QP, "project.qpproj")))["images"]:
    f = im["imageName"]; gene = f.split("_")[0]; sec = int(re.search(r"_s(\d+)_", f).group(1))
    seq = load_sequence(os.path.join(QP, "data", str(im["entryID"]), f"ABBA-Transform-{ATLAS}.json"))
    a, b, c = section_plane(seq)
    px = apply(seq, np.c_[ml_f.ravel(), dv_f.ravel(), (a * ml_f + b * dv_f + c).ravel()])
    ch = tifffile.imread(os.path.join(TIF, f)).astype(np.float32)[1] / 255
    expr = map_coordinates(ch, [px[:, 1] - .5, px[:, 0] - .5], order=1, cval=np.nan).reshape(ml_f.shape) \
        .reshape(n_dv, SS, n_ml, SS).mean(axis=(1, 3))
    ap = a * ml_c + b * dv_c + c
    an = map_coordinates(anno, [ap * 1000 / RES - .5, dv_c * 1000 / RES - .5, ml_c * 1000 / RES - .5], order=0, mode="nearest")
    apc = (c + a * n_ml * RES / 2000 + b * n_dv * RES / 2000) * 1000
    np.save(os.path.join(SAVE_DIR, f"{gene}_s{sec}_expr.npy"), expr); np.save(os.path.join(SAVE_DIR, f"{gene}_s{sec}_anno.npy"), an)
    res.append(dict(gene=gene, sec=sec, ap=apc, expr=expr, an=an)); print(f, round(apc), f"valid {np.isfinite(expr).mean():.2f}")
def show(ax, r, vmax, title):
    e = (np.diff(r["an"], axis=0, prepend=r["an"][:1]) != 0) | (np.diff(r["an"], axis=1, prepend=r["an"][:, :1]) != 0)
    ax.imshow(r["expr"], cmap="magma", vmin=0, vmax=vmax, interpolation="nearest")
    ax.imshow(np.ma.masked_where(~e, e), cmap="gray", vmin=0, vmax=1, alpha=.4, interpolation="nearest")
    ax.set_title(title, fontsize=10); ax.axis("off")
genes = ["Rorb", "Etv1", "Stard8", "Otof"]
vm = {g: np.nanpercentile(np.concatenate([r["expr"][np.isfinite(r["expr"]) & (r["an"] > 0)] for r in res if r["gene"] == g]), 99.5) for g in genes}
for g in genes:
    rs = sorted([r for r in res if r["gene"] == g], key=lambda r: r["ap"])
    fig, ax = plt.subplots(1, len(rs), figsize=(3.6 * len(rs), 3))
    for x, r in zip(ax, rs):
        show(x, r, vm[g], f"{g} s{r['sec']}  AP {(BREGMA_CCF - r['ap']) / 1000:+.2f} mm (ccf {r['ap']:.0f} µm)")
    plt.tight_layout(); fig.savefig(os.path.join(SAVE_DIR, f"{g}_all_sections.png"), dpi=150); plt.close(fig)
TG = [2600, 2800, 3000, 3200, 3400]
fig, ax = plt.subplots(4, 5, figsize=(17, 11.5))
for i, g in enumerate(genes):
    for j, t in enumerate(TG):
        r = min([r for r in res if r["gene"] == g], key=lambda r: abs(r["ap"] - t)); x = ax[i, j]
        if abs(r["ap"] - t) > 150:
            x.axis("off"); x.set_title(f"{g}: no section near ccf {t}", fontsize=10); continue
        show(x, r, vm[g], f"{g} s{r['sec']}  AP {(BREGMA_CCF - r['ap']) / 1000:+.2f} mm (ccf {r['ap']:.0f} µm)")
plt.tight_layout(); fig.savefig(os.path.join(SAVE_DIR, "ISH_density_by_AP.png"), dpi=130)
print({k: round(float(v), 3) for k, v in vm.items()})
