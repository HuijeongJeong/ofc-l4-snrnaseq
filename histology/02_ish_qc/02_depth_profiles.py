""" Created on 10/30/2026 @author: huijeong

Compare MD projections with ISH layer markers by cortical depth, separately for ORBm, ORBl, ORBvl
and all ORB, at the target CCF APs, on the injected (right) side.

ISH density: Allen's expression mask (TIFF ch2) is binarized (value >= MASK_THRESHOLD) and mapped to
the CCF grid with the ABBA transform (nearest sampling); density per 25 um voxel = detected pixels /
tissue pixels. Tissue comes from the ISH channel; voxels with less than MIN_TISSUE tissue are NaN.
Each gene curve is one section (rule: nearest section to the target within 100 um).

Connectivity: projection density in the slices within WINDOW_UM of the target (every 50 um; left
injections mirrored). An experiment enters a region if at least MIN_AREA of that region has density
> MIN_DENSITY on the target slices. Curves are normalized to their own peak, then mean +/- SEM.

Depth: proportional depth from compute_cortical_depth.py. Voxels with path length > MAX_THICK_UM are
dropped (streamlines that wandered). Gray lines: atlas layer borders of that region.

RUN FIRST: 01_compute_cortical_depth.py

OUTPUT (SAVE_DIR):
  {gene}_s{section}_density.npy     ISH density on the CCF DV x ML grid of the section plane
  tissue_qc.png                     tissue mask and detected signal per section
  depth_curves_by_region_AP.png     regions x AP: gene curves + connectivity mean +/- SEM
  depth_heatmap_connectivity.png    connectivity depth x AP (50 um steps) per region, gene peaks on top
  inclusion.csv                     % of region above MIN_DENSITY per experiment, included or not
  peak_depths.csv                   peak depth of every curve
  curves.npz                        all curves
"""
import json
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi
from scipy.interpolate import RBFInterpolator
from scipy.ndimage import map_coordinates

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from allen_utils import (BREGMA_CCF, CACHE_DIR, HIST_DIR, RESULTS_DIR, annotation_volume, descendants_mask,
                         projection_volumes, structure_tree)

QP = os.path.join(HIST_DIR, "qupath_pool")
TIF = os.path.join(HIST_DIR, "ish_pool")
SAVE_DIR = os.path.join(RESULTS_DIR, "depth_profiles")
os.makedirs(SAVE_DIR, exist_ok=True)
ATLAS = "allen_mouse_10um_java"
RES = 25
SS = 5
GENES = {"Otof": "#2166ac", "Stard8": "#35978f", "Rorb": "#d6302a", "Etv1": "#e08a1e"}
# target CCF AP: gene -> section (nearest within 100 um)
SECTIONS = {2600: {"Rorb": 433, "Etv1": 432, "Otof": 422, "Stard8": 424},
            2800: {"Rorb": 425, "Etv1": 424, "Otof": 418, "Stard8": 416},
            3000: {"Rorb": 417, "Etv1": 416, "Otof": 410, "Stard8": 408},
            3200: {"Rorb": 409, "Etv1": 408, "Otof": 406, "Stard8": 400},
            3400: {"Rorb": 401, "Etv1": 400, "Otof": 398}}
EXPS = {168300739: "Grik4", 116904684: "Gal", 294356922: "Slc17a6", 278400363: "Ppp1r17",
        168301446: "Grik4", 553747363: "Slc17a6 (EGFP)", 558697990: "Foxp2"}   # 272970747 excluded: OFC not top target
REGIONS = ["ORBm", "ORBl", "ORBvl", "ORB"]
MASK_THRESHOLD = 20
MIN_TISSUE = 0.5
MIN_DENSITY, MIN_AREA = 0.05, 0.10
WINDOW_UM = 100
N_BINS = 20
MIN_VOX_BIN = 20
MAX_THICK_UM = 2500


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


anno = annotation_volume(RES)
tree = structure_tree()
n_ap, n_dv, n_ml = anno.shape
midline = n_ml // 2
depth = np.load(os.path.join(CACHE_DIR, "depth_prop_25.npy"))
thick = np.load(os.path.join(CACHE_DIR, "depth_thick_25.npy"))
depth[~(thick <= MAX_THICK_UM)] = np.nan
print(f"depth valid in right ORB: {np.isfinite(depth).sum()} voxels")
reg_mask = {r: descendants_mask(anno, tree, r) for r in REGIONS}
for m in reg_mask.values():
    m[:, :, :midline] = False
bins = np.linspace(0, 1, N_BINS + 1)
centers = (bins[:-1] + bins[1:]) / 2


def curve(values, d):
    """mean of values in each depth bin, NaN if too few voxels"""
    ok = np.isfinite(values) & np.isfinite(d)
    idx = np.clip(np.digitize(d[ok], bins) - 1, 0, N_BINS - 1)
    n = np.bincount(idx, minlength=N_BINS)
    with np.errstate(invalid="ignore", divide="ignore"):
        c = np.bincount(idx, weights=values[ok], minlength=N_BINS) / n
    c[n < MIN_VOX_BIN] = np.nan
    return c


def norm(c):
    return c / np.nanmax(c) if np.isfinite(c).any() and np.nanmax(c) > 0 else c * np.nan


def tissue_mask(ish):
    """tissue vs glass on the inverted ISH channel"""
    s = ndi.gaussian_filter(ish.astype(np.float32), 3)
    glass = np.median(s[s < np.percentile(s, 20)])
    return ndi.binary_opening(s > glass + 6, iterations=2)


# ---- ISH curves ----
entries = {im["imageName"]: im["entryID"] for im in json.load(open(os.path.join(QP, "project.qpproj")))["images"]}
step = RES / SS / 1000
ml_f, dv_f = np.meshgrid((np.arange(n_ml * SS) + .5) * step, (np.arange(n_dv * SS) + .5) * step)
ml_c, dv_c = np.meshgrid((np.arange(n_ml) + .5) * RES / 1000, (np.arange(n_dv) + .5) * RES / 1000)
gene_curves, peaks, qc = {}, [], []
for t, secs in SECTIONS.items():
    for gene, sec in secs.items():
        fname = next(k for k in entries if k.startswith(f"{gene}_s{sec}_"))
        seq = load_sequence(os.path.join(QP, "data", str(entries[fname]), f"ABBA-Transform-{ATLAS}.json"))
        a, b, c = section_plane(seq)
        px = apply(seq, np.c_[ml_f.ravel(), dv_f.ravel(), (a * ml_f + b * dv_f + c).ravel()])
        ish, mask = tifffile.imread(os.path.join(TIF, fname))
        tissue = tissue_mask(ish)
        coords = [px[:, 1] - .5, px[:, 0] - .5]
        inside = (coords[0] >= 0) & (coords[0] < ish.shape[0]) & (coords[1] >= 0) & (coords[1] < ish.shape[1])
        t_px = map_coordinates(tissue.astype(np.uint8), coords, order=0, cval=0).astype(bool) & inside
        d_px = map_coordinates((mask >= MASK_THRESHOLD).astype(np.uint8), coords, order=0, cval=0).astype(bool) & t_px
        block = lambda x: x.astype(np.float32).reshape(n_dv, SS, n_ml, SS).sum(axis=(1, 3))
        n_t = block(t_px)
        dens = block(d_px) / np.where(n_t > 0, n_t, np.nan)
        dens[n_t / SS ** 2 < MIN_TISSUE] = np.nan
        np.save(os.path.join(SAVE_DIR, f"{gene}_s{sec}_density.npy"), dens)
        ap = a * ml_c + b * dv_c + c
        vox = (np.rint(ap * 1000 / RES - .5).astype(int).clip(0, n_ap - 1),
               np.rint(dv_c * 1000 / RES - .5).astype(int), np.rint(ml_c * 1000 / RES - .5).astype(int))
        d_sl, an = depth[vox], anno[vox]
        orb_right = reg_mask["ORB"][vox]
        for r in REGIONS:
            m = reg_mask[r][vox]
            cv = curve(np.where(m, dens, np.nan), d_sl)
            gene_curves[(r, t, gene)] = cv
            if np.isfinite(cv).any():
                peaks.append({"region": r, "target": t, "curve": gene, "section": sec,
                              "peak_depth": centers[np.nanargmax(cv)], "voxels": int((m & np.isfinite(dens)).sum())})
        tissue_pct = 100 * np.isfinite(dens[orb_right]).mean()
        print(f"{gene} s{sec} (target {t}): right ORB voxels with tissue {tissue_pct:.1f}%, "
              f"mean density {np.nanmean(dens[orb_right]):.3f}")
        qc.append((gene, sec, t, dens, an, tissue_pct))

fig, axs = plt.subplots(4, 5, figsize=(17, 11))
order = {g: i for i, g in enumerate(GENES)}
for ax in axs.ravel():
    ax.axis("off")
for gene, sec, t, dens, an, tissue_pct in qc:
    ax = axs[order[gene], list(SECTIONS).index(t)]
    edges = (np.diff(an, axis=0, prepend=an[:1]) != 0) | (np.diff(an, axis=1, prepend=an[:, :1]) != 0)
    rgb = np.ones(dens.shape + (3,)) * .75       # gray = no tissue
    rgb[np.isfinite(dens)] = 0
    k = np.nan_to_num(dens) > 0
    rgb[k, 0] = np.clip(np.nan_to_num(dens)[k] * 4, .2, 1)
    rgb[k, 1] = rgb[k, 2] = 0
    ax.imshow(rgb, interpolation="nearest")
    ax.imshow(np.ma.masked_where(~edges, edges), cmap="gray", vmin=0, vmax=1, alpha=.45, interpolation="nearest")
    ax.set_title(f"{gene} s{sec}  target {t}  (right ORB tissue {tissue_pct:.0f}%)", fontsize=9)
plt.tight_layout()
fig.savefig(os.path.join(SAVE_DIR, "tissue_qc.png"), dpi=120)
plt.close(fig)

# ---- connectivity curves ----
sl_idx = {t: [int(round((t + o) / RES)) for o in range(-WINDOW_UM, WINDOW_UM + 1, 50)] for t in SECTIONS}
heat_ap = list(range(2500, 3501, 50))
orb = descendants_mask(anno, tree, "ORB")
target_sl = [int(round(t / RES)) for t in SECTIONS]
exp_curves, heat, rows = {}, {}, []
for e, line in EXPS.items():
    pd_vol, mask = projection_volumes(e, RES)
    if pd_vol[:, :, midline:][orb[:, :, midline:]].sum() < pd_vol[:, :, :midline][orb[:, :, :midline]].sum():
        pd_vol, mask = pd_vol[:, :, ::-1], mask[:, :, ::-1]
    vol = np.where(mask > 0, pd_vol, np.nan)
    for r in REGIONS:
        v = vol[target_sl][reg_mask[r][target_sl]]
        area = float(np.mean(v[np.isfinite(v)] > MIN_DENSITY))
        rows.append({"experiment": e, "line": line, "region": r, "pct_above": round(100 * area, 1), "included": area >= MIN_AREA})
        for t, idx in sl_idx.items():
            exp_curves[(r, t, e)] = curve(vol[idx][reg_mask[r][idx]], depth[idx][reg_mask[r][idx]])
        for ap in heat_ap:
            i = int(round(ap / RES))
            heat[(r, ap, e)] = norm(curve(vol[i][reg_mask[r][i]], depth[i][reg_mask[r][i]]))
incl = pd.DataFrame(rows)
incl.to_csv(os.path.join(SAVE_DIR, "inclusion.csv"), index=False)
print(incl.pivot(index="experiment", columns="region", values="pct_above")[REGIONS])
members = {r: list(incl[(incl.region == r) & incl.included].experiment) for r in REGIONS}
print({r: len(v) for r, v in members.items()})

# layer borders per region, from the atlas
layer_ids = lambda r, l: [k for k, v in tree.items() if v["acronym"] in
                          ([x + l for x in ("ORBm", "ORBl", "ORBvl")] if r == "ORB" else [r + l])]
sel = np.zeros(anno.shape, bool)
sel[min(sl_idx[2600]):max(sl_idx[3400]) + 1] = True
borders = {}
for r in REGIONS:
    borders[r] = []
    for a_, b_ in (("1", "2/3"), ("2/3", "5"), ("5", "6a")):
        da = depth[np.isin(anno, layer_ids(r, a_)) & sel]
        db = depth[np.isin(anno, layer_ids(r, b_)) & sel]
        borders[r].append((np.nanpercentile(da, 90) + np.nanpercentile(db, 10)) / 2)

# ---- figures ----
targets = list(SECTIONS)
label = lambda r: "all ORB" if r == "ORB" else r
fig, axs = plt.subplots(len(REGIONS), len(targets), figsize=(3.3 * len(targets), 2.5 * len(REGIONS)), sharex=True, sharey=True)
for i, r in enumerate(REGIONS):
    for j, t in enumerate(targets):
        ax = axs[i, j]
        for x in borders[r]:
            ax.axvline(x, color="0.8", lw=.8)
        cs = np.array([norm(exp_curves[(r, t, e)]) for e in members[r]]) if members[r] else np.zeros((0, N_BINS))
        cs = cs[np.isfinite(cs).any(axis=1)] if len(cs) else cs
        if len(cs):
            n = np.sum(np.isfinite(cs), axis=0)
            m = np.nanmean(cs, axis=0)
            sem = np.nanstd(cs, axis=0, ddof=1) / np.sqrt(n) if len(cs) > 1 else np.zeros(N_BINS)
            ax.fill_between(centers, m - sem, m + sem, color="k", alpha=.2, lw=0)
            ax.plot(centers, m, color="k", lw=2, label="MD axons")
            peaks.append({"region": r, "target": t, "curve": "MD mean", "section": len(cs),
                          "peak_depth": centers[np.nanargmax(m)], "voxels": np.nan})
            for e in members[r]:
                c_ = norm(exp_curves[(r, t, e)])
                if np.isfinite(c_).any():
                    peaks.append({"region": r, "target": t, "curve": f"exp{e}", "section": np.nan,
                                  "peak_depth": centers[np.nanargmax(c_)], "voxels": np.nan})
        for g, col in GENES.items():
            if (r, t, g) in gene_curves:
                ax.plot(centers, norm(gene_curves[(r, t, g)]), color=col, lw=1.3, label=g)
        ax.set_title(f"{label(r)}, ccf {t} (+{(BREGMA_CCF - t) / 1000:.1f} mm), n={len(cs)}", fontsize=9)
        ax.set_ylim(0, 1.15)
        ax.set_xlim(0, 1)
        if j == 0:
            ax.set_ylabel("density (norm.)")
        if i == len(REGIONS) - 1:
            ax.set_xlabel("depth (pia 0, white matter 1)")
axs[0, 0].legend(fontsize=7, frameon=False, loc="upper right")
plt.tight_layout()
fig.savefig(os.path.join(SAVE_DIR, "depth_curves_by_region_AP.png"), dpi=160)
plt.close(fig)

fig, axs = plt.subplots(1, len(REGIONS), figsize=(4.4 * len(REGIONS), 4.4), sharey=True)
for ax, r in zip(axs, REGIONS):
    if members[r]:
        h = np.array([np.nanmean([heat[(r, ap, e)] for e in members[r]], axis=0) for ap in heat_ap])
        ax.imshow(h, aspect="auto", cmap="magma", vmin=0, vmax=1, interpolation="nearest",
                  extent=[0, 1, heat_ap[-1] + 25, heat_ap[0] - 25])
    for x in borders[r]:
        ax.axvline(x, color="w", lw=.6, alpha=.6)
    for g, col in GENES.items():
        for t in targets:
            if (r, t, g) in gene_curves and np.isfinite(gene_curves[(r, t, g)]).any():
                ax.plot(centers[np.nanargmax(gene_curves[(r, t, g)])], t, "o", color=col, mec="w", ms=7,
                        label=g if t == targets[0] else None)
    ax.set_title(f"{label(r)} (n={len(members[r])})", fontsize=10)
    ax.set_xlabel("depth (pia 0, white matter 1)")
axs[0].set_ylabel("CCF AP (um)")
axs[-1].legend(fontsize=7, loc="lower right")
plt.tight_layout()
fig.savefig(os.path.join(SAVE_DIR, "depth_heatmap_connectivity.png"), dpi=160)
plt.close(fig)

pd.DataFrame(peaks).to_csv(os.path.join(SAVE_DIR, "peak_depths.csv"), index=False)
np.savez_compressed(os.path.join(SAVE_DIR, "curves.npz"), centers=centers,
                    **{f"{r}_{t}_{g}": v for (r, t, g), v in gene_curves.items()},
                    **{f"{r}_{t}_exp{e}": v for (r, t, e), v in exp_curves.items()})
print("borders", {k: np.round(v, 2) for k, v in borders.items()})
print(f"saved to {SAVE_DIR}")
