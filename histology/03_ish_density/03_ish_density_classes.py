""" Created on 11/05/2026 @author: huijeong

Dense / moderate / diffuse expression areas of the ISH sections, with the same three-level
threshold scheme as the projection density classes. ISH density = fraction of the tissue in a voxel covered by
expressing pixels. Thresholds: absolute (> 0.2 / 0.1 / 0.05) or relative to each section (> 50 / 25 /
10% of its REF_PERCENTILE density in right ORB, same voxel scale), since genes differ in how densely
their cells pack and sections in staining.

ISH density as depth_profiles.py: Allen's expression mask >= MASK_THRESHOLD = expressing pixel,
mapped to the 25 um CCF voxels of each section's ABBA plane; per voxel, counts of expressing and of
tissue pixels. Coarser versions sum those counts in plane (one section has no thickness to sum over):
  100um          blocks of 4 x 4 voxels (100 um, on the CCF grid)
  50um           blocks of 2 x 2 voxels
  25um_avg100um  every 25 um voxel, counts summed over the 4 x 4 window around it (moving)
density = expressing / tissue pixels; NaN where tissue covers less than MIN_TISSUE of the block.

Rows = gene, columns = target CCF AP (sections as depth_profiles.py). Background = 25 um ISH density
(log color scale), outlines = the three classes, yellow dashed = right ORB on the section plane.

Run: python ish_density_classes.py MODE [THRESH], MODE = 100 (default), 50 or 25avg; THRESH = abs (default) or rel

OUTPUT (SAVE_DIR):
  ish_classes_by_AP_{TAG}_{SET}.png   gene x target AP, TAG = 100um, 50um or 25um_avg100um,
                                      SET = 20-10-5 (abs) or rel50-25-10 (rel)
  ish_classes_orb_{TAG}_{SET}.csv     % of right ORB (with tissue) in each class, per gene and section
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi
from scipy.ndimage import map_coordinates

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from abba_utils import apply, load_sequence, section_plane
from allen_utils import BREGMA_CCF, HIST_DIR, RESULTS_DIR, annotation_volume, descendants_mask, structure_tree

QP = os.path.join(HIST_DIR, "qupath_pool")
TIF = os.path.join(HIST_DIR, "ish_pool")
SAVE_DIR = os.path.join(RESULTS_DIR, "ish_density_classes")
os.makedirs(SAVE_DIR, exist_ok=True)
ATLAS = "allen_mouse_10um_java"
RES = 25
SS = 5
SECTIONS = {2600: {"Rorb": 433, "Etv1": 432, "Otof": 422, "Stard8": 424},
            2800: {"Rorb": 425, "Etv1": 424, "Otof": 418, "Stard8": 416},
            3000: {"Rorb": 417, "Etv1": 416, "Otof": 410, "Stard8": 408},
            3200: {"Rorb": 409, "Etv1": 408, "Otof": 406, "Stard8": 400},
            3400: {"Rorb": 401, "Etv1": 400, "Otof": 398}}
GENES = ["Otof", "Stard8", "Rorb", "Etv1"]
MASK_THRESHOLD = 20
MIN_TISSUE = 0.5
MODE = sys.argv[1] if len(sys.argv) > 1 else "100"
# thresholds (argument 2): "abs" = density > 0.2 / 0.1 / 0.05; "rel" = density > 50 / 25 / 10% of the section's
# robust maximum (REF_PERCENTILE of the density in right ORB on that plane, at the same voxel scale)
THRESH = sys.argv[2] if len(sys.argv) > 2 else "abs"
CLASSES = {"abs": {"dense": (0.2, "#ffffff"), "moderate": (0.1, "#4ad66d"), "diffuse": (0.05, "#9be7ff")},
           "rel": {"dense": (0.5, "#ffffff"), "moderate": (0.25, "#4ad66d"), "diffuse": (0.1, "#9be7ff")}}[THRESH]
REF_PERCENTILE = 99.5
TSET = {"abs": "20-10-5", "rel": "rel50-25-10"}[THRESH]
TAG = {"100": "100um", "50": "50um", "25avg": "25um_avg100um"}[MODE]
MARGIN = 12     # crop margin, 25 um voxels


def tissue_mask(ish):
    """tissue vs glass on the inverted ISH channel"""
    s = ndi.gaussian_filter(ish.astype(np.float32), 3)
    glass = np.median(s[s < np.percentile(s, 20)])
    return ndi.binary_opening(s > glass + 6, iterations=2)


def coarse_density(n_d, n_t):
    """density at the scale of MODE from 25 um counts (expressing, tissue pixels)"""
    # d, t = mean counts per 25 um voxel over the window (moving) or block (fixed, back on the 25 um grid)
    if MODE == "25avg":
        d, t = ndi.uniform_filter(n_d, 4, mode="constant"), ndi.uniform_filter(n_t, 4, mode="constant")
    else:
        k = int(MODE) // RES
        ny, nx = (n_d.shape[0] // k) * k, (n_d.shape[1] // k) * k
        up = lambda x: np.pad(np.kron(x[:ny, :nx].reshape(ny // k, k, nx // k, k).mean(axis=(1, 3)), np.ones((k, k))),
                              ((0, n_d.shape[0] - ny), (0, n_d.shape[1] - nx)))
        d, t = up(n_d), up(n_t)
    with np.errstate(invalid="ignore", divide="ignore"):
        dens = d / t
    dens[t / SS ** 2 < MIN_TISSUE] = np.nan
    return dens


anno = annotation_volume(RES)
tree = structure_tree()
n_ap, n_dv, n_ml = anno.shape
midline = n_ml // 2
right_orb = descendants_mask(anno, tree, "ORB")
right_orb[:, :, :midline] = False

entries = {im["imageName"]: im["entryID"] for im in json.load(open(os.path.join(QP, "project.qpproj")))["images"]}
step = RES / SS / 1000
ml_f, dv_f = np.meshgrid((np.arange(n_ml * SS) + .5) * step, (np.arange(n_dv * SS) + .5) * step)
ml_c, dv_c = np.meshgrid((np.arange(n_ml) + .5) * RES / 1000, (np.arange(n_dv) + .5) * RES / 1000)
block = lambda x: x.astype(np.float32).reshape(n_dv, SS, n_ml, SS).sum(axis=(1, 3))

# crop: right hemisphere around ORB over all target slices 
sl = [int(round(t / RES)) for t in SECTIONS]
yy, xx = np.where(right_orb[sl].any(axis=0))
crop = (slice(max(yy.min() - 3 * MARGIN, 0), yy.max() + 2 * MARGIN), slice(midline - MARGIN, xx.max() + 3 * MARGIN))

targets = list(SECTIONS)
fig, axs = plt.subplots(len(GENES), len(targets), figsize=(2.9 * len(targets), 2.6 * len(GENES)))
rows = []
for c, t in enumerate(targets):
    for r, gene in enumerate(GENES):
        ax = axs[r, c]
        ax.set_xticks([])
        ax.set_yticks([])
        if gene not in SECTIONS[t]:
            ax.axis("off")
            continue
        sec = SECTIONS[t][gene]
        fname = next(k for k in entries if k.startswith(f"{gene}_s{sec}_"))
        seq = load_sequence(os.path.join(QP, "data", str(entries[fname]), f"ABBA-Transform-{ATLAS}.json"))
        a, b, c0 = section_plane(seq)
        px = apply(seq, np.c_[ml_f.ravel(), dv_f.ravel(), (a * ml_f + b * dv_f + c0).ravel()])
        ish, mask = tifffile.imread(os.path.join(TIF, fname))
        coords = [px[:, 1] - .5, px[:, 0] - .5]
        inside = (coords[0] >= 0) & (coords[0] < ish.shape[0]) & (coords[1] >= 0) & (coords[1] < ish.shape[1])
        t_px = map_coordinates(tissue_mask(ish).astype(np.uint8), coords, order=0, cval=0).astype(bool) & inside
        d_px = map_coordinates((mask >= MASK_THRESHOLD).astype(np.uint8), coords, order=0, cval=0).astype(bool) & t_px
        n_t, n_d = block(t_px.reshape(ml_f.shape)), block(d_px.reshape(ml_f.shape))
        with np.errstate(invalid="ignore", divide="ignore"):
            fine = n_d / n_t
        fine[n_t / SS ** 2 < MIN_TISSUE] = np.nan
        dens = coarse_density(n_d, n_t)
        ap = a * ml_c + b * dv_c + c0
        vox = (np.rint(ap * 1000 / RES - .5).astype(int).clip(0, n_ap - 1),
               np.rint(dv_c * 1000 / RES - .5).astype(int), np.rint(ml_c * 1000 / RES - .5).astype(int))
        orb_pl, an = right_orb[vox], anno[vox]

        ax.imshow(np.log10(np.clip(fine, 1e-3, 1))[crop], cmap="magma", vmin=-3, vmax=0, interpolation="nearest")
        ed = (np.diff(an, axis=0, prepend=an[:1]) != 0) | (np.diff(an, axis=1, prepend=an[:, :1]) != 0)
        ax.imshow(np.ma.masked_where(~ed[crop], ed[crop]), cmap="gray", vmin=0, vmax=1, alpha=.25,
                  interpolation="nearest")
        ax.contour(orb_pl[crop].astype(float), [.5], colors="#ffd166", linewidths=1.2, linestyles="--")
        row = {"gene": gene, "section": sec, "target": t}
        m = orb_pl & np.isfinite(dens)
        ref = np.nanpercentile(dens[m], REF_PERCENTILE) if THRESH == "rel" and m.any() else 1
        row["ref_density"] = round(float(ref), 3)
        for name, (frac, col) in CLASSES.items():
            thr = frac * ref
            z = np.nan_to_num(dens) > thr
            if z[crop].any():
                ax.contour(z[crop].astype(float), [.5], colors=col, linewidths=1.1)
            row[name] = round(100 * float(np.mean(dens[m] > thr)), 1) if m.any() else np.nan
        row["mean_density"] = round(float(np.nanmean(dens[m])), 3) if m.any() else np.nan
        rows.append(row)
        ax.set_title((f"ccf {t} (AP {(BREGMA_CCF - t) / 1000:+.1f} mm)\n" if r == 0 else "") + f"s{sec}", fontsize=9)
        print(row)
for r, gene in enumerate(GENES):
    axs[r, 0].set_ylabel(gene, fontsize=11)

unit = " x section max" if THRESH == "rel" else ""
handles = [plt.Line2D([], [], color=col, lw=2, label=f"{name} (> {thr:g}{unit})") for name, (thr, col) in CLASSES.items()][::-1]
handles.append(plt.Line2D([], [], color="#ffd166", lw=1.2, ls="--", label="right ORB"))
fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=10, bbox_to_anchor=(.5, -.02),
           facecolor="0.15", edgecolor="0.15", labelcolor="white")
sm = plt.cm.ScalarMappable(cmap="magma", norm=matplotlib.colors.Normalize(-3, 0))
cb = fig.colorbar(sm, ax=axs, shrink=.4, pad=.01, ticks=[-3, -2, -1, 0])
cb.ax.set_yticklabels(["0.001", "0.01", "0.1", "1"])
cb.set_label("ISH density (25 um)")
scale = {"100": "100 um blocks", "50": "50 um blocks", "25avg": "25 um voxels, 100 um in-plane moving sum"}[MODE]
what = ("relative thresholds (> 50, 25, 10% of each section's robust max in right ORB)" if THRESH == "rel"
        else "absolute thresholds (> 0.2, 0.1, 0.05)")
fig.suptitle(f"ISH expression classes on {scale}, {what}", fontsize=12, y=1.0)
fig.savefig(os.path.join(SAVE_DIR, f"ish_classes_by_AP_{TAG}_{TSET}.png"), dpi=130, bbox_inches="tight")
plt.close(fig)
pd.DataFrame(rows).to_csv(os.path.join(SAVE_DIR, f"ish_classes_orb_{TAG}_{TSET}.csv"), index=False)
print(f"saved to {SAVE_DIR}")
