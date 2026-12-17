""" Created on 12/07/2026 @author: huijeong

ISH expression classes on each section: for each gene, rows = target AP (sections as
depth_profiles.py), columns = dense / moderate / diffuse expression (black = detected, white = not)
and the ISH density map before thresholding. One ISH experiment per gene, so detected vs not instead
of a count.

ISH density as ish_density_classes.py: Allen's expression mask >= MASK_THRESHOLD = expressing pixel,
mapped to the 25 um CCF voxels of each section's ABBA plane, counts of expressing and tissue pixels
summed in 2 x 2 blocks (50 um, as the 50 um connectivity volumes); density = expressing / tissue
pixels, NaN (gray) where tissue covers less than MIN_TISSUE of the block. Unlike the connectivity
maps, each section is its own (slightly tilted) ABBA plane: there is no volume to cut a common slice from.
Thresholds (argument): "abs" = density > 0.2 / 0.1 / 0.05 (as the projection classes); "rel" = > 50 / 25
/ 10% of the section's REF_PERCENTILE density in right ORBm + ORBvl.
Shown in right ORB on the section plane; thick black outline = ORBm + ORBvl.

Run: python ish_class_map.py [abs|rel]

OUTPUT (SAVE_DIR):
  ish_class_map_{gene}_50um_{SET}.png    SET = 20-10-5 (abs) or rel50-25-10 (rel)
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import tifffile
from scipy import ndimage as ndi
from scipy.ndimage import map_coordinates

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from abba_utils import apply, load_sequence, section_plane
from allen_utils import HIST_DIR, RESULTS_DIR, annotation_volume, descendants_mask, structure_tree

QP = os.path.join(HIST_DIR, "qupath_pool")
TIF = os.path.join(HIST_DIR, "ish_pool")
SAVE_DIR = os.path.join(RESULTS_DIR, "ish_class_map")
os.makedirs(SAVE_DIR, exist_ok=True)
ATLAS = "allen_mouse_10um_java"
RES = 25
SS = 5
BLOCK = 2       # 2 x 2 voxels of 25 um = 50 um
SECTIONS = {2600: {"Rorb": 433, "Etv1": 432, "Otof": 422, "Stard8": 424},
            2800: {"Rorb": 425, "Etv1": 424, "Otof": 418, "Stard8": 416},
            3000: {"Rorb": 417, "Etv1": 416, "Otof": 410, "Stard8": 408},
            3200: {"Rorb": 409, "Etv1": 408, "Otof": 406, "Stard8": 400},
            3400: {"Rorb": 401, "Etv1": 400, "Otof": 398}}
GENES = ["Otof", "Stard8", "Rorb", "Etv1"]
MASK_THRESHOLD = 20
MIN_TISSUE = 0.5
REF_PERCENTILE = 99.5
THRESH = sys.argv[1] if len(sys.argv) > 1 else "abs"
CLASSES = {"abs": {"dense": 0.2, "moderate": 0.1, "diffuse": 0.05},
           "rel": {"dense": 0.5, "moderate": 0.25, "diffuse": 0.1}}[THRESH]
TSET = {"abs": "20-10-5", "rel": "rel50-25-10"}[THRESH]


def tissue_mask(ish):
    """tissue vs glass on the inverted ISH channel"""
    s = ndi.gaussian_filter(ish.astype(np.float32), 3)
    glass = np.median(s[s < np.percentile(s, 20)])
    return ndi.binary_opening(s > glass + 6, iterations=2)


def block_density(n_d, n_t):
    """density on BLOCK x BLOCK blocks of the CCF grid, back on the 25 um grid"""
    ny, nx = (n_d.shape[0] // BLOCK) * BLOCK, (n_d.shape[1] // BLOCK) * BLOCK
    up = lambda x: np.pad(np.kron(x[:ny, :nx].reshape(ny // BLOCK, BLOCK, nx // BLOCK, BLOCK).sum(axis=(1, 3)),
                                  np.ones((BLOCK, BLOCK))), ((0, n_d.shape[0] - ny), (0, n_d.shape[1] - nx)))
    d, t = up(n_d), up(n_t)
    with np.errstate(invalid="ignore", divide="ignore"):
        dens = d / t
    dens[t / (SS * BLOCK) ** 2 < MIN_TISSUE] = np.nan
    return dens


anno = annotation_volume(RES)
tree = structure_tree()
n_ap, n_dv, n_ml = anno.shape
midline = n_ml // 2
right = np.zeros(anno.shape, bool)
right[:, :, midline:] = True
orb = descendants_mask(anno, tree, "ORB") & right
ofc = (descendants_mask(anno, tree, "ORBm") | descendants_mask(anno, tree, "ORBvl")) & right

entries = {im["imageName"]: im["entryID"] for im in json.load(open(os.path.join(QP, "project.qpproj")))["images"]}
step = RES / SS / 1000
ml_f, dv_f = np.meshgrid((np.arange(n_ml * SS) + .5) * step, (np.arange(n_dv * SS) + .5) * step)
ml_c, dv_c = np.meshgrid((np.arange(n_ml) + .5) * RES / 1000, (np.arange(n_dv) + .5) * RES / 1000)
block = lambda x: x.astype(np.float32).reshape(n_dv, SS, n_ml, SS).sum(axis=(1, 3))

cmap_bin = matplotlib.colors.ListedColormap(["white", "black"])
cmap_bin.set_bad((0, 0, 0, 0))
cmap_d = plt.get_cmap("magma").copy()
cmap_d.set_bad((0, 0, 0, 0))


def panel(ax, img, vox, cmap, vmin, vmax):
    orb_pl = orb[vox]
    yy, xx = np.where(orb_pl)
    cr = (slice(yy.min() - 10, yy.max() + 11), slice(xx.min() - 10, xx.max() + 11))
    ax.imshow(np.ma.masked_where(~orb_pl, img)[cr], cmap=cmap, vmin=vmin, vmax=vmax, interpolation="nearest")
    no_tissue = orb_pl & ~np.isfinite(img)
    ax.imshow(np.ma.masked_where(~no_tissue, no_tissue)[cr], cmap=matplotlib.colors.ListedColormap(["0.75"]),
              interpolation="nearest")
    an = anno[vox][cr]
    ed = (np.diff(an, axis=0, prepend=an[:1]) != 0) | (np.diff(an, axis=1, prepend=an[:, :1]) != 0)
    ax.imshow(np.ma.masked_where(~ed, ed), cmap="gray_r", vmin=0, vmax=1, alpha=.2, interpolation="nearest")
    ax.contour(ofc[vox][cr].astype(float), [.5], colors="tab:cyan" if cmap is cmap_d else "tab:red", linewidths=1.4)
    ax.axis("off")


for gene in GENES:
    targets = [t for t in SECTIONS if gene in SECTIONS[t]]
    fig, axs = plt.subplots(len(targets), len(CLASSES) + 1, figsize=(3.4 * (len(CLASSES) + 1), 2.9 * len(targets)),
                            squeeze=False)
    for r, t in enumerate(targets):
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
        dens = block_density(block(d_px.reshape(ml_f.shape)), block(t_px.reshape(ml_f.shape)))
        ap = a * ml_c + b * dv_c + c0
        vox = (np.rint(ap * 1000 / RES - .5).astype(int).clip(0, n_ap - 1),
               np.rint(dv_c * 1000 / RES - .5).astype(int), np.rint(ml_c * 1000 / RES - .5).astype(int))
        ref = np.nanpercentile(dens[ofc[vox]], REF_PERCENTILE) if THRESH == "rel" else 1
        for c, (cls, frac) in enumerate(CLASSES.items()):
            det = np.where(np.isfinite(dens), (dens > frac * ref).astype(float), np.nan)
            panel(axs[r, c], det, vox, cmap_bin, 0, 1)
            if r == 0:
                axs[r, c].set_title(f"{cls} (density > {frac:g}{' x section max' if THRESH == 'rel' else ''})",
                                    fontsize=10)
        panel(axs[r, -1], dens, vox, cmap_d, 0, max(np.nanpercentile(dens[ofc[vox]], REF_PERCENTILE), 1e-3))
        axs[r, -1].text(1.02, .5, f"0-{np.nanpercentile(dens[ofc[vox]], REF_PERCENTILE):.2f}",
                        transform=axs[r, -1].transAxes, rotation=90, va="center", fontsize=8)
        if r == 0:
            axs[r, -1].set_title("ISH density (no threshold)", fontsize=10)
        axs[r, 0].text(-.05, .5, f"ccf {t}\ns{sec}", transform=axs[r, 0].transAxes, rotation=90, ha="right",
                       va="center")
        print(f"{gene} s{sec}: section max (99.5th pct in ORBm + ORBvl) = {np.nanpercentile(dens[ofc[vox]], REF_PERCENTILE):.3f}")
    fig.suptitle(f"{gene} ISH, 50 um blocks on each section's ABBA plane, right ORB; black = detected, white = not, "
                 f"gray = no tissue;\noutline = ORBm + ORBvl; density map scaled 0 to each section's 99.5th pct "
                 f"in ORBm + ORBvl (number at right)", fontsize=10)
    fig.savefig(os.path.join(SAVE_DIR, f"ish_class_map_{gene}_50um_{TSET}.png"), dpi=130, bbox_inches="tight")
    plt.close(fig)
print(f"saved to {SAVE_DIR}")
