""" Created on 12/07/2026 @author: huijeong

Mean projection map of the MD / AM experiments (select_md_am_experiments.py: MD + AM >= 50% of the
injection, nothing outside thalamus, mOFC + vlOFC density >= 0.005) in right OFC, on coronal CCF slices
of the Allen 50 um volumes (the resolution used by ish_category_projection.py).

Each experiment is divided by its own REF_PERCENTILE density in right ORBm + ORBvl on these slices and
clipped to 0-1 (as connectivity_density_by_AP.py), so every experiment counts equally whatever its
absolute strength; the maps are then averaged. Left injections are mirrored.

Rows = target APs (the same coronal slice for every experiment), columns = experiment group:
  all = every selected experiment, MD = MD >= 50% of the injection, AM = AM >= 50% (allen_utils.mdam_groups).
Shown in right ORB; thick black outline = ORBm + ORBvl (mOFC + vlOFC), the regions analyzed; ORBl
is shown for context.

OUTPUT (SAVE_DIR):
  projection_mean_map_50um.png    target AP (rows) x group (all, MD, AM)
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from allen_utils import mdam_groups, RESULTS_DIR, annotation_volume, descendants_mask, projection_volumes, structure_tree

SAVE_DIR = os.path.join(RESULTS_DIR, "projection_mean_map")
os.makedirs(SAVE_DIR, exist_ok=True)
RES = 50
TARGETS = [2600, 2800, 3000, 3200, 3400]     # CCF AP, um
REF_PERCENTILE = 99.5     # density of right ORBm + ORBvl that maps to 1 (as connectivity_density_by_AP.py)

sel = pd.read_csv(os.path.join(RESULTS_DIR, "experiment_selection", "md_am_experiments.csv"))
GROUPS = {"all": list(sel.experiment)}
GROUPS.update({g: list(exps) for g, exps in mdam_groups(50).items() if g in ("MD", "AM")})

anno = annotation_volume(RES)
tree = structure_tree()
midline = anno.shape[2] // 2
right = np.zeros(anno.shape, bool)
right[:, :, midline:] = True
orb = descendants_mask(anno, tree, "ORB") & right
ofc = (descendants_mask(anno, tree, "ORBm") | descendants_mask(anno, tree, "ORBvl")) & right
idx = {t: int(round(t / RES)) for t in TARGETS}

norm = {}
for e, side in zip(sel.experiment, sel.injected):
    pd_vol, mask = projection_volumes(e, RES)
    if side == "left":
        pd_vol, mask = pd_vol[:, :, ::-1], mask[:, :, ::-1]
    sl = {t: np.where(mask[i] > 0, pd_vol[i], np.nan) for t, i in idx.items()}
    scale = np.nanpercentile(np.concatenate([sl[t][ofc[i]] for t, i in idx.items()]), REF_PERCENTILE)
    norm[e] = {t: np.clip(sl[t] / scale, 0, 1) for t in TARGETS}
    print(f"exp {e} ({side}): 1 = {scale:.3f}")


def panel(ax, img, i, cmap, vmin, vmax):
    orb_sl, ofc_sl = orb[i], ofc[i]
    yy, xx = np.where(orb_sl)
    cr = (slice(yy.min() - 5, yy.max() + 6), slice(xx.min() - 5, xx.max() + 6))
    ax.imshow(np.ma.masked_where(~orb_sl[cr], img[cr]), cmap=cmap, vmin=vmin, vmax=vmax, interpolation="nearest")
    an = anno[i][cr]
    ed = (np.diff(an, axis=0, prepend=an[:1]) != 0) | (np.diff(an, axis=1, prepend=an[:, :1]) != 0)
    ax.imshow(np.ma.masked_where(~ed, ed), cmap="gray_r", vmin=0, vmax=1, alpha=.2, interpolation="nearest")
    ax.contour(ofc_sl[cr].astype(float), [.5], colors="k", linewidths=1.4)
    ax.axis("off")


fig, axs = plt.subplots(len(TARGETS), len(GROUPS), figsize=(3.4 * len(GROUPS), 2.9 * len(TARGETS)), squeeze=False)
for c, (group, es) in enumerate(GROUPS.items()):
    for r, (t, i) in enumerate(idx.items()):
        mean = np.nanmean([norm[e][t] for e in es], axis=0)
        panel(axs[r, c], mean, i, "magma", 0, 1)
        if c == 0:
            axs[r, 0].text(-.05, .5, f"ccf {i * RES}", transform=axs[r, 0].transAxes, rotation=90, ha="right", va="center")
    axs[0, c].set_title(f"{group} (n = {len(es)})", fontsize=11)
cb = fig.colorbar(plt.cm.ScalarMappable(cmap="magma", norm=matplotlib.colors.Normalize(0, 1)), ax=axs,
                  shrink=.5, pad=.02, location="bottom")
cb.set_label(f"mean of normalized maps (density / own {REF_PERCENTILE:g}th pct in ORBm + ORBvl)")
fig.suptitle(f"MD / AM projection to right OFC, {RES} um coronal CCF slices; black outline = ORBm + ORBvl", fontsize=11,
             y=axs[0, 0].get_position().y1 + 0.03)
fig.savefig(os.path.join(SAVE_DIR, f"projection_mean_map_{RES}um.png"), dpi=130, bbox_inches="tight")
plt.close(fig)
print({g: len(v) for g, v in GROUPS.items()})
print(f"saved to {SAVE_DIR}")
