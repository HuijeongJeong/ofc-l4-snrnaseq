""" Created on 10/30/2026 @author: huijeong

Projection density of the MD / AM experiments at the target CCF APs (experiments from
select_md_am_experiments.py: MD + AM >= 50% of the injection, nothing outside thalamus, enough
signal in mOFC + vlOFC), sorted by MD + AM, high to low:
rows = target AP, columns = experiment, last column = mean of the normalized maps.

Exact coronal slices of the 25 um volumes, NaN where data_mask = 0. Experiments injected on the
left are mirrored so that all are on the right before averaging (side = hemisphere with more OFC
signal). OFC here is ORBm + ORBvl (mOFC + vlOFC, cyan outline); ORBl (lOFC) is not used. Each
experiment is divided by its own REF_PERCENTILE density in right OFC on the target
AP slices (a robust maximum) and clipped to 0-1, and every panel uses the same 0-1 color scale.
So brightness shows the spatial pattern relative to each experiment's own OFC peak, not absolute
projection strength: weak experiments are scaled up, noise included.

OUTPUT (SAVE_DIR):
  connectivity_density_by_AP_mdam.png    AP x experiment + mean of normalized maps
  exp{ID}_AP{t}_pd.npy              raw density slice (DV x ML), mirrored to the right if needed
  norm_mean_AP{t}_pd.npy            mean of the normalized maps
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
from allen_utils import mdam_groups, BREGMA_CCF, RESULTS_DIR, annotation_volume, descendants_mask, projection_volumes, structure_tree

# experiments from select_md_am_experiments.py, split into MD (MD >= 50%), AM (AM >= 50%) and mixed;
# one figure per group, sorted by % MD / % AM / % MD + AM, high to low
GROUPS = mdam_groups(50)
EXPS = {e: lab for g in GROUPS.values() for e, lab in g.items()}
TARGETS = [2600, 2800, 3000, 3200, 3400]    # CCF AP, um
RES = 25
REF_PERCENTILE = 99.5     # density of right OFC (ORBm + ORBvl) that maps to 1

SAVE_DIR = os.path.join(RESULTS_DIR, "connectivity_density")
os.makedirs(SAVE_DIR, exist_ok=True)

anno = annotation_volume(RES)
tree = structure_tree()
ofc = descendants_mask(anno, tree, "ORBm") | descendants_mask(anno, tree, "ORBvl")
midline = anno.shape[2] // 2

slices = {}
for e in EXPS:
    pd_vol, mask = projection_volumes(e, RES)
    assert pd_vol.shape == anno.shape == mask.shape, (pd_vol.shape, mask.shape, anno.shape)
    right = pd_vol[:, :, midline:][ofc[:, :, midline:]].sum() > pd_vol[:, :, :midline][ofc[:, :, :midline]].sum()
    slices[e] = {}
    for t in TARGETS:
        i = int(round(t / RES))
        sl = np.where(mask[i] > 0, pd_vol[i], np.nan)
        slices[e][t] = sl if right else sl[:, ::-1]
        np.save(os.path.join(SAVE_DIR, f"exp{e}_AP{t}_pd.npy"), slices[e][t])
    print(f"exp {e} {EXPS[e]!r}: injected {'right' if right else 'left (mirrored)'}")
# normalize each experiment to its own OFC peak
right_ofc = ofc.copy()
right_ofc[:, :, :midline] = False
ofc_vals = {e: np.concatenate([slices[e][t][right_ofc[int(round(t / RES))]] for t in TARGETS]) for e in EXPS}
scale = {e: np.nanpercentile(ofc_vals[e], REF_PERCENTILE) for e in EXPS}
norm = {e: {t: np.clip(slices[e][t] / scale[e], 0, 1) for t in TARGETS} for e in EXPS}
norm_mean = {t: np.nanmean([norm[e][t] for e in EXPS], axis=0) for t in TARGETS}


def show(ax, sl, an, ofc_sl, vmax):
    edges = (np.diff(an, axis=0, prepend=an[:1]) != 0) | (np.diff(an, axis=1, prepend=an[:, :1]) != 0)
    y, x = np.where(an > 0)
    ax.imshow(sl, cmap="magma", vmin=0, vmax=vmax, interpolation="nearest")
    ax.imshow(np.ma.masked_where(~edges, edges), cmap="gray", vmin=0, vmax=1, alpha=0.4, interpolation="nearest")
    if ofc_sl.any():
        ax.contour(ofc_sl, [.5], colors="cyan", linewidths=.6)
    ax.set_xlim(x.min() - 5, x.max() + 5)
    ax.set_ylim(y.max() + 5, y.min() - 5)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


for t in TARGETS:
    np.save(os.path.join(SAVE_DIR, f"norm_mean_AP{t}_pd.npy"), norm_mean[t])
for g, exps in GROUPS.items():
    g_mean = {t: np.nanmean([norm[e][t] for e in exps], axis=0) for t in TARGETS}
    fig, axs = plt.subplots(len(TARGETS), len(exps) + 1, figsize=(2.2 * (len(exps) + 1), 2.1 * len(TARGETS) + 1.0),
                            squeeze=False)
    for r, t in enumerate(TARGETS):
        an = anno[int(round(t / RES))]
        ofc_sl = ofc[int(round(t / RES))]
        for c, e in enumerate(exps):
            show(axs[r, c], norm[e][t], an, ofc_sl, 1)
            if r == 0:
                axs[r, c].set_title(f"{e}\n{exps[e]}\n(1 = {scale[e]:.2f})", fontsize=9)
        show(axs[r, -1], g_mean[t], an, ofc_sl, 1)
        if r == 0:
            axs[r, -1].set_title(f"mean of\nnormalized maps\n(n = {len(exps)})", fontsize=10)
        axs[r, 0].set_ylabel(f"ccf {t} um\nAP {(BREGMA_CCF - t) / 1000:+.1f} mm", fontsize=10)
    fig.suptitle(f"{g} group" + {"MD": " (MD >= 50%)", "AM": " (AM >= 50%)", "mixed": " (MD < 50% and AM < 50%)"}[g],
                 fontsize=13)
    plt.tight_layout()
    fig.savefig(os.path.join(SAVE_DIR, f"connectivity_density_by_AP_{g}.png"), dpi=110)
    plt.close(fig)

# how much each experiment contributes to the mean in OFC
share = {e: np.nansum(np.clip(ofc_vals[e] / scale[e], 0, 1)) for e in EXPS}
print("density mapped to 1:", {e: round(float(v), 3) for e, v in scale.items()})
print("share of the normalized mean in right OFC:", {e: round(float(v / sum(share.values())), 3) for e, v in share.items()})
print(f"saved to {SAVE_DIR}")
