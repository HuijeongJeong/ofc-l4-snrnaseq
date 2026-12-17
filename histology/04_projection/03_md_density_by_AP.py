""" Created on 10/30/2026 @author: huijeong

Projection density around MD / AM for the MD / AM experiments (from select_md_am_experiments.py:
MD + AM >= 50% of the injection, nothing outside thalamus, enough signal in mOFC + vlOFC, sorted by
MD + AM, high to low), to see
how the injections vary between experiments: rows = N_AP equally spaced coronal levels through MD + AM, columns = experiment, last
column = mean of the normalized maps, as connectivity_density_by_AP.py.

Exact coronal slices of the 25 um volumes, NaN where data_mask = 0. Experiments injected on the
left are mirrored (side = hemisphere with more ORBm + ORBvl signal). Each experiment is divided by its own
REF_PERCENTILE density in right MD + AM on these slices (a robust maximum) and clipped to 0-1, and every
panel uses the same 0-1 color scale. Cyan = MD outline, green = AM outline, white = injection site
(injection_fraction >= INJ_THRESHOLD). The density saturates in the injection site, so the white
outline is the better guide to its extent. Injection fraction is Allen's fraction of pixels in the
manually drawn injection site.

OUTPUT (SAVE_DIR):
  md_density_by_AP_mdam.png      AP x experiment + means
  md_injection_summary_mdam.csv  per experiment: injection centroid, % of it in MD and AM, % of right MD covered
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
from allen_utils import (mdam_groups, BREGMA_CCF, RESULTS_DIR, annotation_volume, base, cached, descendants_mask,
                         projection_volumes, read_nrrd, structure_tree)

# experiments from select_md_am_experiments.py, split into MD (MD >= 50%), AM (AM >= 50%) and mixed;
# one figure per group, sorted by % MD / % AM / % MD + AM, high to low
GROUPS = mdam_groups(50)
EXPS = {e: lab for g in GROUPS.values() for e, lab in g.items()}
N_AP = 5
RES = 25
INJ_THRESHOLD = 0.5
REF_PERCENTILE = 99.5     # density of right MD + AM that maps to 1
MARGIN = 40     # crop margin around MD, voxels

SAVE_DIR = os.path.join(RESULTS_DIR, "md_density")
os.makedirs(SAVE_DIR, exist_ok=True)

anno = annotation_volume(RES)
tree = structure_tree()
ofc = descendants_mask(anno, tree, "ORBm") | descendants_mask(anno, tree, "ORBvl")
md = descendants_mask(anno, tree, "MD")
am = descendants_mask(anno, tree, "AM")
md_am = md | am
midline = anno.shape[2] // 2
right_md = md.copy()
right_md[:, :, :midline] = False
right_md_am = md_am.copy()
right_md_am[:, :, :midline] = False

# equally spaced levels: centers of N_AP equal parts of the AP extent of MD + AM
ap_i = np.where(md_am.any(axis=(1, 2)))[0]
levels = [int(round(ap_i[0] + (k + .5) * (ap_i[-1] - ap_i[0] + 1) / N_AP)) for k in range(N_AP)]
print(f"MD + AM spans ccf {ap_i[0] * RES}-{ap_i[-1] * RES} um; levels {[i * RES for i in levels]}")

dv_i, ml_i = np.where(md_am.any(axis=0))
crop = (slice(dv_i.min() - MARGIN, dv_i.max() + MARGIN + 1), slice(ml_i.min() - MARGIN, ml_i.max() + MARGIN + 1))

slices, inj_slices, rows = {}, {}, []
for e in EXPS:
    pd_vol, mask = projection_volumes(e, RES)
    inj = read_nrrd(cached(f"{base}/grid_data/download_file/{e}?image=injection_fraction&resolution={RES}",
                           f"exp{e}_injection_fraction_{RES}.nrrd")).astype(np.float32)
    assert pd_vol.shape == anno.shape == mask.shape == inj.shape, (pd_vol.shape, mask.shape, inj.shape, anno.shape)
    right = pd_vol[:, :, midline:][ofc[:, :, midline:]].sum() > pd_vol[:, :, :midline][ofc[:, :, :midline]].sum()
    if not right:
        pd_vol, mask, inj = pd_vol[:, :, ::-1], mask[:, :, ::-1], inj[:, :, ::-1]
    slices[e] = {i: np.where(mask[i] > 0, pd_vol[i], np.nan) for i in levels}
    inj_slices[e] = {i: inj[i] for i in levels}

    idx = np.indices(inj.shape, sparse=True)
    w = inj.sum()
    in_inj = inj >= INJ_THRESHOLD
    rows.append({"experiment": e, "line": EXPS[e], "injected": "right" if right else "left (mirrored)",
                 "centroid_ap_ccf_um": round(float((inj * idx[0]).sum() / w) * RES),
                 "centroid_dv_um": round(float((inj * idx[1]).sum() / w) * RES),
                 "centroid_ml_from_midline_um": round((float((inj * idx[2]).sum() / w) - midline) * RES),
                 "pct_injection_in_MD": round(100 * float(inj[md].sum() / w), 1),
                 "pct_injection_in_AM": round(100 * float(inj[am].sum() / w), 1),
                 "pct_right_MD_covered": round(100 * float((in_inj & right_md).sum() / right_md.sum()), 1)})
    print(rows[-1])
pd.DataFrame(rows).to_csv(os.path.join(SAVE_DIR, "md_injection_summary_mdam.csv"), index=False)

# normalize each experiment to its own peak in MD + AM
scale = {e: np.nanpercentile(np.concatenate([slices[e][i][right_md_am[i]] for i in levels]), REF_PERCENTILE) for e in EXPS}
norm = {e: {i: np.clip(slices[e][i] / scale[e], 0, 1) for i in levels} for e in EXPS}
norm_mean = {i: np.nanmean([norm[e][i] for e in EXPS], axis=0) for i in levels}
print("density mapped to 1:", {e: round(float(v), 3) for e, v in scale.items()})


def show(ax, sl, an, md_sl, am_sl, vmax, inj=None):
    edges = (np.diff(an, axis=0, prepend=an[:1]) != 0) | (np.diff(an, axis=1, prepend=an[:, :1]) != 0)
    ax.imshow(sl[crop], cmap="magma", vmin=0, vmax=vmax, interpolation="nearest")
    ax.imshow(np.ma.masked_where(~edges[crop], edges[crop]), cmap="gray", vmin=0, vmax=1, alpha=0.3,
              interpolation="nearest")
    if md_sl[crop].any():
        ax.contour(md_sl[crop], [.5], colors="cyan", linewidths=.9)
    if am_sl[crop].any():
        ax.contour(am_sl[crop], [.5], colors="lime", linewidths=.9)
    if inj is not None and (inj[crop] >= INJ_THRESHOLD).any():
        ax.contour(inj[crop], [INJ_THRESHOLD], colors="white", linewidths=.9)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


for g, exps in GROUPS.items():
    g_mean = {i: np.nanmean([norm[e][i] for e in exps], axis=0) for i in levels}
    fig, axs = plt.subplots(N_AP, len(exps) + 1, figsize=(2.2 * (len(exps) + 1), 2.1 * N_AP + 1.0), squeeze=False)
    for r, i in enumerate(levels):
        for c, e in enumerate(exps):
            show(axs[r, c], norm[e][i], anno[i], md[i], am[i], 1, inj_slices[e][i])
            if r == 0:
                axs[r, c].set_title(f"{e}\n{exps[e]}\n(1 = {scale[e]:.2f})", fontsize=9)
        show(axs[r, -1], g_mean[i], anno[i], md[i], am[i], 1)
        if r == 0:
            axs[r, -1].set_title(f"mean of\nnormalized maps\n(n = {len(exps)})", fontsize=10)
        axs[r, 0].set_ylabel(f"ccf {i * RES} um\nAP {(BREGMA_CCF - i * RES) / 1000:+.2f} mm", fontsize=10)
    fig.suptitle(f"{g} group" + {"MD": " (MD >= 50%)", "AM": " (AM >= 50%)", "mixed": " (MD < 50% and AM < 50%)"}[g],
                 fontsize=13)
    plt.tight_layout()
    fig.savefig(os.path.join(SAVE_DIR, f"md_density_by_AP_{g}.png"), dpi=110)
    plt.close(fig)
print(f"saved to {SAVE_DIR}")
