""" Created on 12/10/2026 @author: huijeong

Mean projection density of each MD / AM experiment inside ISH-defined pixel categories of right
ORBm + ORBvl (mOFC + vlOFC):
  Otof+          Otof density > ISH_THRESHOLD
  Rorb+ Etv1-    Rorb density > ISH_THRESHOLD and Etv1 density <= ISH_THRESHOLD
  Etv1+          Etv1 density > ISH_THRESHOLD
ISH density = expressing / tissue pixels in 50 um blocks (2 x 2 CCF 25 um voxels) of each section's
ABBA plane, as ish_class_map.py (moderate class, absolute 0.1).

The three genes are on different (adjacent) sections. For each target AP, every section is sampled
on the same DV x ML grid of 50 um blocks (its own plane gives each block's AP), so the genes are
paired by DV / ML position. A block is used when it lies in right ORBm + ORBvl and has ISH tissue
in all three sections. Its projection density p is the mean of the Allen 50 um voxels that contain
the block on the three planes (left injections mirrored). Blocks pooled over the target APs.

Per experiment and category C, mean p in C compared with
  1) vs OFC:         mean p in C / mean p over all used blocks
  2) vs complement:  mean p in C / mean p in the other blocks
                     (Otof+ vs Otof-, Rorb+ Etv1- vs Rorb- or Etv1+, Etv1+ vs Etv1-)
1 = no difference. Ratios are independent of the experiment's overall projection strength.
Stats per group: one-sample Wilcoxon of log ratio vs 0, and paired Wilcoxon between categories.

Usage: python ish_category_projection.py [MAX_AP]   Sections at ccf <= MAX_AP. Default 3000 (first 3
sections, ccf 2600-3000, where the ISH layers are clear), saved in SAVE_DIR; any other MAX_AP (e.g.
3400 = all 5 sections) is saved in a ccf2600-{MAX_AP}/ subfolder.

OUTPUT (SAVE_DIR):
  category_projection_by_experiment.csv   experiment x category: mean p, ratios, n blocks
  category_projection_stats.csv           group x comparison x test
  category_projection_lines.png           rows = ratio type, columns = all / MD / AM; one line per experiment
  category_map.png                        categories on the DV x ML grid at each target AP
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi
from scipy.ndimage import map_coordinates
from scipy.stats import wilcoxon

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from abba_utils import apply, load_sequence, section_plane
from allen_utils import mdam_groups, HIST_DIR, RESULTS_DIR, annotation_volume, descendants_mask, projection_volumes, structure_tree

QP = os.path.join(HIST_DIR, "qupath_pool")
TIF = os.path.join(HIST_DIR, "ish_pool")
ATLAS = "allen_mouse_10um_java"
RES = 25        # plane voxels
VOL_RES = 50    # projection volume and ISH blocks
SS = 5
SECTIONS = {2600: {"Rorb": 433, "Etv1": 432, "Otof": 422},
            2800: {"Rorb": 425, "Etv1": 424, "Otof": 418},
            3000: {"Rorb": 417, "Etv1": 416, "Otof": 410},
            3200: {"Rorb": 409, "Etv1": 408, "Otof": 406},
            3400: {"Rorb": 401, "Etv1": 400, "Otof": 398}}
# default: the first 3 sections (ccf 2600-3000), where the ISH layers are clear; posterior sections lose layer structure
DEFAULT_MAX_AP = 3000
MAX_AP = int(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_MAX_AP
SECTIONS = {t: v for t, v in SECTIONS.items() if t <= MAX_AP}
SAVE_DIR = os.path.join(RESULTS_DIR, "ish_category_projection",
                        *([f"ccf{min(SECTIONS)}-{max(SECTIONS)}"] if MAX_AP != DEFAULT_MAX_AP else []))
os.makedirs(SAVE_DIR, exist_ok=True)
ISH_THRESHOLD = 0.1
MASK_THRESHOLD = 20
MIN_TISSUE = 0.5
CATEGORIES = {"Otof+": "#2166ac", "Rorb+ Etv1-": "#d6302a", "Etv1+": "#e08a1e"}
COMPLEMENT = {"Otof+": "Otof-", "Rorb+ Etv1-": "Rorb- or Etv1+", "Etv1+": "Etv1-"}
GROUP_COLORS = {"MD": "0.35", "AM": "tab:green", "mixed": "tab:purple"}

sel = pd.read_csv(os.path.join(RESULTS_DIR, "experiment_selection", "md_am_experiments.csv"))
GROUPS = {g: list(exps) for g, exps in mdam_groups(50).items()}
sel["group"] = sel.experiment.map({e: g for g, es in GROUPS.items() for e in es})
GROUPS = {"all": list(sel.experiment), **GROUPS}
PANELS = ["all", "MD", "AM"]

anno = annotation_volume(RES)
tree = structure_tree()
n_ap, n_dv, n_ml = anno.shape
midline = n_ml // 2
ofc = descendants_mask(anno, tree, "ORBm") | descendants_mask(anno, tree, "ORBvl")
ofc[:, :, :midline] = False
k = VOL_RES // RES


def tissue_mask(ish):
    """tissue vs glass on the inverted ISH channel """
    s = ndi.gaussian_filter(ish.astype(np.float32), 3)
    glass = np.median(s[s < np.percentile(s, 20)])
    return ndi.binary_opening(s > glass + 6, iterations=2)


def block_density(n_d, n_t):
    """density on k x k blocks of the 25 um grid -> one value per 50 um block"""
    ny, nx = (n_d.shape[0] // k) * k, (n_d.shape[1] // k) * k
    agg = lambda x: x[:ny, :nx].reshape(ny // k, k, nx // k, k).sum(axis=(1, 3))
    d, t = agg(n_d), agg(n_t)
    with np.errstate(invalid="ignore", divide="ignore"):
        dens = d / t
    dens[t / (SS * k) ** 2 < MIN_TISSUE] = np.nan
    return dens


# ---- ISH density and 50 um volume index of every block, per section ----
entries = {im["imageName"]: im["entryID"] for im in json.load(open(os.path.join(QP, "project.qpproj")))["images"]}
step = RES / SS / 1000
ml_f, dv_f = np.meshgrid((np.arange(n_ml * SS) + .5) * step, (np.arange(n_dv * SS) + .5) * step)
block = lambda x: x.astype(np.float32).reshape(n_dv, SS, n_ml, SS).sum(axis=(1, 3))
# block centers on the 25 um grid (top-left voxel of each 2 x 2 block + 1/2)
nb_dv, nb_ml = n_dv // k, n_ml // k
ml_b, dv_b = np.meshgrid((np.arange(nb_ml) + .5) * VOL_RES / 1000, (np.arange(nb_dv) + .5) * VOL_RES / 1000)
planes = {}     # (target, gene) -> (50 um volume index of each block, ofc mask of each block, ISH density)
for t, secs in SECTIONS.items():
    for gene, sec in secs.items():
        fname = next(f for f in entries if f.startswith(f"{gene}_s{sec}_"))
        seq = load_sequence(os.path.join(QP, "data", str(entries[fname]), f"ABBA-Transform-{ATLAS}.json"))
        a, b, c0 = section_plane(seq)
        px = apply(seq, np.c_[ml_f.ravel(), dv_f.ravel(), (a * ml_f + b * dv_f + c0).ravel()])
        ish, mask = tifffile.imread(os.path.join(TIF, fname))
        coords = [px[:, 1] - .5, px[:, 0] - .5]
        inside = (coords[0] >= 0) & (coords[0] < ish.shape[0]) & (coords[1] >= 0) & (coords[1] < ish.shape[1])
        t_px = map_coordinates(tissue_mask(ish).astype(np.uint8), coords, order=0, cval=0).astype(bool) & inside
        d_px = map_coordinates((mask >= MASK_THRESHOLD).astype(np.uint8), coords, order=0, cval=0).astype(bool) & t_px
        dens = block_density(block(d_px.reshape(ml_f.shape)), block(t_px.reshape(ml_f.shape)))
        ap_b = a * ml_b + b * dv_b + c0     # mm
        ap25 = np.rint(ap_b * 1000 / RES - .5).astype(int).clip(0, n_ap - 1)
        dv25 = np.rint(dv_b * 1000 / RES - .5).astype(int)
        ml25 = np.rint(ml_b * 1000 / RES - .5).astype(int)
        planes[(t, gene)] = ((ap25 // k, dv25 // k, ml25 // k), ofc[ap25, dv25, ml25], dens)

# ---- blocks used per target: right ORBm + ORBvl and ISH tissue in all three sections ----
use, cat, cat_maps = {}, {}, {}
for t, secs in SECTIONS.items():
    g = {gene: planes[(t, gene)][2] for gene in secs}
    use[t] = np.logical_and.reduce([planes[(t, gene)][1] & np.isfinite(g[gene]) for gene in secs])
    pos = {gene: g[gene] > ISH_THRESHOLD for gene in secs}
    cat[t] = {"Otof+": pos["Otof"], "Rorb+ Etv1-": pos["Rorb"] & ~pos["Etv1"], "Etv1+": pos["Etv1"]}
    cat_maps[t] = pos
    print(f"ccf {t}: {use[t].sum()} blocks; " + ", ".join(f"{c} {(m & use[t]).sum()}" for c, m in cat[t].items()))

# ---- mean projection density per category, per experiment ----
rows = []
for e, side in zip(sel.experiment, sel.injected):
    pd_vol, mask = projection_volumes(e, VOL_RES)
    if side == "left":
        pd_vol, mask = pd_vol[:, :, ::-1], mask[:, :, ::-1]
    vol = np.where(mask > 0, pd_vol, np.nan)
    P, C = [], {c: [] for c in CATEGORIES}
    for t, secs in SECTIONS.items():
        p = np.nanmean([vol[tuple(np.minimum(v, n - 1) for v, n in zip(planes[(t, gene)][0], vol.shape))]
                        for gene in secs], axis=0)
        ok = use[t] & np.isfinite(p)
        P.append(p[ok])
        for c in CATEGORIES:
            C[c].append(cat[t][c][ok])
    P = np.concatenate(P)
    for c in CATEGORIES:
        inc = np.concatenate(C[c])
        rows.append({"experiment": e, "group": sel.set_index("experiment").group[e], "category": c,
                     "n_blocks": int(inc.sum()), "n_blocks_ofc": len(P),
                     "mean_p_in": P[inc].mean(), "mean_p_out": P[~inc].mean(), "mean_p_ofc": P.mean(),
                     "ratio_vs_ofc": P[inc].mean() / P.mean(), "ratio_vs_complement": P[inc].mean() / P[~inc].mean()})
    print(f"exp {e}: " + ", ".join(f"{r['category']} {r['ratio_vs_ofc']:.2f}/{r['ratio_vs_complement']:.2f}"
                                    for r in rows[-len(CATEGORIES):]))
df = pd.DataFrame(rows)
df.to_csv(os.path.join(SAVE_DIR, "category_projection_by_experiment.csv"), index=False)

# ---- stats ----
RATIOS = {"ratio_vs_ofc": "mean p in category / mean p in OFC",
          "ratio_vs_complement": "mean p in category / mean p outside it"}
PAIRS = [("Rorb+ Etv1-", "Otof+"), ("Rorb+ Etv1-", "Etv1+"), ("Etv1+", "Otof+")]
stats = []
for group, es in GROUPS.items():
    for r in RATIOS:
        w = np.log(df[df.experiment.isin(es)].pivot(index="experiment", columns="category", values=r))
        for c in CATEGORIES:
            d = w[c].dropna()
            stats.append({"group": group, "ratio": r, "comparison": f"{c} vs 1", "n": len(d),
                          "median_ratio": np.exp(d.median()), "n_above": int((d > 0).sum()),
                          "p_wilcoxon": wilcoxon(d).pvalue if len(d) > 1 else np.nan})
        for c1, c2 in PAIRS:
            d = (w[c1] - w[c2]).dropna()
            stats.append({"group": group, "ratio": r, "comparison": f"{c1} vs {c2}", "n": len(d),
                          "median_ratio": np.exp(d.median()), "n_above": int((d > 0).sum()),
                          "p_wilcoxon": wilcoxon(d).pvalue if len(d) > 1 else np.nan})
stats = pd.DataFrame(stats)
stats.to_csv(os.path.join(SAVE_DIR, "category_projection_stats.csv"), index=False)

# ---- line plot ----
x = np.arange(len(CATEGORIES))
fig, axs = plt.subplots(len(RATIOS), len(PANELS), figsize=(4.6 * len(PANELS), 5.6 * len(RATIOS)), sharey="row")
for r_i, (r, ylabel) in enumerate(RATIOS.items()):
    for ax, group in zip(axs[r_i], PANELS):
        es = GROUPS[group]
        w = df[df.experiment.isin(es)].pivot(index="experiment", columns="category", values=r)[list(CATEGORIES)]
        for e, row in w.iterrows():
            ax.plot(x, row.values, color=GROUP_COLORS[sel.set_index("experiment").group[e]], lw=1, alpha=.7, zorder=1)
        for i, (c, col) in enumerate(CATEGORIES.items()):
            ax.scatter(np.full(len(w), i), w[c], s=22, color=col, edgecolor="white", linewidth=.6, zorder=3)
            ax.plot([i - .25, i + .25], [w[c].median()] * 2, color="k", lw=2.5, zorder=4)
        ax.axhline(1, color="0.5", lw=.8, ls="--", zorder=0)
        ax.set_yscale("log")
        ax.set_xticks(x, list(CATEGORIES) if r == "ratio_vs_ofc" else [f"{c}\nvs {COMPLEMENT[c]}" for c in CATEGORIES],
                      fontsize=9)
        ax.set_title(f"{group} (n = {len(es)})", fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)
        s = stats[(stats.group == group) & (stats.ratio == r)].set_index("comparison")
        ax.text(0, -.2, "\n".join(f"{c}: {int(s.n_above[c])}/{int(s.n[c])} higher, p = {s.p_wilcoxon[c]:.3g}"
                                  for c in s.index), transform=ax.transAxes, va="top", fontsize=7.5)
    axs[r_i, 0].set_ylabel(ylabel + "\n(log scale)")
n_cat = df.groupby("category").n_blocks.first()
fig.suptitle(f"Projection density in ISH-defined pixels (ISH density > {ISH_THRESHOLD:g}, 50 um blocks), right ORBm + ORBvl, "
             f"ccf {min(SECTIONS)}-{max(SECTIONS)}; blocks: {df.n_blocks_ofc.iloc[0]} total, "
             + ", ".join(f"{c} {n_cat[c]}" for c in CATEGORIES)
             + "\nblack bar = median; line color: gray = MD >= 50%, green = AM >= 50%, purple = mixed", fontsize=10)
plt.tight_layout()
fig.savefig(os.path.join(SAVE_DIR, "category_projection_lines.png"), dpi=150)
plt.close(fig)

# ---- category map: which blocks fall in which category ----
lab_cmap = ListedColormap(["#e8e8e8", "#2166ac", "#d6302a", "#e08a1e", "#7b3294"])
fig, axs = plt.subplots(1, len(SECTIONS), figsize=(3.2 * len(SECTIONS), 3.6))
for ax, (t, pos) in zip(np.atleast_1d(axs), cat_maps.items()):
    lab = np.full(use[t].shape, np.nan)
    lab[use[t]] = 0
    lab[use[t] & pos["Otof"]] = 1
    lab[use[t] & pos["Rorb"] & ~pos["Etv1"]] = 2
    lab[use[t] & pos["Etv1"]] = 3
    lab[use[t] & pos["Etv1"] & pos["Otof"]] = 4
    y, xx = np.where(use[t])
    ax.imshow(lab, cmap=lab_cmap, vmin=-.5, vmax=4.5, interpolation="nearest")
    ax.set_xlim(xx.min() - 3, xx.max() + 3)
    ax.set_ylim(y.max() + 3, y.min() - 3)
    ax.set_title(f"ccf {t}", fontsize=10)
    ax.axis("off")
handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in lab_cmap.colors]
fig.legend(handles, ["none", "Otof+", "Rorb+ Etv1-", "Etv1+", "Etv1+ and Otof+"], loc="lower center", ncol=5,
           fontsize=9, frameon=False)
fig.suptitle(f"ISH categories (density > {ISH_THRESHOLD:g}) in right ORBm + ORBvl, 50 um blocks, "
             "genes paired by DV / ML on adjacent sections", fontsize=10)
plt.tight_layout(rect=(0, .07, 1, 1))
fig.savefig(os.path.join(SAVE_DIR, "category_map.png"), dpi=150)
plt.close(fig)
print(f"saved to {SAVE_DIR}")
