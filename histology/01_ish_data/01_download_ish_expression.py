""" Created on 10/28/2026 @author: huijeong

For each Allen ISH experiment (coronal), find the section closest to each bregma AP
target, download its expression mask ("view=expression", Allen's per-pixel signal
detection) and resample it onto the same 25 µm CCF coronal grid as the projection
density slices, so the two can be overlaid.

Image pixel -> CCF mapping: the Allen sync service (image_to_reference) is affine per
section, so it is fitted from 5 points per section and then inverted for the CCF grid.
The section is not exactly coronal; ap_span_um in the info table is the AP range the
section covers across the image (tilt).

OUTPUT (SAVE_DIR):
  {gene}_AP{t}_expr.npy     expression on the CCF slice (DV x ML), 0-1 (max RGB of the expression mask)
  {gene}_AP{t}_ish.npy      raw ISH image on the same grid (inverted gray, for display)
  {gene}_AP{t}_qc.png       raw ISH | expression mask, with CCF outlines at the section's AP
  ish_sections.csv          gene, experiment, target, chosen section, its actual AP
"""
import io
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from PIL import Image
from scipy.ndimage import map_coordinates

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from allen_utils import BREGMA_CCF, CACHE_DIR, RESULTS_DIR, annotation_volume, base

ISH_EXPS = {"Rorb": 79556597, "Etv1": 73512203, "Otof": 73788043, "Stard8": 73521808}
TARGETS = [2.2, 2.4, 2.6]   # mm (2.8 dropped: ISH sections there are too damaged)
TARGETS_CCF = [int(BREGMA_CCF - t * 1000) for t in TARGETS]
# section choice: the one nearest each target; if another section is within TIE_UM of that
# distance (a tie at registration precision), take the one closest in AP to the other genes'
# sections at that target, so all genes are compared on nearly the same plane
TIE_UM = 25
# hand-picked sections, e.g. to skip a damaged one: (gene, target mm) -> imageId
# sections already registered in ABBA are pinned, so adding a gene cannot change their tie choice
SECTION_OVERRIDE = {
    ("Rorb", 2.2): 79561044, ("Rorb", 2.4): 79561048, ("Rorb", 2.6): 79561050,
    ("Etv1", 2.2): 72795996, ("Etv1", 2.4): 72795998, ("Etv1", 2.6): 72796000,
    ("Otof", 2.2): 73736289, ("Otof", 2.4): 73736291, ("Otof", 2.6): 73736295,
}
RES = 25                  # µm, must match the projection density slices
SUPERSAMPLE = 5             # sub-samples per CCF voxel side when resampling (5 µm)
DOWNSAMPLE = 3              # image download downsample (2^3 = 8x, ~8 µm/px)

SAVE_DIR = os.path.join(RESULTS_DIR, "ish_affine")
os.makedirs(SAVE_DIR, exist_ok=True)

api = f"{base}/api/v2"
anno = annotation_volume(RES)
_, n_dv, n_ml = anno.shape


def to_ccf(img_id, x, y):
    r = requests.get(f"{api}/image_to_reference/{img_id}.json", params={"x": x, "y": y}).json()["msg"]
    r = r["image_to_reference"]
    return r["x"], r["y"], r["z"]   # AP, DV, ML (µm)


def fit_affine(img):
    """least-squares A (3x3): [x, y, 1] @ A = [AP, DV, ML] for full-res image pixels"""
    w, h = img["width"], img["height"]
    xy = np.array([(0, 0), (w, 0), (0, h), (w, h), (w // 2, h // 2)], float)
    ccf = np.array([to_ccf(img["id"], x, y) for x, y in xy])
    A, *_ = np.linalg.lstsq(np.c_[xy, np.ones(len(xy))], ccf, rcond=None)
    return A


def section_aps(exp_id):
    """center AP of every section of an ISH experiment (cached)"""
    path = os.path.join(CACHE_DIR, f"ish{exp_id}_section_aps.csv")
    if os.path.exists(path):
        return pd.read_csv(path)
    imgs = requests.get(f"{api}/data/query.json", params={
        "criteria": f"model::SectionImage,rma::criteria,[data_set_id$eq{exp_id}],rma::options[num_rows$eqall]"
    }).json()["msg"]
    rows = [{"image_id": i["id"], "section_number": i["section_number"], "width": i["width"],
             "height": i["height"], "ap_center": to_ccf(i["id"], i["width"] // 2, i["height"] // 2)[0]}
            for i in imgs]
    df = pd.DataFrame(rows).sort_values("ap_center")
    df.to_csv(path, index=False)
    return df


def download_image(img_id, view=None):
    fname = f"ish_img{img_id}_ds{DOWNSAMPLE}_{view or 'raw'}.jpg"
    path = os.path.join(CACHE_DIR, fname)
    if not os.path.exists(path):
        params = {"downsample": DOWNSAMPLE}
        if view:
            params["view"] = view
        r = requests.get(f"{api}/image_download/{img_id}", params=params)
        r.raise_for_status()
        with open(path, "wb") as f:
            f.write(r.content)
    return np.asarray(Image.open(path).convert("RGB"), dtype=np.float32) / 255


def resample_to_ccf(img_arr, A):
    """sample a (downsampled) section image on the CCF coronal grid (DV x ML at RES), block-averaged"""
    step = RES / SUPERSAMPLE
    dv, ml = np.meshgrid((np.arange(n_dv * SUPERSAMPLE) + 0.5) * step,
                         (np.arange(n_ml * SUPERSAMPLE) + 0.5) * step, indexing="ij")
    M, t = A[:2, 1:3], A[2, 1:3]                       # [x, y] @ M + t = [DV, ML]
    xy = (np.stack([dv.ravel(), ml.ravel()], 1) - t) @ np.linalg.inv(M)
    scale = 2 ** DOWNSAMPLE
    rows, cols = xy[:, 1] / scale, xy[:, 0] / scale
    fine = map_coordinates(img_arr, [rows, cols], order=1, cval=np.nan).reshape(dv.shape)
    return fine.reshape(n_dv, SUPERSAMPLE, n_ml, SUPERSAMPLE).mean(axis=(1, 3))


secs_of = {gene: section_aps(exp_id) for gene, exp_id in ISH_EXPS.items()}
choice = {}   # (gene, target mm) -> (section row, how it was chosen)
for t_mm, t in zip(TARGETS, TARGETS_CCF):
    ties = {}
    for gene, secs in secs_of.items():
        d = (secs.ap_center - t).abs()
        if (gene, t_mm) in SECTION_OVERRIDE:
            choice[gene, t_mm] = (secs[secs.image_id == SECTION_OVERRIDE[gene, t_mm]].iloc[0], "override")
        elif (d <= d.min() + TIE_UM).sum() == 1:
            choice[gene, t_mm] = (secs.loc[d.idxmin()], "nearest")
        else:
            ties[gene] = secs[d <= d.min() + TIE_UM]
    fixed = [s.ap_center for (g, tt), (s, _) in choice.items() if tt == t_mm]
    ref = np.mean(fixed) if fixed else t
    for gene, cands in ties.items():
        choice[gene, t_mm] = (cands.loc[(cands.ap_center - ref).abs().idxmin()],
                              "tie: closest to other genes" if fixed else "tie: nearest")

info = []
for gene, exp_id in ISH_EXPS.items():
    for t_mm, t in zip(TARGETS, TARGETS_CCF):
        s, how = choice[gene, t_mm]
        img = {"id": int(s.image_id), "width": int(s.width), "height": int(s.height)}
        A = fit_affine(img)
        corners = np.array([(0, 0, 1), (img["width"], 0, 1), (0, img["height"], 1),
                            (img["width"], img["height"], 1)], float) @ A[:, 0]
        ap = float(s.ap_center)
        print(f"{gene} target AP {t_mm:+.1f} mm (ccf {t}) → section {int(s.section_number)}, "
              f"imageId {img['id']}, actual ccf {ap:.0f} µm (bregma {(BREGMA_CCF - ap) / 1000:+.2f} mm) [{how}]")

        expr = resample_to_ccf(download_image(img["id"], "expression").max(axis=2), A)
        ish = resample_to_ccf(1 - download_image(img["id"]).mean(axis=2), A)
        np.save(os.path.join(SAVE_DIR, f"{gene}_AP{t}_expr.npy"), expr)
        np.save(os.path.join(SAVE_DIR, f"{gene}_AP{t}_ish.npy"), ish)
        info.append({"gene": gene, "experiment_id": exp_id, "target_bregma_mm": t_mm, "target_ccf_um": t,
                     "image_id": img["id"], "section_number": int(s.section_number), "ap_ccf_um": round(ap),
                     "ap_bregma_mm": round((BREGMA_CCF - ap) / 1000, 3),
                     "ap_span_um": round(float(corners.max() - corners.min())), "selection": how})

        # QC figure
        an = anno[int(round(ap / RES))]
        edges = (np.diff(an, axis=0, prepend=an[:1]) != 0) | (np.diff(an, axis=1, prepend=an[:, :1]) != 0)
        fig, axs = plt.subplots(1, 2, figsize=(11, 4.5))
        for ax, im, ttl in zip(axs, [ish, expr], ["ISH", "expression mask"]):
            ax.imshow(im, cmap="gray_r" if ttl == "ISH" else "magma", vmin=0,
                      vmax=np.nanpercentile(im, 99.5) or 1)
            ax.imshow(np.ma.masked_where(~edges, edges), cmap="cool", vmin=0, vmax=1, alpha=0.5)
            ax.set_title(f"{gene} {ttl}  AP {(BREGMA_CCF - ap) / 1000:+.2f} mm (target {t_mm:+.1f})")
            ax.axis("off")
        fig.savefig(os.path.join(SAVE_DIR, f"{gene}_AP{t}_qc.png"), dpi=130, bbox_inches="tight")
        plt.close(fig)

pd.DataFrame(info).to_csv(os.path.join(SAVE_DIR, "ish_sections.csv"), index=False)
print(f"saved to {SAVE_DIR}")
