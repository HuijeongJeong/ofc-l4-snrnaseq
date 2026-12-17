""" Created on 10/29/2026 @author: huijeong

Candidate ISH sections for ABBA, pooled over genes, for the CCF AP window AP_WINDOW.
The Allen sync AP of a whole series can be off (Stard8 73521808 is ~450 µm too anterior by
anatomy), so candidates are taken from a widened window: Allen AP + ALLEN_OFFSET[gene] within
AP_WINDOW ± MARGIN_UM. ABBA then sets the real AP of every candidate; sections are picked after.

RUN FIRST: 01_download_ish_expression.py (allen_cache/ish{exp}_section_aps.csv)

OUTPUT (SAVE_DIR):
  {gene}_s{section}_img{id}.tif   2-channel TIFF for ABBA (ch1 inverted ISH -> register, ch2 expression)
  pool_sections.csv               gene, experiment, section, image id, Allen AP, offset-corrected estimate
  pool_overview.png               all candidates per gene, for checking damage before ABBA
"""
import io
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
import tifffile
from PIL import Image

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from allen_utils import BREGMA_CCF, CACHE_DIR, HIST_DIR, base

ISH_EXPS = {"Rorb": 79556597, "Etv1": 73512203, "Otof": 73788043, "Stard8": 73521808}
AP_WINDOW = (2500, 3100)    # CCF AP, µm
MARGIN_UM = 200             # extra Allen-AP range on each side (Allen sync error)
# rough correction of the Allen sync AP from anatomy (true ≈ Allen + offset); ABBA decides the real AP
ALLEN_OFFSET = {"Stard8": 450}
# hand-picked candidates (section numbers) replace the window for that gene
# Stard8: Allen viewer images 6-10 (viewer counts from the anterior end: image 8 = section 416)
POOL_OVERRIDE = {"Stard8": [432, 424, 416, 408, 400],           # viewer images 6-10
                 "Rorb": [441, 433, 425, 417, 409, 401, 393],     # viewer images 5-11
                 "Etv1": [432, 424, 416, 408, 400],              # viewer images 6-10
                 "Otof": [422, 418, 414, 410, 406, 402, 398]}  # viewer images 14-20
DOWNSAMPLE = 1              # TIFF: 2^1 -> ~2.1 µm/px

SAVE_DIR = os.path.join(HIST_DIR, "ish_pool")
os.makedirs(SAVE_DIR, exist_ok=True)
api = f"{base}/api/v2"


def download(img_id, downsample, view=None):
    params = {"downsample": downsample}
    if view:
        params["view"] = view
    r = requests.get(f"{api}/image_download/{img_id}", params=params)
    r.raise_for_status()
    return np.asarray(Image.open(io.BytesIO(r.content)).convert("RGB"))


rows = []
for gene, exp_id in ISH_EXPS.items():
    secs = pd.read_csv(os.path.join(CACHE_DIR, f"ish{exp_id}_section_aps.csv"))
    est = secs.ap_center + ALLEN_OFFSET.get(gene, 0)
    keep = (secs[secs.section_number.isin(POOL_OVERRIDE[gene])] if gene in POOL_OVERRIDE else
            secs[(est >= AP_WINDOW[0] - MARGIN_UM) & (est <= AP_WINDOW[1] + MARGIN_UM)])
    for s in keep.sort_values("ap_center").itertuples():
        e = s.ap_center + ALLEN_OFFSET.get(gene, 0)
        rows.append({"file": f"{gene}_s{s.section_number}_img{s.image_id}.tif", "gene": gene, "experiment_id": exp_id,
                     "image_id": s.image_id, "section_number": s.section_number,
                     "allen_ap_ccf_um": round(s.ap_center), "est_ap_ccf_um": round(e),
                     "est_ap_bregma_mm": round((BREGMA_CCF - e) / 1000, 3)})
pool = pd.DataFrame(rows)
print(pool.groupby("gene").size().to_string())

# overview figure (rows = genes, sorted anterior -> posterior)
n_col = pool.groupby("gene").size().max()
fig, axs = plt.subplots(len(ISH_EXPS), n_col, figsize=(3.2 * n_col, 3 * len(ISH_EXPS)))
for ax in axs.ravel():
    ax.axis("off")
for i, gene in enumerate(ISH_EXPS):
    for j, s in enumerate(pool[pool.gene == gene].itertuples()):
        im = 255 - download(s.image_id, 4).mean(axis=2)
        axs[i, j].imshow(im, cmap="gray_r", vmin=0, vmax=np.percentile(im, 99.5))
        axs[i, j].set_title(f"{gene} s{s.section_number}\nAllen {s.allen_ap_ccf_um}, est {s.est_ap_ccf_um} µm", fontsize=9)
fig.savefig(os.path.join(SAVE_DIR, "pool_overview.png"), dpi=80, bbox_inches="tight")
plt.close(fig)

# TIFFs for ABBA (existing files are kept, so files already in QuPath stay untouched)
px = []
for s in pool.itertuples():
    meta = requests.get(f"{api}/data/SectionImage/{s.image_id}.json").json()["msg"][0]
    px_um = meta["resolution"] * 2 ** DOWNSAMPLE
    path = os.path.join(SAVE_DIR, s.file)
    if not os.path.exists(path):
        ish = 255 - download(s.image_id, DOWNSAMPLE).mean(axis=2).astype(np.uint8)
        expr = download(s.image_id, DOWNSAMPLE, "expression").max(axis=2)
        h, w = min(ish.shape[0], expr.shape[0]), min(ish.shape[1], expr.shape[1])
        tifffile.imwrite(path, np.stack([ish[:h, :w], expr[:h, :w]]), imagej=True, resolution=(1 / px_um, 1 / px_um),
                         metadata={"axes": "CYX", "unit": "micron", "Labels": ["ISH_inverted", "expression"]})
    px.append(round(px_um, 4))
    print(f"{s.file}  est AP {s.est_ap_ccf_um} µm")
pool["pixel_um"] = px
pool.to_csv(os.path.join(SAVE_DIR, "pool_sections.csv"), index=False)
print(f"saved to {SAVE_DIR}")
