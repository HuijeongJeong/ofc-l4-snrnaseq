"""
02_prepare_allen_layers.py   (data preparation - run once)
-----------------------------------------------------------------------------
PURPOSE: build an average expression profile for every cortical LAYER in every
AREA of the Allen "Human Multiple Cortical Areas SMART-seq" dataset, using only
excitatory (glutamatergic) nuclei. In that dataset each layer was dissected
separately before sequencing, so the layer of every nucleus is known
(column cortical_layer_label).

These profiles are used by 04_human_L4_layer_mapping.R.

DOWNLOAD FIRST (from https://brain-map.org/our-research/cell-types-taxonomies/
cell-types-database-rna-seq-data/human-multiple-cortical-areas-smart-seq):
  - "Table of cell metadata"                        -> metadata.csv  (13 MB)
  - "Gene expression matrix (exon + intron combined)" -> matrix.csv  (5 GB)
Put both in allen_raw_dir (config/paths.yaml).

The 5 GB matrix is read in small blocks of rows, so it needs little memory
(~1-2 GB), but it takes a while (roughly 15-40 min).

OUTPUT (allen_profiles_dir):
  layer_profiles_log2cpm.csv  genes x (area__layer) mean log2(CPM+1) of excitatory nuclei
  layer_profiles_info.csv     one row per area__layer: area, layer, number of nuclei
  region_by_layer_counts.csv  excitatory nuclei per area x layer (check this table)

RUN (from the repository root, environment.yml):
  python snrnaseq/04_cross_species/02_prepare_allen_layers.py
-----------------------------------------------------------------------------
"""
import os
import re
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "config"))
from repo_paths import load_paths
PATHS = load_paths()
import numpy as np
import pandas as pd

# ---- EDIT THIS BLOCK --------------------------------------------------------
ALLEN_DIR = PATHS["allen_raw_dir"]        # folder with metadata.csv and matrix.csv (config/paths.yaml)
OUT_DIR   = PATHS["allen_profiles_dir"]
CLASS_TO_KEEP = "Glutamatergic"     # excitatory neurons only
MERGE_SUBAREAS = True               # True: M1lm + M1ul -> M1, S1lm + S1ul -> S1 (sub-areas of one area)
CHUNK_ROWS = 500                    # nuclei read at a time (lower if you run out of memory)
# -----------------------------------------------------------------------------
os.makedirs(OUT_DIR, exist_ok=True)

def find_col(df, *candidates):
    for c in candidates:
        if c in df.columns:
            return c
    raise KeyError(f"None of {candidates} found. Columns are: {list(df.columns)}")

# ==== BLOCK 1: metadata - keep excitatory, non-outlier nuclei; area x layer groups ====
# Writes region_by_layer_counts.csv (check it: nuclei per layer x area).
meta = pd.read_csv(os.path.join(ALLEN_DIR, "metadata.csv"))
id_col     = find_col(meta, "sample_name")
class_col  = find_col(meta, "class_label", "class")
region_col = find_col(meta, "region_label", "region")
layer_col  = find_col(meta, "cortical_layer_label", "cortical_layer")
print("Classes:", meta[class_col].value_counts(dropna=False).to_dict())

keep = meta[class_col] == CLASS_TO_KEEP
if "outlier_call" in meta.columns:                     # drop nuclei Allen flagged as outliers
    keep &= ~meta["outlier_call"].fillna(False).astype(str).str.lower().isin(["true", "1"])
meta = meta[keep].copy()

region = meta[region_col].astype(str)
if MERGE_SUBAREAS:
    region = region.str.replace(r"(lm|ul)$", "", regex=True)
meta["area"] = region
meta["layer"] = meta[layer_col].astype(str)
meta["group"] = meta["area"] + "__" + meta["layer"]
tab = pd.crosstab(meta["layer"], meta["area"])
tab.to_csv(os.path.join(OUT_DIR, "region_by_layer_counts.csv"))
print("\nExcitatory nuclei per layer (rows) x area (columns):\n", tab)

group_of = dict(zip(meta[id_col].astype(str), meta["group"]))
groups = sorted(meta["group"].unique())
gidx = {g: i for i, g in enumerate(groups)}

# ==== BLOCK 2: stream the 5 GB matrix in blocks; sum log2(CPM+1) per group ======
sums = None
n_cells = np.zeros(len(groups), dtype=np.int64)
genes = None
reader = pd.read_csv(os.path.join(ALLEN_DIR, "matrix.csv"), index_col=0, chunksize=CHUNK_ROWS)
n_read = 0
for chunk in reader:
    n_read += chunk.shape[0]
    chunk.index = chunk.index.astype(str)
    chunk = chunk[chunk.index.isin(group_of.keys())]
    if genes is None:
        genes = chunk.columns.to_numpy()
        sums = np.zeros((len(genes), len(groups)), dtype=np.float64)
    if chunk.shape[0] == 0:
        continue
    x = chunk.to_numpy(dtype=np.float32)
    lib = x.sum(axis=1, keepdims=True)
    lib[lib == 0] = 1
    logcpm = np.log2(x / lib * 1e6 + 1)                 # per-nucleus log2(CPM + 1)
    gi = np.array([gidx[group_of[s]] for s in chunk.index])
    for g in np.unique(gi):
        sel = gi == g
        sums[:, g] += logcpm[sel].sum(axis=0)
        n_cells[g] += sel.sum()
    print(f"  read {n_read} nuclei ...", end="\r")
print(f"\nDone reading: {n_read} nuclei, {n_cells.sum()} excitatory nuclei used")

# ==== BLOCK 3: average per group and save the profiles (used by 04_human_L4_layer_mapping.R) ======
ok = n_cells > 0
prof = pd.DataFrame(sums[:, ok] / n_cells[ok], index=genes, columns=np.array(groups)[ok])
prof.index.name = "gene"
prof.to_csv(os.path.join(OUT_DIR, "layer_profiles_log2cpm.csv"), float_format="%.4f")
info = pd.DataFrame({"group": np.array(groups)[ok],
                     "area": [g.split("__")[0] for g in np.array(groups)[ok]],
                     "layer": [g.split("__")[1] for g in np.array(groups)[ok]],
                     "n_cells": n_cells[ok]})
info.to_csv(os.path.join(OUT_DIR, "layer_profiles_info.csv"), index=False)
print("Wrote", OUT_DIR)
