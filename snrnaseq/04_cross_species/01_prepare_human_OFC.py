"""
01_prepare_human_OFC.py   (data preparation - run once)
-----------------------------------------------------------------------------
PURPOSE: The human OFC dataset (Frohlich et al. 2024, GEO GSE254569) is one
very large .h5ad file (~790,000 nuclei, 87 people). This script:
  1. reads ONLY the cell metadata and gene names (small)
  2. picks neurotypical CONTROL donors' EXCITATORY neurons
  3. randomly keeps at most N nuclei per donor per cell type
  4. reads the counts for JUST those nuclei straight from disk
  5. writes a small folder that 03_mouse_vs_human.R and 04_human_L4_layer_mapping.R read in R

It never loads the whole file, so it should stay within a few GB of memory.
(Version 1 used anndata's "backed" mode, which still loads extra matrices such
as neighbour graphs and layers fully into memory - that is what filled RAM.)

RUN (from the repository root, environment.yml):
                  python snrnaseq/04_cross_species/01_prepare_human_OFC.py
-----------------------------------------------------------------------------
"""
import os
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "config"))
from repo_paths import load_paths
PATHS = load_paths()
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.io
import h5py

pd.set_option("display.max_columns", None); pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)

# ---- EDIT THIS BLOCK --------------------------------------------------------
H5AD_PATH = PATHS["human_h5ad"]          # config/paths.yaml
OUT_DIR = PATHS["human_subset_dir"]
CELLTYPE_COL = "celltypes_final"   # paper's 21 cell types (Exc_L2-3, Exc_L3-5, Exc_L4-6_1 ...)
FINE_COL = "celltype_r1"           # finer labels transferred from the Allen human reference
DONOR_COL = "Donor"
STATUS_COL = "Disease_Status"      # 0 = neurotypical control, 1 = psychiatric case
KEEP_CONTROLS_ONLY = True
KEEP_PREFIXES = ("Exc",)           # use ("Exc", "In") to also keep inhibitory neurons
MAX_PER_DONOR_PER_TYPE = 200       # downsampling cap
SEED = 0
# -----------------------------------------------------------------------------

# anndata helper for reading one element (works with anndata 0.9 - 0.12)
try:
    from anndata.io import read_elem
except ImportError:
    from anndata.experimental import read_elem


# ==== Helper functions (no need to read) ====================================
def describe(f):
    """Print what is inside the file without loading it."""
    print("\n=== File contents (nothing loaded yet) ===")
    for key in f.keys():
        obj = f[key]
        if isinstance(obj, h5py.Dataset):
            print(f"  {key:8s} dense array, shape {obj.shape}, {obj.dtype}")
        else:
            enc = obj.attrs.get("encoding-type", "")
            shape = obj.attrs.get("shape", "")
            sub = list(obj.keys())[:8]
            print(f"  {key:8s} {enc} {shape}  contains: {sub}")


def pick_matrix(f):
    """Choose where the raw counts live: layers/counts > raw/X > X."""
    if "layers" in f and "counts" in f["layers"]:
        return "layers/counts", "var"
    if "raw" in f and "X" in f["raw"]:
        return "raw/X", "raw/var"
    return "X", "var"


def read_rows(elem, rows):
    """Read only the given (sorted) rows of a matrix stored on disk."""
    if isinstance(elem, h5py.Dataset):                       # dense
        return sp.csr_matrix(elem[rows, :])
    enc = elem.attrs.get("encoding-type", "csr_matrix")
    shape = tuple(elem.attrs["shape"])
    if enc != "csr_matrix":
        sys.exit(f">>> Matrix is stored as '{enc}' (column-wise); this reader expects CSR.")
    indptr = elem["indptr"][:]
    data_ds, idx_ds = elem["data"], elem["indices"]
    chunks_d, chunks_i, new_ptr = [], [], [0]
    # read consecutive rows in blocks to keep disk access efficient
    blocks = np.split(rows, np.where(np.diff(rows) != 1)[0] + 1)
    for n, blk in enumerate(blocks):
        a, b = indptr[blk[0]], indptr[blk[-1] + 1]
        chunks_d.append(data_ds[a:b]); chunks_i.append(idx_ds[a:b])
        lens = np.diff(indptr[blk[0]: blk[-1] + 2])
        new_ptr.extend(new_ptr[-1] + np.cumsum(lens))
        if n % 2000 == 0:
            print(f"    read {n+1}/{len(blocks)} blocks", end="\r")
    print()
    return sp.csr_matrix((np.concatenate(chunks_d), np.concatenate(chunks_i), np.array(new_ptr)),
                         shape=(len(rows), shape[1]))


# ==== BLOCK 1: look inside the file and read the cell metadata ===============
# Prints what the .h5ad contains and the cell-type / donor / disease columns.
with h5py.File(H5AD_PATH, "r") as f:
    describe(f)

    print("\nReading cell metadata (obs) ...")
    obs = read_elem(f["obs"])
    print("obs columns:", list(obs.columns))
    for col in [CELLTYPE_COL, DONOR_COL]:
        if col not in obs.columns:
            sys.exit(f"\n>>> Column '{col}' not found. Pick the right name from the list above and edit the script.")
    print("\nCell types:\n", obs[CELLTYPE_COL].value_counts())
    if FINE_COL in obs.columns:
        print("\nFine (Allen) labels:\n", obs[FINE_COL].value_counts())
    if STATUS_COL in obs.columns:
        print("\nDisease status:\n", obs[STATUS_COL].value_counts())

    # ==== BLOCK 2: choose nuclei ==============================================
    # Control donors, excitatory types, at most MAX_PER_DONOR_PER_TYPE per donor x type.
    mask = obs[CELLTYPE_COL].astype(str).str.startswith(KEEP_PREFIXES).to_numpy()
    if KEEP_CONTROLS_ONLY and STATUS_COL in obs.columns:
        mask &= obs[STATUS_COL].astype(str).isin(["0", "0.0", "False", "Control", "control"]).to_numpy()
    sel = obs.loc[mask, [DONOR_COL, CELLTYPE_COL]].copy()
    sel["row"] = np.flatnonzero(mask)
    print(f"\nNuclei after cell-type/control filter: {len(sel):,} from {sel[DONOR_COL].nunique()} donors")

    rng = np.random.default_rng(SEED)
    keep = []
    for _, grp in sel.groupby([DONOR_COL, CELLTYPE_COL], observed=True):
        r = grp["row"].to_numpy()
        if len(r) > MAX_PER_DONOR_PER_TYPE:
            r = rng.choice(r, MAX_PER_DONOR_PER_TYPE, replace=False)
        keep.append(r)
    rows = np.sort(np.concatenate(keep))
    print(f"Nuclei after downsampling: {len(rows):,}")

    # ==== BLOCK 3: read the counts of just those nuclei from disk ==============
    mat_key, var_key = pick_matrix(f)
    print(f"\nReading expression for selected nuclei from '{mat_key}' ...")
    X = read_rows(f[mat_key], rows)
    var = read_elem(f[var_key])

v = X.data[:100000]
is_integer = bool(np.allclose(v, np.round(v)))
print(f"Whole-number counts: {is_integer}")
if not is_integer:
    print(">>> WARNING: these do not look like raw counts. Scripts 16-17 will treat them as already normalised.")

# ==== BLOCK 4: raw-count check and gene symbols ================================
# gene symbols (the index may be Ensembl IDs)
genes = pd.Series(var.index.astype(str))
if genes.str.startswith("ENSG").mean() > 0.5:
    for c in ["gene_symbols", "gene_symbol", "gene_name", "feature_name", "symbol", "gene", "gene_ids"]:
        if c in var.columns and not var[c].astype(str).str.startswith("ENSG").all():
            genes = var[c].astype(str).reset_index(drop=True); print("Gene names taken from column:", c); break
print("First genes:", list(genes[:5]))

# ==== BLOCK 5: write the output folder (counts.mtx, genes, barcodes, metadata) ====
os.makedirs(OUT_DIR, exist_ok=True)
scipy.io.mmwrite(os.path.join(OUT_DIR, "counts.mtx"), X.T.tocoo())    # genes x nuclei
genes.to_csv(os.path.join(OUT_DIR, "genes.tsv"), index=False, header=False)
sub_obs = obs.iloc[rows]
pd.Series(sub_obs.index.astype(str)).to_csv(os.path.join(OUT_DIR, "barcodes.tsv"), index=False, header=False)
meta_cols = [c for c in [DONOR_COL, CELLTYPE_COL, FINE_COL, "major_celltypes", "Age", "Sex", STATUS_COL,
                         "total_counts", "n_genes"] if c in sub_obs.columns]
sub_obs[meta_cols].to_csv(os.path.join(OUT_DIR, "metadata.csv"))
with open(os.path.join(OUT_DIR, "counts_are_raw.txt"), "w") as fh:
    fh.write(str(is_integer) + "\n")
print("\nWrote", OUT_DIR, ": counts.mtx, genes.tsv, barcodes.tsv, metadata.csv")

if FINE_COL in sub_obs.columns:
    print("\nPaper labels (columns) vs Allen labels (rows) - shows where the human L4 cells are:")
    print(pd.crosstab(sub_obs[FINE_COL], sub_obs[CELLTYPE_COL]))
