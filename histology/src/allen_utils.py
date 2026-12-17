""" Created on 10/28/2026 @author: huijeong

Shared paths and helpers for the Allen connectivity / ISH scripts.

HIST_DIR    histology working data (config/paths.yaml: histology_data_dir) - allen_cache/, ish_pool/, qupath_pool/
RESULTS_DIR results/histology in the repository (config/paths.yaml: results_dir)
"""
import gzip
import os
import sys
from pathlib import Path

import numpy as np
import requests

base = "http://api.brain-map.org"
BREGMA_CCF = 5400           # µm, CCFv3 AP of bregma (IBL convention)
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "config"))
from repo_paths import load_paths  # noqa: E402

_PATHS = load_paths()
HIST_DIR = _PATHS["histology_data_dir"]                              # histology working data
RESULTS_DIR = os.path.join(_PATHS["results_dir"], "histology")       # all analysis outputs
CACHE_DIR = os.path.join(HIST_DIR, "allen_cache")
os.makedirs(CACHE_DIR, exist_ok=True)


def read_nrrd(path):
    """minimal nrrd reader (raw/gzip). returns array indexed (AP, DV, ML) for Allen volumes"""
    with open(path, "rb") as f:
        raw = f.read()
    head, body = raw.split(b"\n\n", 1)
    hdr = dict(l.split(": ", 1) for l in head.decode().splitlines()[1:] if ": " in l and not l.startswith("#"))
    dtype = {"float": "<f4", "double": "<f8", "unsigned int": "<u4", "uint32": "<u4", "uint32_t": "<u4",
             "unsigned short": "<u2", "uint16": "<u2", "unsigned char": "u1", "uint8": "u1"}[hdr["type"]]
    sizes = [int(s) for s in hdr["sizes"].split()]
    if hdr["encoding"] in ("gzip", "gz"):
        body = gzip.decompress(body)
    return np.frombuffer(body, dtype=dtype).reshape(sizes, order="F")


def cached(url, fname, params=None):
    path = os.path.join(CACHE_DIR, fname)
    if not os.path.exists(path):
        print(f"downloading {fname} ...")
        r = requests.get(url, params=params)
        r.raise_for_status()
        with open(path, "wb") as f:
            f.write(r.content)
    return path


def projection_volumes(exp_id, res=25):
    """projection density (float32) and data mask of a connectivity experiment, (AP, DV, ML)"""
    pd_vol = read_nrrd(cached(f"{base}/grid_data/download_file/{exp_id}?image=projection_density&resolution={res}",
                              f"exp{exp_id}_projection_density_{res}.nrrd")).astype(np.float32)
    mask = read_nrrd(cached(f"{base}/grid_data/download_file/{exp_id}?image=data_mask&resolution={res}",
                            f"exp{exp_id}_data_mask_{res}.nrrd"))
    return pd_vol, mask


def annotation_volume(res=25):
    return read_nrrd(cached("http://download.alleninstitute.org/informatics-archive/current-release/"
                            f"mouse_ccf/annotation/ccf_2017/annotation_{res}.nrrd", f"annotation_{res}.nrrd"))


def nissl_volume(res=25):
    """Allen Nissl reference (ara_nissl) registered to CCFv3"""
    return read_nrrd(cached("http://download.alleninstitute.org/informatics-archive/current-release/"
                            f"mouse_ccf/ara_nissl/ara_nissl_{res}.nrrd", f"ara_nissl_{res}.nrrd"))


def structure_tree():
    """{structure_id: {"acronym", "name", "path": [ancestor ids ... self]}}"""
    def flatten(node, path, out):
        path = path + [node["id"]]
        out[node["id"]] = {"acronym": node["acronym"], "name": node["name"], "path": path}
        for c in node["children"]:
            flatten(c, path, out)
        return out
    return flatten(requests.get(f"{base}/api/v2/structure_graph_download/1.json").json()["msg"][0], [], {})


def descendants_mask(anno, tree, acronym):
    """boolean mask of voxels annotated as `acronym` or any of its descendants"""
    sid = next(k for k, v in tree.items() if v["acronym"] == acronym)
    ids = [k for k, v in tree.items() if sid in v["path"]]
    return np.isin(anno, ids)


def mdam_groups(min_pct=50):
    """MD / AM experiments from select_md_am_experiments.py split by injection composition:
    MD = MD >= min_pct % of the injection, AM = AM >= min_pct %, mixed = neither.
    Returns {group: {experiment: label}}; MD sorted by % MD, AM by % AM, mixed by % MD + AM, high to low."""
    import pandas as pd
    sel = pd.read_csv(os.path.join(RESULTS_DIR, "experiment_selection", "md_am_experiments.csv"))
    group = np.where(sel.pct_MD >= min_pct, "MD", np.where(sel.pct_AM >= min_pct, "AM", "mixed"))
    key = {"MD": "pct_MD", "AM": "pct_AM", "mixed": "pct_MD_AM"}
    return {g: {r.experiment: f"{r.line.split('-')[0].split(',')[0]}\nMD {r.pct_MD:.0f} / AM {r.pct_AM:.0f}%"
                for r in sel[group == g].sort_values(k, ascending=False).itertuples()}
            for g, k in key.items()}
