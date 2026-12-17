""" Created on 12/07/2026 @author: huijeong

Selects the Allen connectivity experiments whose injection is mostly in MD + AM and entirely in
thalamus, for connectivity_density_by_AP.py and md_density_by_AP.py.

Criteria:
  - MD + AM >= MIN_MD_AM % of the injection volume (Allen ProjectionStructureUnionize, both
    hemispheres; AM includes AMd and AMv)
  - the experiment has a public record (SectionDataSet) and is a standard anterograde tracing
    experiment (PRODUCTS): target-defined (Ai75 + CAV-Cre), Alzheimer model and aging control
    experiments are left out
  - grey matter outside thalamus (TH, which in the Allen ontology includes the habenula) is less
    than MAX_NON_TH % of the injection. Fiber tracts and ventricles are not counted as contamination.
  - projection density in ORBm + ORBvl (mOFC + vlOFC) of the injected hemisphere is at least
    MIN_OFC_DENSITY: detected axon pixels / all pixels of the two regions together (Allen's
    projection_density definition). ORBl (lOFC) is not used.

OUTPUT (SAVE_DIR):
  md_am_experiments.csv     kept experiments sorted by MD + AM (high to low), with injection composition
  md_am_excluded.csv        experiments passing MIN_MD_AM but excluded, with the reason
"""
import os

import pandas as pd
import requests

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from allen_utils import RESULTS_DIR, base, structure_tree

MIN_MD_AM = 50          # % of the injection in MD + AM
MAX_NON_TH = 1          # % of the injection in grey matter outside thalamus
OFC = ["ORBm", "ORBvl"]     # OFC subregions used (mOFC + vlOFC)
MIN_OFC_DENSITY = 0.005     # projection density in OFC of the injected hemisphere
PRODUCTS = {"ConnProj", "ConnAntCreEGFP", "ConnAntCreSypEGFP"}

SAVE_DIR = os.path.join(RESULTS_DIR, "experiment_selection")
os.makedirs(SAVE_DIR, exist_ok=True)


def query(criteria):
    out, start = [], 0
    while True:
        r = requests.get(f"{base}/api/v2/data/query.json?criteria={criteria}"
                         f",rma::options[num_rows$eq2000][start_row$eq{start}]", timeout=180).json()
        out += r["msg"]
        start += 2000
        if start >= r["total_rows"]:
            return out


tree = structure_tree()
sid = {v["acronym"]: k for k, v in tree.items()}
TH, FIBERS, VENTRICLES = sid["TH"], sid["fiber tracts"], sid["VS"]

# injection volume in MD, AM and in total for every experiment with any injection in MD or AM
rows = query("model::ProjectionStructureUnionize,rma::criteria,[is_injection$eqtrue],[hemisphere_id$eq3],"
             f"[structure_id$in{sid['MD']},{sid['AM']}],[projection_volume$gt0]")
vol = pd.DataFrame(rows).pivot_table(index="section_data_set_id", columns="structure_id",
                                     values="projection_volume", fill_value=0)
ids = ",".join(map(str, vol.index))
total = {r["section_data_set_id"]: r["projection_volume"] for r in query(
    "model::ProjectionStructureUnionize,rma::criteria,[is_injection$eqtrue],[hemisphere_id$eq3],"
    f"[structure_id$eq{sid['root']}],[section_data_set_id$in{ids}]")}
pct_md = 100 * vol.get(sid["MD"], 0) / vol.index.map(total)
pct_am = 100 * vol.get(sid["AM"], 0) / vol.index.map(total)
cand = [e for e in vol.index if pct_md[e] + pct_am[e] >= MIN_MD_AM]

meta = {m["id"]: m for m in query("model::SectionDataSet,rma::criteria,"
                                  f"[id$in{','.join(map(str, cand))}],rma::include,products,"
                                  "specimen(donor(transgenic_lines))")}
kept, excluded = [], []
for e in cand:
    row = {"experiment": e, "pct_MD": round(pct_md[e], 1), "pct_AM": round(pct_am[e], 1),
           "pct_MD_AM": round(pct_md[e] + pct_am[e], 1)}
    m = meta.get(e)
    if m is None:
        excluded.append({**row, "reason": "no public record"})
        continue
    products = {p["abbreviation"] for p in m["products"]}
    row["line"] = ",".join(t["name"] for t in m["specimen"]["donor"]["transgenic_lines"]) or "WT"
    row["product"] = ",".join(sorted(products))
    if m["failed"] or not products & PRODUCTS:
        excluded.append({**row, "reason": f"product {row['product']}" + (" (failed)" if m["failed"] else "")})
        continue

    # injection composition over the finest structures listed (no listed child)
    inj = query(f"model::ProjectionStructureUnionize,rma::criteria,[section_data_set_id$eq{e}],"
                "[is_injection$eqtrue],[hemisphere_id$in1,2,3]")
    side = {h: sum(r["projection_volume"] for r in inj if r["hemisphere_id"] == h and r["structure_id"] == sid["root"])
            for h in (1, 2)}
    inj = [r for r in inj if r["hemisphere_id"] == 3 and r["projection_volume"] > 0]
    listed = {r["structure_id"] for r in inj}
    parents = {tree[s]["path"][-2] for s in listed if s in tree and len(tree[s]["path"]) > 1}
    leaves = sorted((r for r in inj if r["structure_id"] not in parents and r["structure_id"] in tree),
                    key=lambda r: -r["projection_volume"])
    pct = {r["structure_id"]: 100 * r["projection_volume"] / total[e] for r in leaves}
    non_th = {s: p for s, p in pct.items()
              if not {TH, FIBERS, VENTRICLES} & set(tree[s]["path"])}
    row.update({"injected": "right" if side[2] > side[1] else "left",
                "injection_volume_mm3": round(total[e], 4),
                "pct_non_thalamus": round(sum(non_th.values()), 1),
                "non_thalamus": ", ".join(f"{tree[s]['acronym']} {p:.1f}" for s, p in
                                          sorted(non_th.items(), key=lambda x: -x[1]) if p >= 0.05),
                "composition": ", ".join(f"{tree[s]['acronym']} {p:.1f}" for s, p in list(pct.items())[:6])})
    if row["pct_non_thalamus"] >= MAX_NON_TH:
        excluded.append({**row, "reason": f"{row['pct_non_thalamus']}% outside thalamus"})
        continue

    # projection density in mOFC + vlOFC of the injected hemisphere
    proj = query(f"model::ProjectionStructureUnionize,rma::criteria,[section_data_set_id$eq{e}],"
                 f"[is_injection$eqfalse],[hemisphere_id$eq{2 if row['injected'] == 'right' else 1}],"
                 f"[structure_id$in{','.join(str(sid[r]) for r in OFC)}]")
    for r in proj:
        row[f"density_{tree[r['structure_id']]['acronym']}"] = round(r["projection_density"], 4)
    row["density_OFC"] = round(sum(r["sum_projection_pixels"] for r in proj) / sum(r["sum_pixels"] for r in proj), 4)
    if row["density_OFC"] < MIN_OFC_DENSITY:
        excluded.append({**row, "reason": f"OFC (ORBm + ORBvl) density {row['density_OFC']}"})
    else:
        kept.append(row)

kept = pd.DataFrame(kept).sort_values("pct_MD_AM", ascending=False)
kept.to_csv(os.path.join(SAVE_DIR, "md_am_experiments.csv"), index=False)
pd.DataFrame(excluded).sort_values("pct_MD_AM", ascending=False).to_csv(
    os.path.join(SAVE_DIR, "md_am_excluded.csv"), index=False)
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 60)
print(kept[["experiment", "line", "pct_MD", "pct_AM", "pct_MD_AM", "pct_non_thalamus", "density_OFC", "injected",
            "composition"]].to_string(index=False))
print(pd.DataFrame(excluded)[["experiment", "pct_MD_AM", "reason"]].to_string(index=False))
print(f"saved to {SAVE_DIR}")
