""" Created on 10/30/2026 @author: huijeong

Proportional cortical depth of every right ORB voxel on the 25 um CCF grid.

Allen's Laplacian (cortical_coordinates/ccf_2017/laplacian_10.nrrd, 0 = pia, 1 = white matter) is
a potential, not a depth: in curved cortex like OFC one value does not mean one depth across the
region. So each voxel is traced through its gradient to pia and to white matter, and the depth is
(path length to pia) / (total path length). Streamlines that step out of cortex are snapped back to
the nearest cortical voxel; if that voxel is within EDGE of 0 or 1 the streamline has arrived.

OUTPUT (CACHE_DIR):
  laplacian_25.npy       Allen Laplacian at 25 um voxel centers (nearest of the 10 um grid)
  depth_prop_25.npy      proportional depth (0 pia - 1 white matter), NaN outside right ORB
  depth_thick_25.npy     total path length (cortical thickness) through the voxel, um
"""
import os

import numpy as np
from scipy import ndimage as ndi

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from allen_utils import CACHE_DIR, annotation_volume, cached, descendants_mask, read_nrrd, structure_tree

RES = 25
STEP = 0.5      # voxels
MAX_STEPS = 500
PIA, WM = 0.003, 0.997
EDGE = 0.15     # stepping out of cortex this close to 0 or 1 counts as reaching that surface

anno = annotation_volume(RES)
tree = structure_tree()
path = os.path.join(CACHE_DIR, "laplacian_25.npy")
if not os.path.exists(path):
    L = read_nrrd(cached("https://download.alleninstitute.org/informatics-archive/current-release/mouse_ccf/"
                         "cortical_coordinates/ccf_2017/laplacian_10.nrrd", "laplacian_10.nrrd"))
    centers = [np.minimum(((np.arange(n) + .5) * RES / 10).astype(int), s - 1) for n, s in zip(anno.shape, L.shape)]
    np.save(path, L[np.ix_(*centers)].astype(np.float32))
U = np.load(path)

orb = descendants_mask(anno, tree, "ORB")
orb[:, :, :anno.shape[2] // 2] = False
dom = U > 0
near = ndi.distance_transform_edt(~dom, return_distances=False, return_indices=True)
grad = np.stack(np.gradient(U[tuple(near)]), -1)
grad /= np.linalg.norm(grad, axis=-1, keepdims=True) + 1e-9
shape = np.array(U.shape)


def trace(seeds, sign, stop, edge):
    """path length (voxels) from each seed until stop(U) or leaving cortex where edge(U), following sign * gradient"""
    p = seeds.astype(float)
    length, done = np.zeros(len(p)), np.zeros(len(p), bool)
    for _ in range(MAX_STEPS):
        a = np.where(~done)[0]
        if not len(a):
            break
        i = np.clip(np.rint(p[a]).astype(int), 0, shape - 1)
        hit = stop(U[tuple(i.T)])
        done[a[hit]] = True
        a, i = a[~hit], i[~hit]
        p[a] += sign * STEP * grad[tuple(i.T)]
        length[a] += STEP
        i = np.clip(np.rint(p[a]).astype(int), 0, shape - 1)
        out = ~dom[tuple(i.T)]
        back = near[(slice(None),) + tuple(i[out].T)].T
        arrived = edge(U[tuple(back.T)])     # left cortex through its pia / white matter surface
        done[a[out][arrived]] = True
        p[a[out]] = back
    return length, done


seeds = np.argwhere(orb & dom)
to_pia, ok_p = trace(seeds, -1, lambda u: u <= PIA, lambda u: u < EDGE)
to_wm, ok_w = trace(seeds, 1, lambda u: u >= WM, lambda u: u > 1 - EDGE)
ok = ok_p & ok_w
print(f"traced {len(seeds)} ORB voxels; reached pia {ok_p.mean():.1%}, white matter {ok_w.mean():.1%}, both {ok.mean():.1%}")

depth, thick = np.full(U.shape, np.nan, np.float32), np.full(U.shape, np.nan, np.float32)
s = seeds[ok]
depth[tuple(s.T)] = to_pia[ok] / (to_pia[ok] + to_wm[ok])
thick[tuple(s.T)] = (to_pia[ok] + to_wm[ok]) * RES
np.save(os.path.join(CACHE_DIR, "depth_prop_25.npy"), depth)
np.save(os.path.join(CACHE_DIR, "depth_thick_25.npy"), thick)

for r in ("ORB", "ORBm", "ORBl", "ORBvl"):
    m = descendants_mask(anno, tree, r) & np.isfinite(depth)
    print(r, "thickness um p5/50/95", np.percentile(thick[m], [5, 50, 95]).round())
    for l in ("1", "2/3", "5", "6a"):
        ids = [k for k, v in tree.items() if v["acronym"] == (r if r != "ORB" else "ORBl") + l] if r != "ORB" else \
            [k for k, v in tree.items() if v["acronym"] in ("ORBm" + l, "ORBl" + l, "ORBvl" + l)]
        k = np.isin(anno, ids) & m
        print(f"  L{l}: Laplacian p5/50/95 {np.percentile(U[k], [5, 50, 95]).round(2)}  proportional {np.percentile(depth[k], [5, 50, 95]).round(2)}")
