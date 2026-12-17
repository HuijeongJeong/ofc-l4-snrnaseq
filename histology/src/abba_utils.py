""" Created on 11/03/2026 @author: huijeong

ABBA transforms (imglib2 RealTransformSequence serialized by ABBA), as in depth_profiles.py:
atlas (ML, DV, AP) mm -> section image pixel, and the section plane in atlas coordinates.
"""
import json

import numpy as np
from scipy.interpolate import RBFInterpolator


def affine(m):
    return np.r_[np.array(m, float).reshape(3, 4), [[0, 0, 0, 1]]]


def tps(t):
    """2D thin-plate spline srcPts -> tgtPts (imglib2 ThinplateSplineTransform), None if empty"""
    while "wrappedTransform" in t:
        t = t["wrappedTransform"]
    src, tgt = np.array(t["srcPts"], float).T, np.array(t["tgtPts"], float).T
    return RBFInterpolator(src, tgt, kernel="thin_plate_spline", degree=1) if len(src) else None


def load_sequence(path):
    d = json.load(open(path))
    seq = []
    for i in range(d["size"]):
        t = d[f"realTransform_{i}"]
        if t["type"] == "AffineTransform3D":
            seq.append(("affine", affine(t["affinetransform3d"])))
        elif t["type"] == "BoundedRealTransform":
            f = tps(t["realTransform"])
            if f is not None:
                seq.append(("tps", (f, np.array(t["interval_min"]), np.array(t["interval_max"]))))
        else:
            raise ValueError(t["type"])
    return seq


def apply(seq, pts):
    """atlas (N, 3) mm -> image pixel (N, 3); bounded TPS act only inside their interval"""
    pts = pts.copy()
    for kind, t in seq:
        if kind == "affine":
            pts = pts @ t[:3, :3].T + t[:3, 3]
        else:
            f, lo, hi = t
            inside = np.all((pts >= lo) & (pts <= hi), axis=1)
            pts[inside, :2] = f(pts[inside, :2])
    return pts


def section_plane(seq):
    """the section plane as atlas AP (mm) = a * ML + b * DV + c (pixel z = 0)"""
    first, rest = seq[0][1], [t for k, t in seq[1:] if k == "affine"]
    # after the first affine only the z row matters, and it must not depend on x, y
    z_row = np.array([0, 0, 1, 0.])
    for t in rest[::-1]:
        assert np.allclose(t[2, :2], 0), "in-plane transform mixes z"
        z_row = z_row @ t
    # pixel z = z_row[2] * (first[2] @ [x, y, z, 1]) + z_row[3] = 0
    k = first[2]
    target = -z_row[3] / z_row[2]
    return -k[0] / k[2], -k[1] / k[2], (target - k[3]) / k[2]
