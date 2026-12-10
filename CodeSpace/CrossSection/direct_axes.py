"""Versioned truth axes. All coordinates are generated; reco geometry stays frozen."""

from dataclasses import dataclass

import numpy as np

from .likelihood import M

PT = np.array([1., 2., 3., 4., 5., 6., 8., 10.])
NQP = 2 * (len(PT)-1)


@dataclass(frozen=True)
class Axes:
    name: str
    schema: str
    radius: np.ndarray
    split: np.ndarray

    @property
    def size(self):
        return NQP * 2 * (len(self.radius)-1)


def axes(name, schema, r, anchors):
    return Axes(name, schema, np.asarray(r), M * np.asarray(anchors)[None,:] /
                (.5*(PT[1:]+PT[:-1]))[:,None])


COARSE = axes("coarse", "hyperdir_direct_v1", [0.,1.8,3.,5.,10.,20.,120.], [.9,2.4,4.,7.5,15.,24.])
MATERIAL = axes("material", "hyperdir_material_v1",
                [0.,1.5,2.1,3.,4.,5.,6.,8.,10.,12.5,15.,17.5,20.,25.,30.,35.,120.],
                [.75,1.8,2.55,3.5,4.5,5.5,7.,9.,11.25,13.75,16.25,18.75,22.5,27.5,32.5,42.])
GRIDS = {g.name: g for g in (COARSE, MATERIAL)}


def truth_bin(q, pt, r, ct, grid=COARSE):
    p = np.searchsorted(PT, pt, side="right") - 1
    j = np.searchsorted(grid.radius, r, side="right") - 1
    nr = len(grid.radius)-1
    ok = ((q == 0) | (q == 1)) & (p >= 0) & (p < len(PT)-1) & (j >= 0) & (
        j < nr) & np.isfinite(ct) & (ct >= 0)
    out = np.full(p.shape, -1, dtype=int)
    u, v = p[ok], j[ok]
    out[ok] = (((q[ok] * (len(PT)-1) + u) * nr + v) * 2 + (ct[ok] >= grid.split[u, v]))
    return out
