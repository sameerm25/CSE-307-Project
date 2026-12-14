"""Sanity checks on shapes whose travel depth is known in advance.

Run with:  python code/tests/test_synthetic.py      (or: python -m pytest code/tests -q)
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))   # the code/ folder
if __name__ == "__main__":
    from experiments.paths import bootstrap
    bootstrap(__file__)                            # use .venv/ if the libraries are not installed here

import numpy as np
from traveldepth import compute_travel_depth

R = 1.7           # every pseudo-atom is a carbon
STEP = 1.5        # lattice spacing of the pseudo-atoms


def lattice(nx, ny, nz):
    g = np.mgrid[0:nx, 0:ny, 0:nz].reshape(3, -1).T * STEP
    return g


def test_convex_body_has_no_depth():
    """A solid ball has no pockets: every surface point is (nearly) on the hull."""
    g = lattice(16, 16, 16)
    c = g[np.linalg.norm(g - g.mean(0), axis=1) <= 10.0]
    r = compute_travel_depth(c, np.full(len(c), R))
    assert np.isfinite(r.vert_depth).all()
    assert r.max_depth <= 2.0, r.max_depth   # bumps between atoms only


def test_straight_well():
    """A block with a vertical well: the bottom is about as deep as the well."""
    g = lattice(22, 22, 16)                       # 31.5 x 31.5 x 22.5 A block
    centre = g[:, :2].mean(0)
    top = g[:, 2].max()
    well_depth, well_radius = 13.5, 6.0
    in_well = (np.linalg.norm(g[:, :2] - centre, axis=1) < well_radius) & (g[:, 2] > top - well_depth)
    c = g[~in_well]
    r = compute_travel_depth(c, np.full(len(c), R))
    # hull top is at top + R; the well floor surface is at (top - well_depth) + R
    # (lattice rounding makes it +- one lattice step).
    assert abs(r.max_depth - well_depth) <= 2.5, r.max_depth


def test_bent_tunnel_is_deeper_than_straight_line():
    """An L-shaped blind tunnel: its end is close to a side wall in a straight
    line, but far away for a probe that has to stay outside the molecule.
    This is the "short-circuit" case travel depth was designed for."""
    g = lattice(24, 12, 20)                       # 34.5 x 16.5 x 28.5 A
    x, y, z = g.T
    ymid, top = y.mean(), z.max()
    vertical = (np.abs(x - 6.0) < 4.5) & (np.abs(y - ymid) < 4.5) & (z > top - 21.0)
    horizontal = (np.abs(z - (top - 18.0)) < 4.5) & (np.abs(y - ymid) < 4.5) & (x > 6.0) & (x < 27.0)
    c = g[~(vertical | horizontal)]
    r = compute_travel_depth(c, np.full(len(c), R))
    deepest = np.argmax(r.vert_depth)
    euclid = r.euclidean_depth()[deepest]
    # expected path: ~18 A down, then ~20 A sideways
    assert r.vert_depth[deepest] > 30.0, r.vert_depth[deepest]
    assert euclid < 12.0, euclid                  # straight through the wall
    assert r.verts[deepest, 0] > 20.0             # deepest point is at the far end of the tunnel


def test_closed_cavity_is_removed():
    """A hollow ball: the inner surface cannot reach the hull and must be dropped."""
    g = lattice(18, 18, 18)
    d = np.linalg.norm(g - g.mean(0), axis=1)
    c = g[(d <= 12.0) & (d >= 6.0)]
    r = compute_travel_depth(c, np.full(len(c), R))
    assert (r.region_fine == 2).sum() > 0
    assert r.region_of(g.mean(0)[None])[0] == 2
    assert np.isfinite(r.vert_depth).all()
    # no surface point is left near the centre of the ball
    assert np.linalg.norm(r.verts - g.mean(0), axis=1).min() > 9.0


def test_rotation_changes_little():
    """Depth is a property of the shape, not of how it sits in the grid."""
    g = lattice(22, 22, 16)
    centre = g[:, :2].mean(0); top = g[:, 2].max()
    c = g[~((np.linalg.norm(g[:, :2] - centre, axis=1) < 6.0) & (g[:, 2] > top - 13.5))]
    a = compute_travel_depth(c, np.full(len(c), R)).max_depth
    t = np.deg2rad(33.0); u = np.deg2rad(21.0)
    rot = np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]]) @ \
          np.array([[1, 0, 0], [0, np.cos(u), -np.sin(u)], [0, np.sin(u), np.cos(u)]])
    b = compute_travel_depth(c @ rot.T, np.full(len(c), R)).max_depth
    assert abs(a - b) <= 0.15 * a + 1.0, (a, b)   # paper: grid paths are at most ~11% too long


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn(); print("ok  ", name)
