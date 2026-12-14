"""
Travel depth (Coleman & Sharp, J. Mol. Biol. 2006, 362:441-458).

Travel depth of a point on the molecular surface = the shortest distance a
solvent probe has to travel, staying outside the molecule, to get from that
point to the convex hull of the molecular surface.

The paper approximates this on a cubic grid.  This module follows the same
phases, in the same order:

    1. build a triangulated molecular surface            (paper: GRASP, 1.8 A probe)
    2. remove enclosed cavities                          ("preprocessing")
    3. embed everything in a cubic grid, 1 A spacing     ("mapping onto grid")
    4. convex hull of the surface points                 (paper: Qhull)
    5. classify every grid cube as O / B / S / I         ("classifying grid points")
    6. propagate depth from the O cubes with Dijkstra    ("assignment of travel depth")
    7. each surface point gets the depth of its cube

The one place where we cannot do what the authors did is step 1: GRASP is not
freely redistributable, so the molecular surface is built here from scratch
(grid-based "rolling probe" construction + marching cubes).  The definition of
the surface is the same; only the program that triangulates it differs.

This file is a library used by every step.  Run on its own, it shows the
algorithm on one structure:

    python code/traveldepth/core.py                         streptavidin (1MK5)
    python code/traveldepth/core.py data/structures/1a0q.pdb

prints the number of surface points, the grid size, how many cubes fell in
each class (O, B, S, I), the mean and maximum travel depth, and the time each
phase took.
"""
from __future__ import annotations

if __name__ == "__main__":                        # run directly: make code/ importable, use .venv/
    import os as _os
    import sys as _sys
    _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
    from experiments.paths import bootstrap
    bootstrap(__file__)

import os
from dataclasses import dataclass, field

import numpy as np
from scipy import ndimage
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import ConvexHull
from skimage import measure

# Grid-cube classes, named as in the paper (Figure 1).
CLASS_I = 0  # centre inside the molecule, cube holds no surface point  -> ignored
CLASS_S = 1  # centre inside the molecule, cube holds >= 1 surface point
CLASS_B = 2  # centre between the molecular surface and the convex hull
CLASS_O = 3  # centre outside the convex hull                          -> depth 0

# The 13 "forward" neighbour offsets; with their mirror images they give the
# 26 neighbours of a cube (6 share a face, 12 an edge, 8 a corner).
_HALF_OFFSETS = [
    (dx, dy, dz)
    for dx in (-1, 0, 1)
    for dy in (-1, 0, 1)
    for dz in (-1, 0, 1)
    if (dx, dy, dz) > (0, 0, 0)
]


@dataclass
class TravelDepthResult:
    verts: np.ndarray            # (M, 3) surface points, in the input coordinate frame (A)
    faces: np.ndarray            # (F, 3) triangles, indices into verts
    vert_depth: np.ndarray       # (M,)  travel depth of each surface point (A)
    vert_area: np.ndarray        # (M,)  surface area carried by each surface point (A^2)
    origin: np.ndarray           # (3,)  position of grid cube (0, 0, 0)
    grid: float                  # grid spacing (A)
    classes: np.ndarray          # (K, L, M) uint8, CLASS_* of every cube
    depth_grid: np.ndarray       # (K, L, M) float, travel depth of every cube (A); inf = none
    hull: ConvexHull = field(repr=False)
    region_fine: np.ndarray = field(repr=False)   # fine grid: 0 = outside solvent, 1 = molecule, 2 = filled cavity
    fine_origin: np.ndarray = field(repr=False)
    fine_spacing: float = 0.5
    timings: dict = field(default_factory=dict)

    # -- convenience -------------------------------------------------------
    @property
    def mean_depth(self) -> float:
        return float(np.mean(self.vert_depth))

    @property
    def max_depth(self) -> float:
        return float(np.max(self.vert_depth))

    def region_of(self, points) -> np.ndarray:
        """0 / 1 / 2 (outside solvent / molecule / enclosed cavity) for arbitrary points."""
        idx = np.rint((np.asarray(points, float) - self.fine_origin) / self.fine_spacing).astype(int)
        inside = ((idx >= 0) & (idx < np.array(self.region_fine.shape))).all(axis=1)
        out = np.zeros(len(idx), dtype=np.uint8)
        out[inside] = self.region_fine[tuple(idx[inside].T)]
        return out

    def euclidean_depth(self) -> np.ndarray:
        """Straight-line distance from every surface point to the convex hull.

        This is the "naive" depth the paper argues against: it ignores the
        molecule and so short-circuits through it.
        """
        eq = self.hull.equations  # rows: outward unit normal n and offset d; inside <=> n.x + d <= 0
        out = np.empty(len(self.verts))
        for start in range(0, len(self.verts), 20000):
            v = self.verts[start:start + 20000]
            out[start:start + 20000] = np.min(-(v @ eq[:, :3].T + eq[:, 3]), axis=1)
        return np.maximum(out, 0.0)


# ---------------------------------------------------------------------------
# Step 1 + 2: molecular surface without cavities
# ---------------------------------------------------------------------------
def _molecular_surface_field(coords, radii, probe, h, pad):
    """Signed field on a fine grid: > 0 inside the molecular surface, < 0 outside.

    Molecular (solvent-excluded) surface, built the way Richards/Connolly
    define it:
      a) a probe centre cannot come closer to atom i than r_i + probe;
         everything else is "accessible" to the probe centre.
      b) the molecule is every point that the probe sphere can never cover,
         i.e. every point farther than `probe` from all accessible centres.
    """
    lo = coords.min(axis=0) - pad
    hi = coords.max(axis=0) + pad
    shape = np.ceil((hi - lo) / h).astype(int) + 1

    # (a) rasterise spheres of radius r_i + probe.
    inaccessible = np.zeros(shape, dtype=bool)
    for (x, y, z), r in zip(coords, radii + probe):
        i0 = np.maximum(np.floor((np.array([x, y, z]) - r - lo) / h).astype(int), 0)
        i1 = np.minimum(np.ceil((np.array([x, y, z]) + r - lo) / h).astype(int) + 1, shape)
        dx2 = (lo[0] + h * np.arange(i0[0], i1[0]) - x) ** 2
        dy2 = (lo[1] + h * np.arange(i0[1], i1[1]) - y) ** 2
        dz2 = (lo[2] + h * np.arange(i0[2], i1[2]) - z) ** 2
        ball = dx2[:, None, None] + dy2[None, :, None] + dz2[None, None, :] <= r * r
        inaccessible[i0[0]:i1[0], i0[1]:i1[1], i0[2]:i1[2]] |= ball

    # (b) distance from every point to the nearest accessible probe centre.
    dist = ndimage.distance_transform_edt(inaccessible, sampling=h)
    f = (dist - probe).astype(np.float32)   # > 0  <=>  inside the molecule
    return f, lo


def _fill_cavities(f):
    """Step 2. Solvent pockets with no opening to the outside are cavities.

    A probe in a cavity can never reach the convex hull, so travel depth is
    undefined there; the paper deletes those surface pieces.  We do the same
    by declaring the cavity volume part of the solid before triangulating.
    """
    free = f <= 0
    labels, _ = ndimage.label(free)            # connected regions of solvent
    outside = labels[0, 0, 0]                  # the corner of the box is bulk solvent
    cavity = free & (labels != outside)
    f[cavity] = 1.0
    return cavity


# ---------------------------------------------------------------------------
# The whole algorithm
# ---------------------------------------------------------------------------
def compute_travel_depth(coords, radii, probe=1.8, grid=1.0, oversample=2):
    """Travel depth for every point of the molecular surface.

    coords : (N, 3) atom centres (A).   radii : (N,) van der Waals radii (A).
    probe  : probe radius used for the molecular surface (paper: 1.8 A).
    grid   : spacing of the travel-depth grid (paper default: 1 A).
    oversample : the surface is triangulated on a grid `oversample` times
                 finer than `grid`, so that several surface points fall into
                 each travel-depth cube (as with the paper's triangulations).
    """
    import time
    t = {}
    t0 = time.time()
    coords = np.asarray(coords, dtype=float)
    radii = np.asarray(radii, dtype=float)
    k = int(oversample)
    h = grid / k
    # Room for the probe to roll around the outermost atom, plus a rim of
    # grid cubes so that the border of the box is certainly outside the hull.
    pad = radii.max() + probe + 2.0 * grid

    # ---- 1, 2: surface -----------------------------------------------------
    f, lo = _molecular_surface_field(coords, radii, probe, h, pad)
    region = (f > 0).astype(np.uint8)
    region[_fill_cavities(f)] = 2
    verts, faces, _, _ = measure.marching_cubes(f, level=0.0, spacing=(h, h, h))
    verts = verts.astype(float) + lo           # back to the input frame
    faces = faces.astype(np.int64)
    t['surface'] = time.time() - t0; t0 = time.time()

    # ---- 3: the travel-depth grid = every k-th point of the fine grid ------
    solid = f[::k, ::k, ::k] > 0
    shape = solid.shape
    origin = lo.copy()

    # ---- 4: convex hull of the surface points ------------------------------
    hull = ConvexHull(verts)
    eq = hull.equations

    # ---- 5: classify the cubes ---------------------------------------------
    classes = np.full(shape, CLASS_I, dtype=np.uint8)
    # outside / inside the hull (only needed for cubes whose centre is in solvent)
    free_idx = np.argwhere(~solid)
    centres = origin + grid * free_idx
    inside_hull = np.empty(len(centres), dtype=bool)
    for start in range(0, len(centres), 50000):
        c = centres[start:start + 50000]
        inside_hull[start:start + 50000] = np.all(c @ eq[:, :3].T + eq[:, 3] <= 1e-9, axis=1)
    classes[tuple(free_idx[inside_hull].T)] = CLASS_B
    classes[tuple(free_idx[~inside_hull].T)] = CLASS_O
    # cubes that contain surface points
    vcube = np.rint((verts - origin) / grid).astype(np.int64)
    vcube = np.minimum(np.maximum(vcube, 0), np.array(shape) - 1)
    has_point = np.zeros(shape, dtype=bool)
    has_point[tuple(vcube.T)] = True
    classes[solid & has_point] = CLASS_S
    t['classify'] = time.time() - t0; t0 = time.time()

    # ---- 6: neighbour graph + Dijkstra -------------------------------------
    n_nodes = classes.size
    flat = np.arange(n_nodes).reshape(shape)
    rows, cols, wts = [], [], []
    for off in _HALF_OFFSETS:
        sl_a = tuple(slice(max(0, -o), s - max(0, o)) for o, s in zip(off, shape))
        sl_b = tuple(slice(max(0, o), s - max(0, -o)) for o, s in zip(off, shape))
        a, b = classes[sl_a], classes[sl_b]
        # Paper's neighbour rule: O/B cubes are neighbours of adjacent O/B/S
        # cubes; S cubes are neighbours of adjacent O/B cubes.  Nothing touches
        # class I.  Two adjacent S cubes are NOT neighbours (see mesh edges
        # below).  O-O edges are skipped: both ends have depth 0 anyway.
        lo_c, hi_c = np.minimum(a, b), np.maximum(a, b)
        ok = (lo_c >= CLASS_S) & (hi_c >= CLASS_B) & (lo_c < CLASS_O)
        rows.append(flat[sl_a][ok]); cols.append(flat[sl_b][ok])
        wts.append(np.full(int(ok.sum()), np.sqrt(float(np.dot(off, off)))))

    # Extra neighbours defined by the edges of the molecular surface: if a
    # triangle edge runs from one cube into another, those cubes are
    # neighbours.  This is the ONLY way two S cubes are connected, which stops
    # depth leaking between two stretches of surface that pass within a grid
    # spacing of each other without actually being joined.
    vflat = np.ravel_multi_index(tuple(vcube.T), shape)
    e = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    ca, cb = vflat[e[:, 0]], vflat[e[:, 1]]
    keep = ca != cb
    pair = np.unique(np.sort(np.stack([ca[keep], cb[keep]], axis=1), axis=1), axis=0)
    ia = np.stack(np.unravel_index(pair[:, 0], shape), axis=1)
    ib = np.stack(np.unravel_index(pair[:, 1], shape), axis=1)
    cls_a, cls_b = classes.ravel()[pair[:, 0]], classes.ravel()[pair[:, 1]]
    adjacent = np.abs(ia - ib).max(axis=1) <= 1
    both_s = (cls_a == CLASS_S) & (cls_b == CLASS_S)
    both_o = (cls_a == CLASS_O) & (cls_b == CLASS_O)
    new = (both_s | ~adjacent) & ~both_o       # adjacent non-S/S pairs are already in
    rows.append(pair[new, 0]); cols.append(pair[new, 1])
    wts.append(np.linalg.norm((ia[new] - ib[new]).astype(float), axis=1))

    rows = np.concatenate(rows); cols = np.concatenate(cols); wts = np.concatenate(wts)
    graph = coo_matrix((wts, (rows, cols)), shape=(n_nodes, n_nodes)).tocsr()

    # Every class-O cube starts at depth 0; Dijkstra then finds, for every
    # other cube, the shortest path to ANY of them (equation 2 of the paper).
    cls_flat = classes.ravel()
    touched = np.zeros(n_nodes, dtype=bool)
    touched[rows] = True; touched[cols] = True
    sources = np.flatnonzero((cls_flat == CLASS_O) & touched)
    dist = dijkstra(graph, directed=False, indices=sources, min_only=True)
    dist[cls_flat == CLASS_O] = 0.0
    dist[cls_flat == CLASS_I] = np.inf
    depth_grid = (dist * grid).reshape(shape)  # grid units -> Angstrom
    t['dijkstra'] = time.time() - t0

    # ---- 7: surface points inherit the depth of their cube -----------------
    vert_depth = depth_grid[tuple(vcube.T)]

    # area carried by each surface point (a third of each adjacent triangle)
    tri = verts[faces]
    tri_area = 0.5 * np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1)
    vert_area = np.bincount(faces.ravel(), weights=np.repeat(tri_area / 3.0, 3), minlength=len(verts))

    return TravelDepthResult(
        verts=verts, faces=faces, vert_depth=vert_depth, vert_area=vert_area,
        origin=origin, grid=grid, classes=classes, depth_grid=depth_grid, hull=hull,
        region_fine=region, fine_origin=lo, fine_spacing=h, timings=t,
    )


if __name__ == "__main__":
    import sys
    from experiments import paths
    from traveldepth.structure import load_structure
    pdb = sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.STRUCTURES, "1mk5.pdb")
    macro, _, _ = load_structure(pdb)
    r = compute_travel_depth(macro.coords, macro.radii)
    names = {CLASS_O: "O (outside hull, depth 0)", CLASS_B: "B (between hull and surface)",
             CLASS_S: "S (holds surface points)", CLASS_I: "I (inside, never entered)"}
    print("%s: %d heavy atoms" % (os.path.basename(pdb), len(macro)))
    print("surface: %d points, %d triangles, area %.0f A^2" % (len(r.verts), len(r.faces), r.vert_area.sum()))
    print("grid: %d x %d x %d cubes of %.1f A" % (r.classes.shape + (r.grid,)))
    for c in (CLASS_O, CLASS_B, CLASS_S, CLASS_I):
        print("   %-30s %9d cubes" % (names[c], int((r.classes == c).sum())))
    print("travel depth: mean %.1f A, maximum %.1f A" % (r.mean_depth, r.max_depth))
    print("time: " + ", ".join("%s %.1f s" % kv for kv in r.timings.items()))
