"""Pictures of depth-coloured surfaces, in the style of Figures 2-5 of the paper.

The paper colours the triangulated surface red (depth 0) -> green -> blue
(deepest) and displays it in PyMOL.  We do the same: the triangles are handed
to PyMOL as a "compiled graphics object" (CGO) with one colour per vertex.

Needs PyMOL (installed by setupProject.py when possible).

This file is a library used by step 4.  Run on its own, it draws one picture:

    python code/traveldepth/viz.py picture.png                              1MK5 with biotin
    python code/traveldepth/viz.py picture.png data/structures/1a0q.pdb HEP

writes picture.png: the molecular surface coloured red (depth 0) -> green ->
blue (deepest), with the ligand's atoms as white spheres and a colour bar.
"""
from __future__ import annotations

if __name__ == "__main__":                        # run directly: make code/ importable, use .venv/
    import os as _os
    import sys as _sys
    _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
    from experiments.paths import bootstrap
    bootstrap(__file__)

import numpy as np


def depth_colors(depth, vmax):
    """Red (0) -> green (vmax / 2) -> blue (vmax), linear in between."""
    t = np.clip(np.asarray(depth, float) / float(vmax), 0.0, 1.0)
    r = np.clip(1.0 - 2.0 * t, 0, 1)
    g = 1.0 - np.abs(2.0 * t - 1.0)
    b = np.clip(2.0 * t - 1.0, 0, 1)
    return np.stack([r, g, b], axis=1)


def vertex_normals(verts, faces):
    tri = verts[faces]
    fn = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    n = np.zeros_like(verts)
    for i in range(3):
        np.add.at(n, faces[:, i], fn)
    n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-12)
    return n


def surface_cgo(verts, faces, depth, vmax, flip_normals=True):
    """Flat list PyMOL understands: BEGIN TRIANGLES, (COLOR, NORMAL, VERTEX) x 3 per triangle, END."""
    from pymol import cgo
    col = depth_colors(depth, vmax)
    nrm = vertex_normals(verts, faces)
    if flip_normals:          # marching cubes normals point into the solid here
        nrm = -nrm
    f = faces.ravel()
    block = np.empty((len(f), 12))
    block[:, 0] = cgo.COLOR;  block[:, 1:4] = col[f]
    block[:, 4] = cgo.NORMAL; block[:, 5:8] = nrm[f]
    block[:, 8] = cgo.VERTEX; block[:, 9:12] = verts[f]
    return [cgo.BEGIN, cgo.TRIANGLES] + block.ravel().tolist() + [cgo.END]


def _view_matrix(direction):
    """Rotation that puts `direction` (model frame) along the camera's +z (towards the viewer)."""
    z = np.asarray(direction, float); z /= np.linalg.norm(z)
    up = np.array([0.0, 1.0, 0.0]) if abs(z[1]) < 0.9 else np.array([1.0, 0.0, 0.0])
    x = np.cross(up, z); x /= np.linalg.norm(x)
    y = np.cross(z, x)
    return np.stack([x, y, z])           # rows = camera axes expressed in model coordinates


def render(png, verts, faces, depth, vmax=None, look_from=None, ligand_coords=None,
           width=1400, height=1100, hull=None, title=None):
    """Ray-trace one picture.  look_from = a point the camera looks at the molecule from
    (direction: molecule centre -> look_from); default: towards the deepest surface point."""
    import pymol
    from pymol import cmd
    if not getattr(render, "_launched", False):
        pymol.finish_launching(["pymol", "-cq"])
        render._launched = True
    cmd.reinitialize()
    vmax = float(np.max(depth)) if vmax is None else float(vmax)
    cmd.load_cgo(surface_cgo(verts, faces, depth, vmax), "depth_surface")
    centre = verts.mean(axis=0)
    if ligand_coords is not None and len(ligand_coords):
        for i, (x, y, z) in enumerate(ligand_coords):
            cmd.pseudoatom("ligand", pos=[float(x), float(y), float(z)], name="L%d" % i)
        cmd.show_as("spheres", "ligand"); cmd.set("sphere_scale", 0.6, "ligand"); cmd.color("white", "ligand")
    if hull is not None:                 # convex hull edges, as in Figure 3
        from pymol import cgo
        obj = [cgo.LINEWIDTH, 1.0, cgo.BEGIN, cgo.LINES, cgo.COLOR, 0.45, 0.45, 0.45]
        seen = set()
        for s in hull.simplices:
            for a, b in ((s[0], s[1]), (s[1], s[2]), (s[2], s[0])):
                if (min(a, b), max(a, b)) in seen:
                    continue
                seen.add((min(a, b), max(a, b)))
                obj += [cgo.VERTEX, *hull.points[a].tolist(), cgo.VERTEX, *hull.points[b].tolist()]
        obj.append(cgo.END)
        cmd.load_cgo(obj, "hull")
    if look_from is None:
        look_from = verts[int(np.argmax(depth))]
    rot = _view_matrix(np.asarray(look_from, float) - centre)
    # distance at which the whole object fits into PyMOL's 20-degree field of view
    pts = verts if hull is None else hull.points
    cam = (pts - centre) @ rot.T                  # coordinates along the camera's x, y, z axes
    half = max(np.abs(cam[:, 1]).max(), np.abs(cam[:, 0]).max() * height / width)
    depth_extent = float(np.abs(cam[:, 2]).max())
    dist = 1.06 * half / np.tan(np.deg2rad(10.0)) + depth_extent
    view = list(rot.T.ravel()) + [0.0, 0.0, -dist] + centre.tolist() + \
           [dist - 1.2 * depth_extent, dist + 1.2 * depth_extent, -20.0]
    cmd.set_view(view)
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1); cmd.set("specular", 0.15); cmd.set("ambient", 0.35)
    cmd.set("two_sided_lighting", 1); cmd.set("ray_shadows", 0)
    cmd.png(png, width=width, height=height, dpi=150, ray=1)
    return vmax


def add_colorbar(png, vmax, label="travel depth (Å)", title=None):
    """Stamp the red-green-blue scale (0 .. vmax) under a rendered picture."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    img = plt.imread(png)
    h, w = img.shape[:2]
    fig = plt.figure(figsize=(w / 200, h / 200 * 1.18), dpi=200)
    ax = fig.add_axes([0, 0.12, 1, 0.83]); ax.imshow(img); ax.axis("off")
    if title:
        fig.text(0.5, 0.97, title, ha="center", va="center", fontsize=9)
    cax = fig.add_axes([0.25, 0.065, 0.5, 0.022])
    cmap = LinearSegmentedColormap.from_list("rgb", [(1, 0, 0), (0, 1, 0), (0, 0, 1)])
    cax.imshow(np.linspace(0, 1, 256)[None, :], aspect="auto", cmap=cmap, extent=[0, vmax, 0, 1])
    cax.set_yticks([]); cax.set_xticks([0, vmax / 2, vmax])
    cax.set_xticklabels(["0", "%.1f" % (vmax / 2), "%.1f" % vmax], fontsize=7)
    cax.set_xlabel(label, fontsize=7, labelpad=1)
    fig.savefig(png, dpi=200); plt.close(fig)


if __name__ == "__main__":
    import os
    import sys
    from experiments import paths
    from traveldepth import compute_travel_depth, load_structure
    out = sys.argv[1] if len(sys.argv) > 1 else "depth_picture.png"
    pdb = sys.argv[2] if len(sys.argv) > 2 else os.path.join(paths.STRUCTURES, "1mk5.pdb")
    lig_name = sys.argv[3] if len(sys.argv) > 3 else ("BTN" if len(sys.argv) <= 2 else None)
    macro, lig, _ = load_structure(pdb, lig_name)
    r = compute_travel_depth(macro.coords, macro.radii)
    look = None
    if len(lig):
        look = lig.coords.mean(0) + 3 * (lig.coords.mean(0) - r.verts.mean(0))
    vmax = render(out, r.verts, r.faces, r.vert_depth, look_from=look, ligand_coords=lig.coords if len(lig) else None)
    add_colorbar(out, vmax, title=os.path.basename(pdb))
    print("wrote %s (colour scale 0 to %.1f A)" % (out, vmax))
