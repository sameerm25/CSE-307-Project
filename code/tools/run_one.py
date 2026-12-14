"""Travel depth for any one structure (not part of the reproduction; for trying other molecules).

    python code/tools/run_one.py data/structures/1mk5.pdb --ligand BTN
    python code/tools/run_one.py path/to/file.pdb [--ligand HEM] [--picture]
    python code/tools/run_one.py 1ATJ --ligand HEM --picture     # 4-letter ID not on disk: downloaded from RCSB

Prints the depth statistics and writes to outputs/run_one/:
    <name>_depth.pdb     atoms with travel depth in the B-factor column
    <name>_surface.npz   the triangulated surface with a depth for every point
    <name>_picture.png   with --picture: depth-coloured surface (needs PyMOL)
"""
import argparse, os, sys

CODE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, CODE)
from experiments.paths import bootstrap
bootstrap(__file__)                                # use .venv/ if the libraries are not installed here

import numpy as np
from traveldepth import compute_travel_depth, load_structure, write_depth_pdb
from traveldepth.analysis import atom_depths, binding_site_points, permutation_p_value

ap = argparse.ArgumentParser()
ap.add_argument("structure", help="PDB / mmCIF file, or a 4-character PDB ID")
ap.add_argument("--ligand", help="residue name of the ligand, e.g. BTN (first copy in the file is used)")
ap.add_argument("--probe", type=float, default=1.8)
ap.add_argument("--grid", type=float, default=1.0)
ap.add_argument("--picture", action="store_true", help="also draw a depth-coloured picture (needs PyMOL)")
a = ap.parse_args()

path = a.structure
if not os.path.exists(path) and len(path) == 4:
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from fetch_structures import fetch
    path = fetch(path)

macro, lig, _ = load_structure(path, a.ligand)
res = compute_travel_depth(macro.coords, macro.radii, probe=a.probe, grid=a.grid,
                           oversample=max(1, int(round(a.grid / 0.5))))
d = res.vert_depth
print("%s: %d heavy atoms, %d surface points, surface area %.0f A^2" % (path, len(macro), len(d), res.vert_area.sum()))
print("travel depth over the whole surface: mean %.1f A, max %.1f A" % (d.mean(), d.max()))
if a.ligand:
    if len(lig) == 0:
        sys.exit("ligand %s not found in the file" % a.ligand)
    site = binding_site_points(res.verts, lig.coords)
    if len(site) == 0:
        print("no surface point within 4 A of the ligand (ligand enclosed in a cavity?)")
    else:
        print("binding site (%d surface points): mean %.1f A, max %.1f A" % (len(site), d[site].mean(), d[site].max()))
        p = permutation_p_value(d, site, n_perm=1_000_000)
        print("permutation p-value: %s" % ("< 1e-6 (no random draw was as deep)" if p == 0 else "%.2g" % p))

from experiments import paths
out_dir = os.path.join(paths.OUT, "run_one")
os.makedirs(out_dir, exist_ok=True)
stem = os.path.join(out_dir, os.path.splitext(os.path.basename(path))[0])
write_depth_pdb(stem + "_depth.pdb", macro, atom_depths(res.verts, d, macro.coords, macro.radii))
np.savez_compressed(stem + "_surface.npz", verts=res.verts.astype(np.float32), faces=res.faces.astype(np.int32),
                    depth=d.astype(np.float32))
print("wrote outputs/run_one/%s_depth.pdb and %s_surface.npz" % ((os.path.basename(stem),) * 2))
if a.picture:
    from traveldepth import viz
    picture = stem + "_picture.png"
    look = None
    if len(lig):
        look = lig.coords.mean(0) + 3 * (lig.coords.mean(0) - res.verts.mean(0))
    vmax = viz.render(picture, res.verts, res.faces, d, look_from=look, ligand_coords=lig.coords if len(lig) else None)
    viz.add_colorbar(picture, vmax, title=os.path.basename(path))
    print("wrote outputs/run_one/%s" % os.path.basename(picture))
