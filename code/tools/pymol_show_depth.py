"""Look at a depth-coloured surface interactively in PyMOL.

In PyMOL (started from the project folder):

    run code/tools/pymol_show_depth.py
    show_depth outputs/depth_files/1mk5_surface.npz          # colour scale 0 .. max depth
    show_depth outputs/depth_files/1mk5_surface.npz, 14      # fixed scale 0 .. 14 A

Colours follow the paper: red = depth 0, green = half-way, blue = deepest.
The *_depth.pdb files can also be loaded directly; they carry per-atom depth
in the B-factor column:  load x_depth.pdb; show surface; spectrum b, red_green_blue
"""
import os, sys
import numpy as np
from pymol import cmd

sys.path.insert(0, os.path.join(os.getcwd(), "code"))
from traveldepth.viz import surface_cgo


def show_depth(npz, vmax=None, name=None):
    data = np.load(npz)
    vmax = float(vmax) if vmax else float(data["depth"].max())
    name = name or os.path.basename(npz).replace("_surface.npz", "") + "_depth"
    cmd.load_cgo(surface_cgo(data["verts"].astype(float), data["faces"].astype(int), data["depth"], vmax), name)
    cmd.set("two_sided_lighting", 1)
    cmd.zoom(name)
    print("%s: red = 0 A, green = %.1f A, blue = %.1f A" % (name, vmax / 2, vmax))


cmd.extend("show_depth", show_depth)
