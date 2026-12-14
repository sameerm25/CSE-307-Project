"""Step 1 (experiment 1): does our travel depth give the depths the paper prints?

    python code/experiments/step1_validation.py              (about 1 minute)

Reads:   data/validation_structures.txt     which example structures, what to measure
         data/paper_reference_values.txt    the paper's numbers (Table 2, colour bars)
         data/structures/<pdb>.pdb          the four example structures
Writes:  outputs/tables/validation.csv      one row per published quantity: ours, paper, difference
         outputs/tables/sensitivity.csv     binding-site depth at grid 0.5 / 1 / 2 A and after rotation
         outputs/depth_files/<pdb>_depth.pdb    per-atom depth in the B-factor column
         outputs/depth_files/<pdb>_surface.npz  triangulated surface with a depth per point
Prints:  each quantity, ours next to the paper's

For each structure in data/validation_structures.txt this computes the same
quantities the paper reports, then checks how much they change with grid
spacing and orientation.
"""
from __future__ import annotations

import os
import sys

if __name__ == "__main__":                        # run directly: make code/ importable, use .venv/
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from experiments.paths import bootstrap
    bootstrap(__file__)

import os
import time

import numpy as np

from traveldepth import compute_travel_depth, load_structure, write_depth_pdb
from traveldepth.analysis import atom_depths, binding_site_points, nearest_atom

from experiments import paths
from experiments.data_io import read_paper_values, read_validation_structures, structure_path

# How surface points are assigned to a DNA groove: a point belongs to a groove
# if the atom nearest to it is a base atom on that groove's edge of the base
# pair.  (The paper does not state its rule; this is the standard structural one.)
MAJOR_GROOVE_ATOMS = {"DA": {"N6", "N7", "C5", "C6", "C8"}, "DG": {"O6", "N7", "C5", "C6", "C8"},
                      "DC": {"N4", "C4", "C5", "C6"}, "DT": {"O4", "C4", "C5", "C6", "C7", "C5M"}}
MINOR_GROOVE_ATOMS = {"DA": {"N3", "C2", "C4"}, "DG": {"N2", "N3", "C2", "C4"},
                      "DC": {"O2", "C2"}, "DT": {"O2", "C2"}}

LABELS = {
    "site_avg": "binding site, average", "site_max": "binding site, maximum",
    "surface_max": "whole surface, maximum", "major_max": "major groove, maximum",
    "minor_max": "minor groove, maximum", "major_avg": "major groove, average",
    "minor_avg": "minor groove, average", "ion_depth": "depth at the bound Mg ion",
}


def measure(entry, structures_dir):
    """Run travel depth on one example structure.

    Returns (macro, ligand, result, values) where values maps a quantity key
    (the part after the dot in paper_reference_values.txt) to our number.
    """
    macro, lig, _ = load_structure(structure_path(structures_dir, entry["pdb"]), entry["ligand"])
    t = time.time()
    res = compute_travel_depth(macro.coords, macro.radii)            # paper settings: 1.8 A probe, 1 A grid
    seconds = time.time() - t
    d = res.vert_depth
    values = {"surface_max": res.max_depth}
    kind = entry["kind"]
    if kind in ("pocket", "tunnel"):
        site = binding_site_points(res.verts, lig.coords)
        values.update(site_avg=d[site].mean(), site_max=d[site].max())
    elif kind == "dna":
        owner = nearest_atom(res.verts, macro.coords, macro.radii)
        major = np.array([macro.names[i] in MAJOR_GROOVE_ATOMS.get(macro.resnames[i], ()) for i in owner])
        minor = np.array([macro.names[i] in MINOR_GROOVE_ATOMS.get(macro.resnames[i], ()) for i in owner])
        values.update(major_max=d[major].max(), minor_max=d[minor].max(),
                      major_avg=d[major].mean(), minor_avg=d[minor].mean())
    elif kind == "rna" and len(lig):
        site = binding_site_points(res.verts, lig.coords)
        values["ion_depth"] = d[site].mean()
    return macro, lig, res, values, seconds


def run_validation(entries, paper, structures_dir, tab_dir, depth_dir, log=print):
    """Experiment 1.  Writes <tab_dir>/validation.csv and per-structure files in <depth_dir>.

    Returns rows: dicts (structure, pdb, quantity, ours, paper, difference).
    """
    rows = []
    for entry in entries:
        macro, lig, res, values, seconds = measure(entry, structures_dir)
        log("  %s (%s): %d atoms, %d surface points, %.1f s"
            % (entry["pdb"].upper(), entry["name"], len(macro), len(res.verts), seconds))
        stem = os.path.join(depth_dir, entry["pdb"])
        # per-atom depth in the B-factor column, for any molecular viewer
        write_depth_pdb(stem + "_depth.pdb", macro, atom_depths(res.verts, res.vert_depth, macro.coords, macro.radii))
        # the triangulated surface with a depth per point (see code/tools/pymol_show_depth.py)
        np.savez_compressed(stem + "_surface.npz", verts=res.verts.astype(np.float32),
                            faces=res.faces.astype(np.int32), depth=res.vert_depth.astype(np.float32))
        for key, ours in values.items():
            ref = paper.get(entry["pdb"] + "." + key)
            rows.append(dict(structure="%s %s" % (entry["pdb"].upper(), entry["name"]), pdb=entry["pdb"],
                             quantity=LABELS[key], ours=round(float(ours), 1),
                             paper="" if ref is None else ref,
                             difference="" if ref is None else round(float(ours) - ref, 1)))
            log("      %-26s ours %5.1f A   paper %s" % (LABELS[key], ours, "  -" if ref is None else "%5.1f A" % ref))
    _write_csv(os.path.join(tab_dir, "validation.csv"), rows)
    return rows


def run_sensitivity(entries, structures_dir, tab_dir, log=print):
    """How much do grid spacing and molecule orientation change the answer?

    Uses the structures with a ligand pocket (1MK5 and 1A0Q).
    """
    rows = []
    rot = np.linalg.qr(np.random.default_rng(1).normal(size=(3, 3)))[0]      # a fixed random rotation
    settings = (("grid 1.0 A (paper default)", 1.0, None), ("grid 0.5 A", 0.5, None),
                ("grid 2.0 A", 2.0, None), ("grid 1.0 A, molecule rotated", 1.0, rot))
    for entry in entries:
        if entry["kind"] not in ("pocket", "tunnel"):
            continue
        macro, lig, _ = load_structure(structure_path(structures_dir, entry["pdb"]), entry["ligand"])
        for label, grid, R in settings:
            c, lc = (macro.coords, lig.coords) if R is None else (macro.coords @ R.T, lig.coords @ R.T)
            t = time.time()
            r = compute_travel_depth(c, macro.radii, grid=grid, oversample=max(1, int(round(grid / 0.5))))
            s = binding_site_points(r.verts, lc)
            rows.append(dict(pdb=entry["pdb"].upper(), setting=label,
                             site_avg=round(float(r.vert_depth[s].mean()), 1), site_max=round(float(r.vert_depth[s].max()), 1),
                             surface_mean=round(r.mean_depth, 1), surface_max=round(r.max_depth, 1),
                             seconds=round(time.time() - t, 1)))
            log("  %s %-30s site avg %5.1f  max %5.1f   surface mean %4.1f  max %5.1f  (%.1f s)" % (
                rows[-1]["pdb"], label, rows[-1]["site_avg"], rows[-1]["site_max"],
                rows[-1]["surface_mean"], rows[-1]["surface_max"], rows[-1]["seconds"]))
    _write_csv(os.path.join(tab_dir, "sensitivity.csv"), rows)
    return rows


def _write_csv(path, rows):
    import csv
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)


def run(log=print):
    """Step 1 as called by runProject.py: reads data/, writes outputs/tables and outputs/depth_files."""
    paths.make_output_folders()
    paper = read_paper_values(paths.PAPER_TXT)
    entries = read_validation_structures(paths.VALIDATION_TXT)
    rows = run_validation(entries, paper, paths.STRUCTURES, paths.TAB, paths.DEPTH, log)
    diffs = [abs(r["difference"]) for r in rows if r["difference"] != ""]
    log("\n  %d published values compared; largest difference %.1f A" % (len(diffs), max(diffs)))
    log("\n  Sensitivity to grid spacing and orientation:")
    run_sensitivity(entries, paths.STRUCTURES, paths.TAB, log)
    return rows


if __name__ == "__main__":
    run()
