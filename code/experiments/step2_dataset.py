"""Step 2 (experiment 2, part 1): travel depth for every protein-ligand complex.

    python code/experiments/step2_dataset.py                  all 557 complexes (about 20 min with 2 processes)
    python code/experiments/step2_dataset.py --workers 8      same, 8 processes in parallel
    python code/experiments/step2_dataset.py --quick          60 complexes, 100,000 draws (about 2 min)

Reads:   data/dataset.txt                    the complexes (PDB ID, ligand name, affinity)
         data/structures/<pdb>.pdb           their structures
Writes:  outputs/tables/dataset_results.csv  one row per complex (--quick: dataset_results_quick.csv)
Prints:  progress every 25 complexes

If the CSV file already exists, complexes already in it are skipped, so an
interrupted run continues where it stopped.  Delete the file to start over.

For each complex in data/dataset.txt this computes what the paper computes
for each PDBbind entry:

    d_site    average travel depth of the binding-site surface points
    d_all     average travel depth of the whole protein surface
    p_value   permutation test: is the binding site deeper than random?
    plus the protein's size, the buried surface area, depth histograms,
    and where the ligand sits (open pocket or sealed cavity).

Rows are appended to a CSV file as each complex finishes, so an interrupted
run continues where it stopped when started again.
"""
from __future__ import annotations

import os
import sys

if __name__ == "__main__":                        # run directly: make code/ importable, use .venv/
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from experiments.paths import bootstrap
    bootstrap(__file__)

import csv
import os
import time
import traceback
from multiprocessing import Pool

import numpy as np

from traveldepth import compute_travel_depth, load_structure
from traveldepth.analysis import binding_site_points, buried_area, permutation_p_value

from experiments import paths
from experiments.data_io import read_dataset

FIELDS = ["pdb", "status", "ligand", "neglogK", "n_heavy_atoms", "n_ligand_atoms", "n_surface_points",
          "n_site_points", "d_site", "d_site_max", "d_rest", "d_all", "d_all_max", "p_value", "n_perm",
          "buried_area", "lig_atoms_outside", "lig_atoms_in_cavity", "lig_atoms_in_solid",
          "n_travel_gt_euclid", "n_travel_gt_euclid_1A", "n_travel_gt_euclid_5A", "oversample", "seconds",
          "hist_all", "hist_site"]
HIST_BINS = np.arange(0, 101)      # 1 A bins, 0-100 A, for the depth histograms (paper Figure 7)


def process_complex(job):
    """Everything for one complex.  Never raises: problems are recorded in 'status'."""
    pdb, ligand, neglogK, path, n_perm = job
    row = dict.fromkeys(FIELDS, "")
    row.update(pdb=pdb, ligand=ligand, neglogK=neglogK)
    t0 = time.time()
    try:
        macro, lig, _ = load_structure(path, ligand)
        row.update(n_heavy_atoms=len(macro), n_ligand_atoms=len(lig))
        if len(lig) == 0:
            # e.g. peptide ligands listed as "4-mer": not a single residue name in the file
            row["status"] = "ligand_not_in_file"
        elif len(macro) < 50:
            row["status"] = "no_macromolecule"
        else:
            _analyse(row, macro, lig, n_perm)
    except Exception as exc:
        row["status"] = "error: %s" % (str(exc).replace(",", ";")[:80] or type(exc).__name__)
        traceback.print_exc()
    row["seconds"] = "%.1f" % (time.time() - t0)
    return row


def _analyse(row, macro, lig, n_perm):
    # Very large assemblies: triangulate on the 1 A grid instead of 0.5 A to save memory.
    # (Never needed for this dataset; kept so that big structures still run.)
    box = np.prod(macro.coords.max(0) - macro.coords.min(0) + 2 * (1.8 + 1.8 + 2.0))
    k = 2 if box * 8 < 60e6 else 1
    res = compute_travel_depth(macro.coords, macro.radii, probe=1.8, grid=1.0, oversample=k)
    depth = res.vert_depth

    # Where are the ligand atoms: outside solvent (0), inside the molecule (1), sealed cavity (2)?
    region = res.region_of(lig.coords)
    row.update(n_surface_points=len(depth), d_all="%.3f" % depth.mean(), d_all_max="%.3f" % depth.max(),
               lig_atoms_outside=int((region == 0).sum()), lig_atoms_in_solid=int((region == 1).sum()),
               lig_atoms_in_cavity=int((region == 2).sum()), oversample=k)

    # Travel depth vs straight-line distance to the hull
    diff = depth - res.euclidean_depth()
    row.update(n_travel_gt_euclid=int((diff > 0).sum()), n_travel_gt_euclid_1A=int((diff > 1).sum()),
               n_travel_gt_euclid_5A=int((diff > 5).sum()))

    # Binding site: nearest surface point to each ligand atom, if within 4 A (paper's rule)
    site = binding_site_points(res.verts, lig.coords, cutoff=4.0)
    row["n_site_points"] = len(site)
    row["buried_area"] = "%.1f" % buried_area(macro.coords, macro.radii, lig.coords, lig.radii)
    row["hist_all"] = " ".join(map(str, np.histogram(depth, HIST_BINS)[0]))
    row["hist_site"] = " ".join(map(str, np.histogram(depth[site], HIST_BINS)[0]))
    if len(site) == 0:
        row["status"] = "no_surface_within_4A"
        return
    rest = np.ones(len(depth), bool); rest[site] = False
    row.update(d_site="%.3f" % depth[site].mean(), d_site_max="%.3f" % depth[site].max(),
               d_rest="%.3f" % depth[rest].mean(),
               p_value=repr(permutation_p_value(depth, site, n_perm=n_perm, seed=0)), n_perm=n_perm,
               status="ok")


def run_dataset(complexes, structures_dir, out_csv, n_perm=1_000_000, workers=2, log=print):
    """Process every complex not yet in out_csv; return all rows of out_csv."""
    done = set()
    if os.path.exists(out_csv):
        done = {r["pdb"] for r in csv.DictReader(open(out_csv))}
    jobs = []
    for c in complexes:
        if c["pdb"] in done:
            continue
        path = os.path.join(structures_dir, c["pdb"] + ".pdb")
        if not os.path.exists(path):
            log("  missing structure file %s (python code/tools/fetch_structures.py %s)" % (path, c["pdb"]))
            continue
        jobs.append((c["pdb"], c["ligand"], c["neglogK"], path, n_perm))
    log("  %d complexes to compute, %d already in %s" % (len(jobs), len(done), os.path.basename(out_csv)))

    if jobs:
        new_file = not os.path.exists(out_csv)
        t0 = time.time()
        with open(out_csv, "a", newline="") as fh, Pool(workers, maxtasksperchild=20) as pool:
            w = csv.DictWriter(fh, FIELDS)
            if new_file:
                w.writeheader()
            for i, row in enumerate(pool.imap_unordered(process_complex, jobs), 1):
                w.writerow(row); fh.flush()
                if i % 25 == 0 or i == len(jobs):
                    el = time.time() - t0
                    log("  %4d/%d done, %.0f s elapsed, about %.0f s left"
                        % (i, len(jobs), el, el / i * (len(jobs) - i)))
    wanted = {c["pdb"] for c in complexes}
    return [r for r in csv.DictReader(open(out_csv)) if r["pdb"] in wanted]


QUICK_N_COMPLEXES = 60
QUICK_N_PERM = 100_000
FULL_N_PERM = 1_000_000
DEFAULT_WORKERS = min(os.cpu_count() or 1, 4)


def select_complexes(quick):
    """All complexes of data/dataset.txt, or 60 evenly spaced ones for --quick."""
    complexes = read_dataset(paths.DATASET_TXT)
    if quick:
        complexes = complexes[::max(1, len(complexes) // QUICK_N_COMPLEXES)][:QUICK_N_COMPLEXES]
    return complexes


def run(quick=False, workers=DEFAULT_WORKERS, log=print):
    """Step 2 as called by runProject.py.  Returns the rows of the results CSV."""
    paths.make_output_folders()
    complexes = select_complexes(quick)
    n_perm = QUICK_N_PERM if quick else FULL_N_PERM
    log("  %d complexes, %d permutation draws each, %d worker processes" % (len(complexes), n_perm, workers))
    return run_dataset(complexes, paths.STRUCTURES, paths.dataset_csv(quick), n_perm=n_perm, workers=workers, log=log)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="Step 2: travel depth and permutation test for every complex.")
    ap.add_argument("--quick", action="store_true", help="60 complexes and 100,000 permutation draws")
    ap.add_argument("--workers", type=int, default=DEFAULT_WORKERS, help="parallel processes (default %(default)s)")
    a = ap.parse_args()
    run(quick=a.quick, workers=a.workers)
