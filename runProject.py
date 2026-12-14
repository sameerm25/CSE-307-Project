"""Reproduce Coleman & Sharp (2006), "Travel Depth, a New Shape Descriptor for
Macromolecules: Application to Ligand Binding", J. Mol. Biol. 362:441-458.

HOW TO RUN
==========
From the project folder (the one that contains code/ and data/):

    python3 runProject.py                  the whole reproduction (about 20 minutes with 2 processes)
    python3 runProject.py --workers 8      same, with 8 processes for step 2 (faster on an 8-core computer)
    python3 runProject.py --quick          60 complexes and fewer permutation draws (about 3 minutes)
    python3 runProject.py --no-pictures    skip the four 3-D PyMOL pictures

With no arguments it runs everything.  Nothing needs to be installed first:
if the required libraries (numpy, scipy, scikit-image, biopython, matplotlib)
are not installed for the Python that runs this script, the first run calls
setupProject.py, which builds a private environment in .venv/ inside this
folder (a few minutes, needs internet), and then continues with that
environment.  Later runs use .venv/ directly.  If the libraries are already
installed, for example in an environment made from environment.yml or
requirements.txt, they are used and nothing is installed.

WHAT IT RUNS, IN ORDER
======================
The reproduction is six scripts in code/experiments/.  This file runs them in
order; each one can also be run on its own with the command shown, as long as
the steps before it have been run.

  Step 0   python3 code/experiments/step0_tests.py
           Checks the travel-depth code on five artificial shapes whose depth is
           known (not in the paper).
           Reads: nothing.   Writes: outputs/tables/tests.txt

  Step 1   python3 code/experiments/step1_validation.py
           Experiment 1: travel depth of the paper's four example structures
           (1MK5, 1A0Q, 1BNA, 1FIR), compared with the depths the paper prints
           (Table 2 and figure colour bars); plus a grid-spacing / rotation check.
           Reads:  data/validation_structures.txt, data/paper_reference_values.txt,
                   data/structures/
           Writes: outputs/tables/validation.csv, outputs/tables/sensitivity.csv,
                   outputs/depth_files/

  Step 2   python3 code/experiments/step2_dataset.py [--workers N] [--quick]
           Experiment 2, part 1: for each of the 557 protein-ligand complexes,
           travel depth, the binding site, and the permutation test "is the
           binding site deeper than random spots on the same protein?".
           Reads:  data/dataset.txt, data/structures/
           Writes: outputs/tables/dataset_results.csv   (one row per complex)

  Step 3   python3 code/experiments/step3_statistics.py [--quick]
           Experiment 2, part 2: the paper's statistics over all complexes
           (share of significantly deep sites; depth vs protein size; depth vs
           binding affinity).
           Reads:  outputs/tables/dataset_results.csv
           Writes: outputs/tables/summary.json

  Step 4   python3 code/experiments/step4_figures.py [--quick] [--no-pictures]
           Reads the saved results and draws the figures that show the paper is
           reproduced: the paper's Figures 1-4, 6-9 and 11 (with the paper's
           fitted lines drawn next to ours), and comparison charts of our
           numbers against the paper's.
           Reads:  outputs/tables/, outputs/depth_files/, data/
           Writes: outputs/figures/*.png

  Step 5   python3 code/experiments/step5_report.py [--quick]
           Collects every number, ours next to the paper's, into one report.
           Reads:  outputs/tables/, outputs/figures/, data/paper_reference_values.txt
           Writes: outputs/RESULTS.md

OUTPUTS
=======
Everything is written to outputs/ (created if missing):

    outputs/RESULTS.md        start here: every number next to the paper's
    outputs/log.txt           everything printed during the run
    outputs/figures/          the figures (see README.txt for how to read each one)
    outputs/tables/           the numbers behind them (CSV / JSON / text)
    outputs/depth_files/      depth results for the four example structures

outputs/ may be emptied at any time; running this script again regenerates
everything.  If a run is interrupted, running it again keeps the complexes
already in outputs/tables/dataset_results.csv and computes only the rest.
"""
import argparse
import os
import sys
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, "code"))          # makes code/traveldepth and code/experiments importable

from experiments import paths  # noqa: E402  (standard library only, safe before the environment check)

if __name__ == "__main__":
    # If the libraries are not installed for this Python: on the first run, build .venv/ with
    # setupProject.py; then restart this script with .venv/'s Python.  So a single command,
    # "python3 runProject.py", sets up and runs the whole project on a new computer.
    paths.ensure_environment(__file__, auto_setup=True)


class Log:
    """Print to the screen and to outputs/log.txt."""

    def __init__(self, path):
        self.fh = open(path, "w")
        self.t0 = time.time()

    def __call__(self, msg=""):
        print(msg, flush=True)
        self.fh.write(msg + "\n"); self.fh.flush()

    def section(self, title):
        self("\n" + "=" * 78 + "\n%s   [%.0f s]\n" % (title, time.time() - self.t0) + "=" * 78)


def main():
    from experiments import step2_dataset
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help="60 complexes, 100,000 permutation draws")
    ap.add_argument("--workers", type=int, default=step2_dataset.DEFAULT_WORKERS,
                    help="parallel processes for step 2 (default: number of CPUs, at most 4)")
    ap.add_argument("--skip-tests", action="store_true", help="do not run step 0")
    ap.add_argument("--no-pictures", action="store_true", help="skip the 3-D PyMOL pictures")
    a = ap.parse_args()

    paths.make_output_folders()
    log = Log(os.path.join(paths.OUT, "log.txt"))
    from experiments import step0_tests, step1_validation, step3_statistics, step4_figures, step5_report

    if not a.skip_tests:
        log.section("Step 0: tests on artificial shapes with known depths")
        step0_tests.run(log)

    log.section("Step 1: travel depth of the paper's example structures (experiment 1)")
    step1_validation.run(log)

    log.section("Step 2: travel depth and permutation test for every complex (experiment 2)")
    step2_dataset.run(quick=a.quick, workers=a.workers, log=log)

    log.section("Step 3: the paper's statistics over the complexes")
    step3_statistics.run(quick=a.quick, log=log)

    log.section("Step 4: figures")
    step4_figures.run(quick=a.quick, pictures=not a.no_pictures, log=log)

    log.section("Step 5: report")
    step5_report.run(quick=a.quick, log=log)

    log("\nDone in %.0f s.  Start with outputs/RESULTS.md, then outputs/figures/." % (time.time() - log.t0))


if __name__ == "__main__":
    main()
