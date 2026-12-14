================================================================================
TRAVEL DEPTH: A REPRODUCTION OF COLEMAN & SHARP (2006)
================================================================================

This project reproduces

    R. G. Coleman and K. A. Sharp, "Travel Depth, a New Shape Descriptor for
    Macromolecules: Application to Ligand Binding", J. Mol. Biol. 362:441-458
    (2006).

The paper defines the travel depth of a point on a molecule's surface: the
shortest distance a solvent probe must travel, without passing through the
molecule, to get from that point to the molecule's convex hull. It then shows
that small-molecule ligands bind in significantly deep places on proteins.

The project repeats the paper's two experiments:

  Experiment 1  Travel depth of example structures from the paper, compared
                with the depths the paper prints (its Table 2 and figure colour
                bars).
  Experiment 2  For 557 protein-ligand complexes from the PDBbind database:
                is each ligand's binding site deeper than random spots on the
                same protein (the paper's hypothesis)? How does depth relate to
                protein size and to binding affinity?

Everything is Python. The contents of this file:

    1. Quick start
    2. Setup
    3. Folder layout
    4. The scripts, one by one: what each does, how to run it, what it produces
    5. The outputs: what each file is and how to read it
    6. Why the outputs show that the paper's results were reproduced
    7. How the data was chosen
    8. Troubleshooting


1. QUICK START
--------------

From the project folder (the one that contains code/ and data/):

    python3 runProject.py

(On Windows: py runProject.py.) That single command runs the whole
reproduction. Nothing needs to be installed first: if the required libraries
are not installed for the Python that runs it, the first run sets up a private
environment in .venv/ inside the project folder (a few minutes; needs an
internet connection) and then continues. The full run then takes about 20
minutes with 2 processes. Then open outputs/RESULTS.md and the figures in
outputs/figures/.


2. SETUP
--------

The project needs Python 3.10 or newer and a few libraries: NumPy, SciPy,
scikit-image, Biopython and Matplotlib, plus PyMOL for the 3-D pictures. There
are three ways to provide them; any one is enough.

  a) Do nothing. runProject.py checks for the libraries when it starts. If
     they are missing, it runs setupProject.py by itself (described below),
     then continues with the environment that built.

  b) Run the setup yourself first, to see it separately:

         python3 setupProject.py

  c) Use your own environment, made from one of the environment files, and
     run the project inside it (see "The environment files" below). If the
     libraries are already there, runProject.py installs nothing.

setupProject.py installs the libraries into a private environment in the
folder .venv/ inside the project, so nothing is installed into your system
Python. Run on its own:

    python3 setupProject.py

It works on macOS, Windows and Linux. Expected output: five numbered steps,
then

    Setup complete. The tests passed.

    To run the project, from this folder:
        python3 runProject.py --workers 8

The first run takes a few minutes, mostly downloading. Running it again is safe:
it reuses what is already installed. What it does:

  [1] Picks a Python 3.10-3.14 to build the environment with, because PyMOL
      has ready-made packages only for those versions. If the Python you start
      it with is older or newer, it looks for another one on the computer (for
      example Homebrew's python3.14) and uses that.
  [2] Creates .venv/, or rebuilds it if it was made with an unsuitable Python.
  [3] Installs the libraries listed in requirements.txt.
  [4] Installs PyMOL. If that fails, everything except the four 3-D pictures
      still works, and the message says how to get PyMOL.
  [5] Runs the five tests on artificial shapes (step 0 below).

Options: --no-pymol (skip PyMOL), --recreate (rebuild .venv/ from scratch),
--python PATH (use this Python), --conda (use conda and environment.yml
instead of .venv/; you must then run "conda activate traveldepth" in each new
terminal).

The environment files:

    requirements.txt   the libraries, for pip (used by setupProject.py)
    environment.yml    the same, for conda:
                           conda env create -f environment.yml
                           conda activate traveldepth

After setup there is nothing to activate: runProject.py and every script in
code/ notice when the libraries are missing from the Python that started them
and restart themselves with the Python in .venv/. If you set up an
environment some other way, activate it and use "python" as usual.

With an environment file instead of setupProject.py:

    pip:    python3 -m venv myenv
            source myenv/bin/activate           (Windows: myenv\Scripts\activate)
            pip install -r requirements.txt
            python runProject.py

    conda:  conda env create -f environment.yml
            conda activate traveldepth
            python runProject.py


3. FOLDER LAYOUT
----------------

    runProject.py          runs the whole reproduction (section 4.1)
    setupProject.py        one-step setup (section 2)
    README.txt             this file
    requirements.txt       libraries, for pip
    environment.yml        libraries, for conda
    pytest.ini             tells pytest where the tests are
    code/
      experiments/         the reproduction, as six numbered step scripts
        step0_tests.py
        step1_validation.py
        step2_dataset.py
        step3_statistics.py
        step4_figures.py
        step5_report.py
        data_io.py         helper: reads the text files in data/
        paths.py           helper: where every folder is
      traveldepth/         the travel-depth algorithm (a Python package)
        core.py            the algorithm
        structure.py       reading PDB files
        analysis.py        binding site, permutation test, buried area
        viz.py             3-D pictures
      tools/               extra helpers, not needed for the reproduction
        run_one.py
        fetch_structures.py
        pymol_show_depth.py
      tests/
        test_synthetic.py  the five artificial-shape tests
    data/
      dataset.txt                  the 557 protein-ligand complexes
      validation_structures.txt    the paper's example structures, what to measure
      paper_reference_values.txt   the paper's numbers we compare with
      SOURCES.txt                  where each data file came from
      structures/                  561 structure files (.pdb) from the Protein Data Bank
    outputs/                       empty until runProject.py runs (section 5)

The three .txt files in data/ are the inputs. They are plain text, one record
per line, with # for comments, and each describes its columns at the top. The
paper's numbers are kept in paper_reference_values.txt rather than in the
code, so every comparison can be traced to one place.


4. THE SCRIPTS, ONE BY ONE
--------------------------

All commands are typed in a terminal, from the project folder. Every script
also works when started from another folder, because it finds the project
folder from its own location.

4.1 runProject.py: the whole reproduction
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    python3 runProject.py

Runs steps 0 to 5 below, in order, and writes everything to outputs/. With no
arguments it runs the complete reproduction. It takes about 20 minutes with 2
processes; almost all of that is step 2. On a computer where the libraries are
not installed, the first run begins with the setup of section 2 (a few
minutes), printing what it does, and then runs the steps. Options:

    --workers N      run step 2 on N processes at once (default: the number of
                     CPU cores, at most 4). On an 8-core computer use
                     --workers 8.
    --quick          60 of the 557 complexes and 100,000 instead of 1,000,000
                     permutation draws: about 3 minutes, to check that
                     everything works. Writes dataset_results_quick.csv and
                     summary_quick.json, and its report says it is a quick run.
    --no-pictures    skip the four 3-D PyMOL pictures
    --skip-tests     skip step 0

Expected screen output: a header for each step, the results as they are
computed, and at the end

    Done in ... s.  Start with outputs/RESULTS.md, then outputs/figures/.

Everything printed is also saved to outputs/log.txt. outputs/ may be emptied
at any time; running runProject.py again regenerates everything. If a run is
interrupted, running it again keeps the complexes that step 2 already finished
and computes only the rest.

4.2 The six step scripts (code/experiments/)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

runProject.py runs these in order. Each can also be run on its own, as long as
the steps it reads from have been run.

STEP 0: code/experiments/step0_tests.py
    Checks the travel-depth code on five artificial shapes whose depth is known
    in advance. These are not in the paper; they confirm that the algorithm
    behaves correctly before it is compared with the paper.

        python3 code/experiments/step0_tests.py

    Reads:    nothing; the shapes are built in code/tests/test_synthetic.py
    Writes:   outputs/tables/tests.txt
    Expected: five "passed" lines and "5 of 5 tests passed". Takes about 20
              seconds.

STEP 1: code/experiments/step1_validation.py   (experiment 1)
    Computes travel depth for the paper's four example structures and compares
    each depth the paper prints with ours. It then recomputes two of them with
    a finer grid (0.5 A), a coarser grid (2 A) and a rotated molecule, to show
    the answer does not depend on those choices.

        python3 code/experiments/step1_validation.py

    Reads:    data/validation_structures.txt, data/paper_reference_values.txt,
              data/structures/{1mk5,1a0q,1bna,1fir}.pdb
    Writes:   outputs/tables/validation.csv
              outputs/tables/sensitivity.csv
              outputs/depth_files/<id>_depth.pdb and <id>_surface.npz
    Expected: for each structure, each quantity with ours and the paper's
              value, for example
                  binding site, average      ours   8.5 A   paper   8.5 A
              then "11 published values compared; largest difference 1.3 A",
              then the sensitivity table. Takes about 1 minute.

STEP 2: code/experiments/step2_dataset.py   (experiment 2, part 1)
    For each of the 557 protein-ligand complexes: computes travel depth over
    the protein surface; finds the binding site (the nearest surface point to
    each ligand atom, if within 4 A, as in the paper); and runs the permutation
    test. That test draws the same number of surface points at random from the
    same protein 1,000,000 times and counts how often the random group is
    deeper on average than the real binding site; that fraction is the p-value.
    It also records protein size, binding affinity, buried surface area, and
    whether the ligand is sealed inside the protein.

        python3 code/experiments/step2_dataset.py                 all 557
        python3 code/experiments/step2_dataset.py --workers 8     8 processes
        python3 code/experiments/step2_dataset.py --quick         60 complexes

    Reads:    data/dataset.txt, data/structures/<id>.pdb
    Writes:   outputs/tables/dataset_results.csv, one row per complex
              (with --quick: dataset_results_quick.csv)
    Expected: "557 complexes to compute", then a progress line every 25
              complexes with the time left. Takes about 20 minutes with 2
              processes. Complexes already in the CSV file are skipped, so an
              interrupted run continues where it stopped.

STEP 3: code/experiments/step3_statistics.py   (experiment 2, part 2)
    Computes the paper's statistics over all complexes. It first leaves out
    ligands sealed inside the protein, where travel depth is undefined, as
    the paper does. Then it computes: how many binding sites are significantly
    deep; the depth distributions; line fits of depth against protein size;
    and line fits of depth against binding affinity.

        python3 code/experiments/step3_statistics.py
        python3 code/experiments/step3_statistics.py --quick

    Reads:    outputs/tables/dataset_results.csv   (from step 2)
    Writes:   outputs/tables/summary.json
    Expected (full run), each next to the paper's value:
        analysed 493 complexes; significantly deep binding sites: 484 (98.2%)
            paper: 839 of 887 (94.6%)
        surface depth vs size:  R^2 = 0.83   paper 0.84
        site depth vs size:     R^2 = 0.36   paper 0.47
        site depth vs affinity: R^2 = 0.045  paper 0.020
    Takes a few seconds.

STEP 4: code/experiments/step4_figures.py
    Reads the saved results of steps 1-3, plus the paper's values from data/,
    and draws the figures that show the paper is reproduced. Section 5 says how
    to read each one.

        python3 code/experiments/step4_figures.py
        python3 code/experiments/step4_figures.py --quick
        python3 code/experiments/step4_figures.py --no-pictures

    Reads:    outputs/tables/validation.csv, sensitivity.csv,
              dataset_results.csv; outputs/depth_files/*_surface.npz;
              data/paper_reference_values.txt; data/validation_structures.txt
              and data/structures/ (to mark the ligand in the pictures)
    Writes:   outputs/figures/*.png: 13 figures, or 9 without PyMOL
    Expected: one "wrote outputs/figures/..." line per figure. Takes about 1
              minute.

STEP 5: code/experiments/step5_report.py
    Collects every number into one report, ours next to the paper's.

        python3 code/experiments/step5_report.py
        python3 code/experiments/step5_report.py --quick

    Reads:    outputs/tables/ (tests.txt, validation.csv, sensitivity.csv,
              summary.json), the list of files in outputs/figures/,
              data/paper_reference_values.txt
    Writes:   outputs/RESULTS.md
    Expected: "wrote outputs/RESULTS.md (13 figures listed)". Instant.

If a step is run before the step it depends on, it stops with a message naming
the missing file and the script that makes it.

4.3 Helpers in code/experiments/
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

data_io.py
    Reads the three text files in data/; the step scripts use it. On its own,
    it checks that the data files are readable and complete:

        python3 code/experiments/data_io.py

    Expected:
        data/dataset.txt: 557 complexes, released 1982-2005, affinity -logK 2.2 to 11.9
        data/validation_structures.txt: 4 structures (1MK5, 1A0Q, 1BNA, 1FIR)
        data/paper_reference_values.txt: 32 values
        data/structures/: all structure files present

paths.py
    Defines where every folder is (data/, outputs/ and so on), and the code
    that switches a script to the Python in .venv/. The other scripts import
    it; it has no command of its own.

4.4 The algorithm (code/traveldepth/)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

These four files are the travel-depth method itself; the step scripts import
them. Each also runs on its own as a small demonstration on streptavidin
(1MK5) or on any structure given on the command line.

core.py
    The whole travel-depth algorithm, in seven phases:
      1. Build the molecular surface. On a 0.5 A grid, mark where a 1.8 A
         probe's centre cannot go (within atom radius + 1.8 A of any atom). A
         distance transform then finds every point the probe can never touch:
         that is the inside of the molecule. Marching cubes triangulates its
         boundary into surface points.
      2. Fill sealed cavities: solvent regions not connected to the outside.
      3. Use a 1 A grid (every second point of the fine grid).
      4. Compute the convex hull of the surface points with SciPy, which uses
         Qhull, the program the paper used.
      5. Label every 1 A cube: O (outside the hull), B (between hull and
         surface), S (contains surface points) or I (inside the molecule).
      6. Find shortest paths with Dijkstra's algorithm, starting from all O
         cubes at depth 0. Each cube connects to its 26 neighbours with step
         lengths 1, sqrt(2) and sqrt(3). Paths never enter I cubes. Two S
         cubes are connected only along an edge of the surface triangles.
      7. Give each surface point the depth of its cube.

        python3 code/traveldepth/core.py
        python3 code/traveldepth/core.py data/structures/1a0q.pdb

    Expected (1MK5): the number of surface points (52,198), the grid size,
    the number of cubes in each class O/B/S/I, "travel depth: mean 3.9 A,
    maximum 12.3 A", and the time per phase.

structure.py
    Reads a PDB file with Biopython. It keeps the polymer's heavy atoms
    (protein, DNA or RNA), separates the first copy of the named ligand, sets
    aside ions, cofactors and waters, and gives each atom its van der Waals
    radius (Bondi values).

        python3 code/traveldepth/structure.py
        python3 code/traveldepth/structure.py data/structures/1a0q.pdb HEP

    Expected (1MK5): "macromolecule: 1803 heavy atoms in chains A B", "ligand
    BTN: 16 heavy atoms", what was set aside, and the radii used.

analysis.py
    The measurements made on top of travel depth: the binding site, the
    permutation test, per-atom depth, and buried surface area (the
    Shrake-Rupley method). On its own it runs step 2's analysis on one complex:

        python3 code/traveldepth/analysis.py
        python3 code/traveldepth/analysis.py data/structures/1a0q.pdb HEP

    Expected (1MK5): "binding site: 16 surface points, average depth 8.5 A,
    maximum 11.1 A", the whole-surface average (3.9 A), "permutation test
    (100,000 draws): p < 1e-5 (no random draw as deep)", and the buried area.

viz.py
    Draws depth-coloured 3-D surface pictures with PyMOL, red (depth 0) to
    green to blue (deepest), as in the paper.

        python3 code/traveldepth/viz.py picture.png
        python3 code/traveldepth/viz.py picture.png data/structures/1a0q.pdb HEP

    Writes picture.png: the surface seen looking into the ligand's pocket,
    with the ligand's atoms as white spheres and a colour bar. Needs PyMOL.

4.5 Tests (code/tests/)
~~~~~~~~~~~~~~~~~~~~~~~

test_synthetic.py
    The five artificial-shape checks that step 0 runs:
      - a solid ball: no pockets, so depth below 2 A everywhere
      - a block with a straight 13.5 A well: the bottom measures about 13.5 A
      - an L-shaped blind tunnel: travel depth over 30 A, while the
        straight-line distance is under 12 A, because the path must go around
        the bend rather than through the wall
      - a hollow ball: the sealed inside is removed
      - the well, rotated: the same depth within the grid's error

        python3 code/tests/test_synthetic.py
        .venv/bin/python -m pytest              (Windows: .venv\Scripts\python -m pytest)

    Expected: five "ok" lines, or with pytest "5 passed".

4.6 Extra tools (code/tools/), not needed for the reproduction
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_one.py
    Travel depth for any single structure, for trying molecules outside the
    dataset.

        python3 code/tools/run_one.py data/structures/1mk5.pdb --ligand BTN
        python3 code/tools/run_one.py 1ATJ --ligand HEM --picture

    A 4-letter ID that is not in data/structures/ is downloaded from the
    Protein Data Bank (needs internet). Expected: the surface statistics, the
    binding-site depth and p-value, then "wrote outputs/run_one/...". Writes
    outputs/run_one/<id>_depth.pdb, <id>_surface.npz and, with --picture,
    <id>_picture.png.

fetch_structures.py
    Downloads structure files from the Protein Data Bank into data/structures/
    (needs internet). Files already present are skipped. Every file the
    reproduction needs is already included, so this is only for re-downloading
    or adding structures.

        python3 code/tools/fetch_structures.py              everything in data/*.txt
        python3 code/tools/fetch_structures.py 1ATJ 3ZNA    particular entries

    Expected: one line per structure with its file path.

pymol_show_depth.py
    Shows a depth-coloured surface interactively in PyMOL, to rotate and zoom.
    Start PyMOL from the project folder, then type at the PyMOL prompt:

        run code/tools/pymol_show_depth.py
        show_depth outputs/depth_files/1mk5_surface.npz

    Expected: the surface of 1MK5 coloured red (shallow) to blue (deep), and a
    line giving the depth at each end of the scale.


5. THE OUTPUTS
--------------

runProject.py writes everything below to outputs/. The numbers quoted are from
a full run; a --quick run gives similar but not identical values.

5.1 outputs/RESULTS.md: start here
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A report with every number of the run in tables, ours next to the paper's: the
test results, experiment 1 (each published depth with the difference), the
sensitivity check, experiment 2 (every statistic), and the list of figures. It
is a Markdown file: any text editor shows it, and many editors and GitHub show
it formatted.

5.2 outputs/tables/: the numbers
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

tests.txt
    One line per artificial-shape test and a summary line ("5 of 5 tests
    passed").

validation.csv: experiment 1
    One row per quantity the paper reports for its example structures.
    Columns: structure, pdb, quantity, ours (A), paper (A), difference (A).
    The paper's values come from its Table 2 (binding-site depths for 1MK5 and
    1A0Q, groove depths for 1BNA) and the colour bars of its Figures 3, 4 and
    11 (deepest point). How to read it: a difference within about 1 A is a
    match; the paper itself considers about 1 A not physically meaningful. In
    a full run all 11 values agree within 1.3 A, which shows the algorithm is
    implemented as the paper describes. Two extra rows have no paper value: the
    deepest point of B-DNA, and the depth at tRNA's magnesium ion.

sensitivity.csv: experiment 1
    Binding-site depth (average, maximum) and whole-surface depth for 1MK5 and
    1A0Q, at grid spacing 1 A (the paper's), 0.5 A and 2 A, and with the
    molecule rotated. How to read it: values change by about 1 A or less,
    which supports the paper's choice of a 1 A grid and shows the results do
    not depend on how the molecule sits in the grid.

dataset_results.csv: experiment 2, one row per complex
    The main columns:
      pdb, ligand, neglogK      the complex and its binding affinity
                                (-log K; higher means tighter binding)
      status                    "ok"; "ligand_not_in_file" (ligand made of
                                several residues, skipped); or
                                "no_surface_within_4A" (ligand sealed inside)
      n_heavy_atoms             protein size
      d_site, d_site_max        binding site: average and maximum travel depth (A)
      d_all, d_rest             whole surface / rest of the surface: average depth (A)
      p_value, n_perm           permutation test result and number of draws;
                                0 means no random draw was as deep (p < 1e-6)
      buried_area               surface area the ligand buries (A^2)
      lig_atoms_outside / _in_cavity / _in_solid
                                where the ligand's atoms sit; all in a cavity
                                means the ligand is sealed in, and the
                                complex is left out
      n_travel_gt_euclid*       surface points whose travel depth exceeds the
                                straight-line distance to the hull
                                (by any amount / by 1 A / by 5 A)
      hist_all, hist_site       depth histograms in 1 A bins (for Figure 7)
      seconds                   computing time
    How to read it: a row with d_site greater than d_all and a small p_value is
    a ligand in a deeper-than-random pocket, which is the paper's claim for
    nearly all complexes.

summary.json: experiment 2
    Every summary statistic, the numbers behind steps 3-5: complexes analysed
    and excluded; counts of significant, non-significant and strictest
    p-values; the line fits (slope, intercept, R, R^2, n) of depth against
    size and against affinity; depth-histogram peaks; and the travel- versus
    straight-line-depth fractions.

5.3 outputs/figures/: what each figure shows, and how it reproduces the paper
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Files named figNN_ redraw the paper's Figure NN with our results. Files named
compare_ are extra: they put our numbers directly against the paper's. In
every depth-coloured picture, red is depth 0 and blue is deepest, as in the
paper.

fig01_grid_slice_1mk5.png         (paper Figure 1: how the method works)
    One slice through the 1 A grid of streptavidin, through the biotin pocket.
    Left: the class of each cube (O, B, S, I). Right: the depth Dijkstra gives
    each cube. Depth is 0 outside the hull and grows into the pocket where
    biotin (black circles) sits. Shows the method on real data, as the paper's
    schematic Figure 1 does.

fig02_1bna_surface.png            (paper Figure 2; needs PyMOL)
    B-DNA coloured by depth, on the paper's 0-14 A scale. Both grooves wind
    around the helix in green and blue, the backbone in red. Reproduces the
    paper's point that the major and minor grooves have similar depth: our
    maxima are 10.4 and 9.1 A, the paper's 10.0 and 9.1 A.

fig03_1mk5_surface.png            (paper Figure 3; needs PyMOL)
    Streptavidin, looking into the biotin pocket, with the convex hull's edges
    and biotin's atoms in white. The pocket is the blue region under the
    biotin. Reproduces the paper's figure; binding-site depth is 8.5 A in
    both.

fig04_1a0q_surface.png            (paper Figure 4; needs PyMOL)
    The antibody fragment, looking down the tunnel that runs through it. The
    middle of the tunnel is deepest even though it has no bottom, because a
    probe there must travel along the tunnel to get out. Reproduces the
    paper's tunnel result: deepest point 24.3 A, paper 23.0 A.

fig11_1fir_surface.png            (paper Figure 11; needs PyMOL)
    The tRNA, looking at its magnesium ion (white). The deepest point is
    18.3 A; the paper's colour bar reaches 17.6 A.

compare_validation_depths.png     (experiment 1 summary; extra)
    All 11 published depths: grey dots are the paper's values, blue dots ours,
    with the difference written beside each. Dots nearly on top of each other
    mean agreement. The title gives the largest difference (1.3 A). This is
    the main evidence that the algorithm is implemented correctly.

compare_sensitivity.png           (extra)
    Binding-site depth for 1MK5 and 1A0Q under the four grid settings. The bars
    hardly change, so the results are robust.

compare_travel_vs_straightline_1a0q.png   (extra)
    Each surface point of 1A0Q: straight-line distance to the hull (x) against
    travel depth (y). Points on the y = x line are where the two agree; points
    above it are where a straight line would cut through the protein, so
    travel depth is larger. This illustrates why the paper defines depth as a
    path that goes around the molecule.

fig06_site_vs_surface.png         (paper Figure 6: the hypothesis)
    One circle per complex: average depth of the whole protein surface (x)
    against average depth of the binding site (y). Circles above the y = x line
    are binding sites deeper than their protein's surface. In a full run 488
    of 493 lie above it, as in the paper, where the "vast majority" do.

fig07_depth_histograms.png        (paper Figure 7)
    The depth distribution of all surface points (solid) and of binding-site
    points (dashed), pooled over all complexes. The binding-site curve is
    shifted to greater depth but overlaps the other, as in the paper: ligands
    prefer deep places, but depth alone does not pick out binding sites. Our
    peaks are at 1-2 A and 9-10 A; the paper's are at about 2-3 A and 10-15 A,
    read off its plot.

fig08_depth_vs_size.png           (paper Figure 8)
    Average depth against protein size, measured as the cube root of the
    number of heavy atoms (roughly the protein's radius). Top: binding sites.
    Bottom: the whole surface. The solid line is our fit; the dotted line is
    the paper's published fit. Larger proteins are deeper everywhere. For the
    whole surface our line nearly coincides with the paper's: R^2 0.83 versus
    0.84, y = 0.58x - 3.32 versus 0.55x - 2.72. For binding sites the trend
    is the same but weaker: R^2 0.36 versus 0.47.

fig09_depth_vs_affinity.png       (paper Figure 9)
    Binding-site depth against binding affinity for the significantly deep
    sites (446 complexes; the paper had 688). Bottom: all of them, with our fit
    (solid) and the paper's (dotted). Both are nearly flat (R^2 0.045 versus
    0.020), so depth does not predict how tightly a ligand binds, as the paper
    found. Top: only ligands burying little surface area (under 500, 400 or
    350 A^2), where the paper reports a positive trend (R = 0.23, 0.34, 0.47).
    Ours are -0.02, 0.31 and 0.47, but on only 74, 31 and 14 complexes and not
    statistically significant. This is the one result that is not clearly
    reproduced.

compare_dataset_results.png       (experiment 2 summary; extra)
    Our headline numbers (blue) next to the paper's (grey). Left: percentages
    of complexes with a significantly deep site (98.2% versus 94.6%), deep at
    the strictest level (90.5% versus 77.6%), not significant (1.8% versus
    5.4%), and left out as enclosed (9.0% versus 1.4%). Right: the R^2 of the
    three trends. The main evidence that experiment 2 reproduces the paper.

5.4 outputs/depth_files/
~~~~~~~~~~~~~~~~~~~~~~~~

For each example structure (1mk5, 1a0q, 1bna, 1fir):

    <id>_depth.pdb      the molecule with each atom's travel depth (A) in the
                        B-factor column. Opens in any molecular viewer; in
                        PyMOL: load outputs/depth_files/1mk5_depth.pdb,
                        show surface, spectrum b, red_green_blue
    <id>_surface.npz    the triangulated surface with a depth for every point;
                        step 4 draws from it, and pymol_show_depth.py shows it

5.5 outputs/log.txt
~~~~~~~~~~~~~~~~~~~

Everything runProject.py printed, with the time at which each step started.

6. WHY THE OUTPUTS SHOW THAT THE PAPER'S RESULTS WERE REPRODUCED
-----------------------------------------------------------------

The numbers below are from a full run (python3 runProject.py); they appear in
outputs/RESULTS.md and the files named.

6.1 What "reproduced" means here
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The paper makes one method claim and three findings:

  Method       Travel depth, computed as the paper describes, gives the depths
               the paper prints for its example structures.
  Finding 1    (the main hypothesis) Ligands bind in places on a protein that
               are significantly deeper than the rest of that protein's
               surface: 839 of 887 complexes (94.6%).
  Finding 2    Average surface depth grows linearly with protein size: fit
               y = 0.55x - 2.72, R^2 = 0.84.
  Finding 3    Binding-site depth does not predict binding affinity: R^2 = 0.020.

Our dataset is a related but different list of complexes (section 7), so
individual complexes cannot be matched one to one. The reproduction therefore
succeeds if (a) our depths match the paper's published depths on the same
structures, within the about 1 A that the paper itself treats as physically
insignificant, and (b) the same analysis on our dataset gives the same
conclusions, with proportions and fits close to the paper's.

6.2 The method is reproduced
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Evidence: outputs/tables/validation.csv, outputs/figures/compare_validation_depths.png

On the paper's own example structures, all 11 depths the paper reports are
reproduced within 1.3 A, and 6 of them within 0.5 A:

    Structure, quantity                        Ours (A)   Paper (A)
    1MK5 streptavidin, binding site average      8.5        8.5
    1MK5 streptavidin, binding site maximum     11.1       10.0
    1MK5 streptavidin, deepest point            12.3       13.5
    1A0Q antibody tunnel, site average          10.3       10.6
    1A0Q antibody tunnel, site maximum          17.0       18.0
    1A0Q antibody tunnel, deepest point         24.3       23.0
    1BNA B-DNA, major groove maximum            10.4       10.0
    1BNA B-DNA, minor groove maximum             9.1        9.1
    1BNA B-DNA, major groove average             5.0        4.6
    1BNA B-DNA, minor groove average             5.6        5.6
    1FIR tRNA, deepest point                    18.3       17.6

These cover very different shapes: a pocket, a tunnel open at both ends, the
grooves of a double helix, and a folded RNA. The qualitative results the paper
draws from them also hold: the biotin pocket stands out as deep (fig03); the
middle of the tunnel is its deepest point, although a tunnel has no bottom
(fig04); and the two DNA grooves have similar depth (fig02).

Two further checks make it unlikely that this agreement is a coincidence:
  - the five artificial shapes with known answers all pass
    (outputs/tables/tests.txt), so the code computes travel depth correctly
    independently of the paper; and
  - halving or doubling the grid spacing, or rotating the molecule, changes
    binding-site depths by about 1 A or less (outputs/tables/sensitivity.csv,
    compare_sensitivity.png), so the agreement does not depend on lucky
    settings.

Since the method gives the paper's numbers on the paper's structures, its
results on the dataset can fairly be compared with the paper's.

6.3 Finding 1 (the main hypothesis) is reproduced
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Evidence: outputs/tables/dataset_results.csv, summary.json,
outputs/figures/fig06_site_vs_surface.png, fig07_depth_histograms.png,
compare_dataset_results.png

The paper's test, repeated on 493 complexes: for each complex, is the binding
site deeper than random sets of surface points of the same size on the same
protein?

                                              Ours            Paper
    Significantly deep (p < 0.05)             484 (98.2%)     839 (94.6%)
    At the strictest level (no random
      draw as deep)                           446 (90.5%)     688 (77.6%)
    Not significantly deep (p > 0.05)           9 (1.8%)       48 (5.4%)

In both, the large majority of ligands sit in significantly deep places, which
is the paper's conclusion. Fig06 shows it directly: 488 of the 493 points lie
above the y = x line, meaning the binding site is deeper than the protein's
average surface, as in the paper's Figure 6. Fig07 reproduces the paper's
Figure 7: binding-site points are shifted to greater depth than the surface as
a whole, while the two distributions still overlap, so depth alone does not
identify binding sites. This is the nuance the paper draws.

Our percentages are somewhat higher than the paper's. The likely reason is
that our rule excluded more ligands as enclosed (section 6.6). The conclusion
does not depend on that rule: keeping the 24 borderline complexes in gives 16
of 517 not significant (3.1%), still a large majority significantly deep.

6.4 Finding 2 (depth grows with protein size) is reproduced
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Evidence: outputs/figures/fig08_depth_vs_size.png, summary.json

Average surface depth against the cube root of the number of heavy atoms:

                         Ours                       Paper
    Line fit             y = 0.58x - 3.32           y = 0.55x - 2.72
    R^2                  0.83                       0.84

Fig08 draws both lines on our data, and they nearly coincide. Binding-site
depth also rises with size in both (R^2 0.36 here, 0.47 in the paper): the same
trend, somewhat weaker in our dataset.

6.5 Finding 3 (depth does not predict affinity) is reproduced
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Evidence: outputs/figures/fig09_depth_vs_affinity.png, summary.json

Binding-site depth against binding affinity, for the significantly deep sites:

                         Ours                       Paper
    Line fit             y = -0.52x + 16.79         y = -0.39x + 16.5
    R^2                  0.045 (446 complexes)      0.020 (688 complexes)

Both fits are nearly flat, with a slightly negative slope and almost no
explained variance. With hundreds of complexes even a correlation this weak
(R = -0.21 here) is statistically detectable, but depth accounts for under 5%
of the variation in affinity, so in both, pocket depth is of almost no use for
predicting how tightly a ligand binds.

6.6 What was not clearly reproduced
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A fair assessment also lists the paper's results that did not reproduce. None
of them is one of the paper's main conclusions.

  - Ligands burying little surface. The paper reports a weak positive
    depth-affinity correlation for ligands that bury under 500, 400 or
    350 A^2 (R = 0.23, 0.34, 0.47). Ours are -0.02, 0.31 and 0.47, but on only
    74, 31 and 14 complexes, and none is statistically significant (p = 0.86,
    0.09, 0.09). Our dataset is too small to confirm or refute this secondary
    result. Buried area was also computed by a different program (section 7),
    so the cut-offs may not select comparable complexes.
  - Ligands left out as enclosed: 9.0% here against 1.4% in the paper. The
    paper does not state its rule, and our surface may seal some narrow
    pockets that the paper's program left open. Section 6.3 shows the main
    result holds either way.
  - The paper states that 5% of surface points are more than 5 A deeper by
    travel depth than by straight-line distance to the hull; here it is 0.7%.
    The paper does not say how it measured straight-line distance, so this
    may reflect that definition rather than travel depth itself. Our travel
    depths agree with the paper's wherever the paper gives numbers (6.2).

6.7 Conclusion
~~~~~~~~~~~~~~

The travel-depth method reproduces the paper's published depths within about
1 A on pockets, tunnels, DNA grooves and RNA. Applied to 493 protein-ligand
complexes from the same database, it reproduces all three of the paper's
findings:
  - ligands bind in significantly deep places (98.2% against 94.6%);
  - depth grows with protein size along nearly the same line (R^2 0.83
    against 0.84);
  - depth does not predict binding affinity (R^2 0.045 against 0.020).
The differences are in secondary details that depend on choices the paper does
not fully specify, or on too few complexes to decide.


7. HOW THE DATA WAS CHOSEN
--------------------------

The paper used the PDBbind 2003 "refined set": 900 protein-ligand complexes
with a crystal structure and a measured binding affinity, of which it analysed
887. That release could not be obtained. This project uses the PDBbind v2020
refined set instead: a later release of the same curated collection from the
same database, and the last version that is free to download (later versions
need a paid subscription). It is not the same list as 2003, because entries
were re-curated and added. We kept the entries whose original structure file
is in the public "holo4k" collection, which gives 557 complexes. Because
holo4k holds mostly older structures, all but one were released in 2003 or
earlier, the same era as the paper's set.

Left out, and why:
  - 15 complexes whose ligand spans several residues (peptides, sugar chains):
    the code identifies a ligand by a single residue name.
  - 49 complexes whose ligand is sealed inside the protein: travel depth is
    undefined where solvent cannot reach. The paper also excluded these (13
    of 900) but does not give its rule. Ours was fixed before looking at the
    results, and RESULTS.md also reports the test with the 24 borderline cases
    kept in.
  - Within each structure: hydrogens, waters, ions and cofactors (the surface
    is built from the macromolecule's heavy atoms only), and the ligand itself
    (so the empty pocket is measured).

That leaves 493 analysed complexes. Experiment 1 uses four of the paper's
example structures. The others (1ATJ, 3ZNA, 1H2R) could not be downloaded
when the project was built; code/tools/run_one.py can run them on a computer
with internet. The paper's A-DNA is a computer model with nothing to download.
data/SOURCES.txt gives the source of every file.

Differences in method from the paper: the paper built its surfaces with the
GRASP program, which is not freely available, so this project builds the
same molecular surface (1.8 A probe) with its own grid-based code. Buried area
uses the Shrake-Rupley method instead of the paper's SURFCV program. The
permutation test uses 1,000,000 draws instead of 5,000,000. The convex hull
(Qhull), the 1 A grid, the cube classes, Dijkstra's algorithm and the
binding-site rule are as in the paper.


8. TROUBLESHOOTING
------------------

  * "The library ... is not installed for this Python" or ModuleNotFoundError
      Setup has not been run in this folder: run python3 setupProject.py.
  * "This project needs Python 3.10 or newer", or python3 is 3.9 on a Mac
      Install a newer Python (macOS: brew install python@3.14) and run
      setupProject.py again; it finds the new Python by itself.
  * "PyMOL could not be installed" during setup
      Everything except the four 3-D pictures works. Install Python 3.14 and
      run setupProject.py again, or use setupProject.py --conda.
  * "PyMOL is not installed: skipping the 3-D surface pictures"
      Not an error: everything else ran.
  * "... not found: run step N first"
      A step script was run before the step it reads from. Run the named step,
      or run runProject.py.
  * The run was interrupted, or the computer slows down a lot
      Run again: finished complexes are kept. Use a smaller --workers number to
      use fewer cores and less memory.
