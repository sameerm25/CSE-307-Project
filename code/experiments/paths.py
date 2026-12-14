"""Where everything lives, and a helper that makes every script use the project's environment.

All scripts work out the project folder from their own location, so they can
be started from any directory.  Uses only the Python standard library, so it
can run before the scientific libraries are found.
"""
import os
import sys

CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))     # the code/ folder
ROOT = os.path.dirname(CODE)                                            # the project folder
DATA = os.path.join(ROOT, "data")
STRUCTURES = os.path.join(DATA, "structures")
OUT = os.path.join(ROOT, "outputs")
FIG = os.path.join(OUT, "figures")
TAB = os.path.join(OUT, "tables")
DEPTH = os.path.join(OUT, "depth_files")

DATASET_TXT = os.path.join(DATA, "dataset.txt")
VALIDATION_TXT = os.path.join(DATA, "validation_structures.txt")
PAPER_TXT = os.path.join(DATA, "paper_reference_values.txt")


def dataset_csv(quick=False):
    return os.path.join(TAB, "dataset_results_quick.csv" if quick else "dataset_results.csv")


def summary_json(quick=False):
    return os.path.join(TAB, "summary_quick.json" if quick else "summary.json")


def make_output_folders():
    for d in (OUT, FIG, TAB, DEPTH):
        os.makedirs(d, exist_ok=True)


def ensure_environment(script, auto_setup=False):
    """If the scientific libraries are missing from the running Python, restart `script`
    (same arguments) with the Python inside .venv/, which setupProject.py builds.
    With auto_setup=True (used by runProject.py), run setupProject.py first if .venv/
    does not exist yet, so the project runs with a single command on a new computer."""
    try:
        import numpy, scipy, skimage, Bio, matplotlib  # noqa: F401
        return
    except ImportError as exc:
        missing = exc.name
    import subprocess
    venv = os.path.join(ROOT, ".venv")
    venv_py = os.path.join(venv, "Scripts", "python.exe") if os.name == "nt" else os.path.join(venv, "bin", "python")
    if os.path.realpath(sys.prefix) == os.path.realpath(venv):
        sys.exit("The library '%s' is missing from .venv/. Repair it with:   %s setupProject.py --recreate"
                 % (missing, "py" if os.name == "nt" else "python3"))
    if not os.path.exists(venv_py) and auto_setup:
        print("The required libraries ('%s' and others) are not installed for this Python.\n"
              "First run: setting up the project environment in .venv/ by running setupProject.py\n"
              "(a few minutes; needs an internet connection; nothing is installed outside this folder).\n"
              % missing, flush=True)
        code = subprocess.call([sys.executable, os.path.join(ROOT, "setupProject.py")])
        if code != 0 or not os.path.exists(venv_py):
            sys.exit("\nSetup did not complete (see the messages above). Fix the problem and run this again,\n"
                     "or set up an environment by hand as described in README.txt.")
        print("\nSetup finished; now running %s\n" % os.path.basename(script), flush=True)
    if os.path.exists(venv_py):
        sys.exit(subprocess.call([venv_py, os.path.abspath(script)] + sys.argv[1:]))
    sys.exit("The library '%s' is not installed for this Python.\n"
             "Run the one-step setup first:   %s setupProject.py\n"
             "(or activate the environment you created yourself; see README.txt)"
             % (missing, "py" if os.name == "nt" else "python3"))


def bootstrap(script):
    """Call at the very top of a script that is run directly: makes code/ importable
    and switches to the project environment if needed."""
    if CODE not in sys.path:
        sys.path.insert(0, CODE)
    ensure_environment(script)
