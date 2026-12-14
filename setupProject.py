"""One-step setup for the travel depth project, on macOS, Windows or Linux.

    python3 setupProject.py              (Windows: py setupProject.py)

What it does:
  1. picks a Python to build the environment with: Python 3.10-3.14, because
     PyMOL's ready-made packages only exist for those versions.  If the Python
     you started this script with is older or newer, it looks for another one
     installed on the computer (e.g. Homebrew's python3.14) and uses that
  2. creates a private environment in the folder .venv/ inside the project
     (nothing is installed into your system Python)
  3. installs the required libraries from requirements.txt
  4. tries to install PyMOL (optional; only needed for the four 3-D pictures)
  5. runs the five quick tests to confirm that everything works

Run it again at any time: it reuses what is already installed.

Options:
  --conda       use conda instead of .venv: creates the "traveldepth" conda
                environment from environment.yml (needs Anaconda or Miniconda)
  --no-pymol    skip PyMOL
  --recreate    delete .venv/ and build it again from scratch
  --python PATH build the environment with this Python instead of choosing one

Afterwards, run the project with  python3 runProject.py  (Windows: py runProject.py).
runProject.py finds .venv/ by itself, so nothing needs to be "activated".
"""
import os
import platform
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
VENV = os.path.join(ROOT, ".venv")
SYSTEM = platform.system()                        # "Darwin" (macOS), "Windows" or "Linux"
OS_NAME = {"Darwin": "macOS", "Windows": "Windows", "Linux": "Linux"}.get(SYSTEM, SYSTEM)
PY_CMD = "py" if SYSTEM == "Windows" else "python3"
PYMOL_PIP = "pymol-open-source-whl"


def say(msg=""):
    print(msg, flush=True)


def step(n, msg):
    say("\n[%d] %s" % (n, msg))


def run(cmd, check=True):
    say("    $ " + " ".join(cmd))
    return subprocess.run(cmd, check=check).returncode == 0


def venv_python():
    if SYSTEM == "Windows":
        return os.path.join(VENV, "Scripts", "python.exe")
    return os.path.join(VENV, "bin", "python")


SUPPORTED = [(3, 14), (3, 13), (3, 12), (3, 11), (3, 10)]     # newest first; PyMOL has packages for these
INSTALL_HINT = {
    "macOS": "brew install python@3.14     (or download Python 3.14 from https://www.python.org/downloads/)",
    "Windows": "install Python 3.14 from https://www.python.org/downloads/ (tick 'Add python.exe to PATH')",
    "Linux": "install python3.14 with your package manager, e.g. sudo apt install python3.14 python3.14-venv",
}


def version_of(python):
    """(major, minor) of a Python executable, or None if it cannot be run."""
    try:
        out = subprocess.run([python, "-c", "import sys; print(sys.version_info[0], sys.version_info[1])"],
                             capture_output=True, text=True, timeout=30).stdout.split()
        return int(out[0]), int(out[1])
    except Exception:
        return None


def find_supported_python():
    """Look for an installed Python 3.10-3.14; return its path or None."""
    for major, minor in SUPPORTED:
        name = "python%d.%d" % (major, minor)
        candidates = [shutil.which(name)]
        if SYSTEM == "Darwin":
            candidates += ["/opt/homebrew/bin/" + name, "/usr/local/bin/" + name,
                           "/Library/Frameworks/Python.framework/Versions/%d.%d/bin/%s" % (major, minor, name)]
        elif SYSTEM == "Linux":
            candidates += ["/usr/bin/" + name, "/usr/local/bin/" + name]
        elif SYSTEM == "Windows" and shutil.which("py"):
            # the Windows "py" launcher knows every installed version
            r = subprocess.run(["py", "-%d.%d" % (major, minor), "-c", "import sys; print(sys.executable)"],
                               capture_output=True, text=True)
            if r.returncode == 0:
                candidates.append(r.stdout.strip())
        for c in candidates:
            if c and os.path.exists(c) and version_of(c) == (major, minor):
                return c
    return None


def choose_python(args):
    """The Python used to build .venv/.  Returns (path, (major, minor))."""
    if "--python" in args:
        i = args.index("--python")
        if i + 1 >= len(args):
            sys.exit("--python needs a path, e.g. --python /opt/homebrew/bin/python3.14")
        path = args[i + 1]
        v = version_of(path)
        if v is None:
            sys.exit("Could not run %s" % path)
        if v < (3, 10):
            sys.exit("%s is Python %d.%d; this project needs 3.10 or newer." % ((path,) + v))
        say("    using %s (Python %d.%d), as requested" % ((path,) + v))
        return path, v

    here = sys.version_info[:2]
    say("    this script was started with Python %s on %s" % (platform.python_version(), OS_NAME))
    if here in SUPPORTED:
        say("    Python %d.%d: OK" % here)
        return sys.executable, here

    found = find_supported_python()
    if found:
        v = version_of(found)
        why = "too old" if here < (3, 10) else "too new for PyMOL's packages"
        say("    Python %d.%d is %s; using Python %d.%d found at %s instead" % (here + (why,) + v + (found,)))
        return found, v

    if here < (3, 10):
        sys.exit("This project needs Python 3.10-3.14, and none was found on this computer.\n"
                 "Install one:  %s\nthen run this script again." % INSTALL_HINT.get(OS_NAME, "install Python 3.14"))
    # newer than 3.14 and nothing else installed: works, but PyMOL will not install
    say("    WARNING: Python %d.%d is newer than any PyMOL package, and no Python 3.10-3.14 was found." % here)
    say("    Everything will work except the four 3-D pictures. To get them as well:")
    say("        %s" % INSTALL_HINT.get(OS_NAME, "install Python 3.14"))
    say("    and run this script again: it will find Python 3.14 and rebuild .venv/ with it.")
    return sys.executable, here


def core_requirements():
    """Lines of requirements.txt except PyMOL (installed separately, because it may fail)."""
    out = []
    for line in open(os.path.join(ROOT, "requirements.txt")):
        line = line.split("#", 1)[0].strip()
        if line and not line.lower().startswith("pymol"):
            out.append(line)
    return out


def setup_venv(args, base_python, base_version):
    step(2, "Creating the project environment in .venv/")
    if os.path.exists(venv_python()) and "--recreate" not in args:
        existing = version_of(venv_python())
        if existing is None:
            say("    the existing .venv/ is broken: rebuilding it")
            args = args + ["--recreate"]
        elif existing not in SUPPORTED and base_version in SUPPORTED:
            say("    the existing .venv/ uses Python %d.%d, which PyMOL does not support;" % existing)
            say("    rebuilding it with Python %d.%d" % base_version)
            args = args + ["--recreate"]
    if "--recreate" in args and os.path.isdir(VENV):
        shutil.rmtree(VENV)
    if os.path.exists(venv_python()):
        say("    .venv/ already exists (Python %d.%d): reusing it" % version_of(venv_python()))
    else:
        try:
            run([base_python, "-m", "venv", VENV])
        except subprocess.CalledProcessError:
            extra = "\n    On Debian/Ubuntu: sudo apt install python3-venv" if SYSTEM == "Linux" else ""
            sys.exit("    Could not create the environment." + extra)
    py = venv_python()

    step(3, "Installing the required libraries (a few minutes the first time)")
    run([py, "-m", "pip", "install", "--upgrade", "pip"])
    try:
        run([py, "-m", "pip", "install"] + core_requirements())
    except subprocess.CalledProcessError:
        sys.exit("    Installing the libraries failed; see the messages above. "
                 "Check your internet connection and run this script again.")

    step(4, "Installing PyMOL (optional: only for the 3-D surface pictures)")
    if "--no-pymol" in args:
        say("    skipped (--no-pymol)")
        pymol_ok = False
    else:
        pymol_ok = run([py, "-m", "pip", "install", PYMOL_PIP], check=False)
        if not pymol_ok:
            say("    PyMOL could not be installed on this computer. That is fine: everything")
            say("    works except the four 3-D pictures. To get them:")
            v = version_of(py)
            if v is not None and v not in SUPPORTED:
                say("      - install Python 3.14:  %s" % INSTALL_HINT.get(OS_NAME, "install Python 3.14"))
                say("        then run this script again:  %s setupProject.py" % PY_CMD)
                say("      - or, with Anaconda/Miniconda:  %s setupProject.py --conda" % PY_CMD)
            else:
                say("      - with Anaconda/Miniconda:  %s setupProject.py --conda" % PY_CMD)
    return py, pymol_ok


def setup_conda(args):
    step(2, "Creating the conda environment 'traveldepth' from environment.yml")
    conda = shutil.which("conda") or shutil.which("mamba")
    if not conda:
        sys.exit("    conda was not found. Install Miniconda (https://docs.conda.io/en/latest/miniconda.html),\n"
                 "    open a new terminal, and run this again; or run without --conda to use .venv/ instead.")
    envs = subprocess.run([conda, "env", "list"], capture_output=True, text=True).stdout
    exists = any(line.split() and line.split()[0] == "traveldepth" for line in envs.splitlines())
    step(3, "Installing the libraries and PyMOL with conda (several minutes the first time)")
    if exists and "--recreate" not in args:
        run([conda, "env", "update", "-n", "traveldepth", "-f", os.path.join(ROOT, "environment.yml")])
    else:
        if exists:
            run([conda, "env", "remove", "-y", "-n", "traveldepth"])
        run([conda, "env", "create", "-f", os.path.join(ROOT, "environment.yml")])
    py = subprocess.run([conda, "run", "-n", "traveldepth", "python", "-c", "import sys; print(sys.executable)"],
                        capture_output=True, text=True).stdout.strip().splitlines()[-1]
    step(4, "PyMOL")
    pymol_ok = subprocess.run([py, "-c", "import pymol"], capture_output=True).returncode == 0
    say("    installed" if pymol_ok else "    not available; the 3-D pictures will be skipped")
    return py, pymol_ok


def main():
    args = sys.argv[1:]
    if "-h" in args or "--help" in args:
        say(__doc__); return
    say("Setting up the travel depth project in %s" % ROOT)
    use_conda = "--conda" in args
    if use_conda:
        step(1, "Using conda (it installs its own Python, as set in environment.yml)")
        py, pymol_ok = setup_conda(args)
    else:
        step(1, "Choosing a Python (3.10-3.14 needed for PyMOL)")
        base, base_version = choose_python(args)
        py, pymol_ok = setup_venv(args, base, base_version)

    step(5, "Running the quick tests")
    tests_ok = run([py, "-m", "pytest", "-q", os.path.join(ROOT, "code", "tests")], check=False)

    say("\n" + "=" * 70)
    if not tests_ok:
        say("Setup finished, but the tests failed; see the messages above.")
    else:
        say("Setup complete. The tests passed%s." % ("" if pymol_ok else " (PyMOL not installed: 3-D pictures will be skipped)"))
    say("\nTo run the project, from this folder:")
    if use_conda:
        say("    conda activate traveldepth")
        say("    python runProject.py --workers %d" % max(1, os.cpu_count() or 1))
    else:
        say("    %s runProject.py --workers %d" % (PY_CMD, max(1, os.cpu_count() or 1)))
        say("(runProject.py uses .venv/ automatically; no need to activate anything.)")
    say("=" * 70)


if __name__ == "__main__":
    main()
