"""Automatic IN5 single-crystal reduction, driven from Mantid Workbench.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

LiFeP2O7, (0KL) plane, 4.8 A, 1.5 K (experiment 4-01-1956).

How to use it
-------------
1. Open this file in Workbench (File > Open Script), or paste it into a script
   tab; when pasted, set LIBRARY_DIRECTORY below.
2. Adapt the SET-UP section to your experiment.
3. Choose an ACTION and run the script (Ctrl+Enter, or the green arrow). Run
   it again with another ACTION to follow or stop the reduction, always from
   the same script tab, which keeps the ``reduction`` variable:

   - ``"check"``:  show the conditions (wavelength, mode, temperature, field,
     pressure) of the ELP reference, of the sample runs and of the newest
     runs, without reducing anything. Use it to choose the set-up.
   - ``"start"``:  reduce SAMPLES, then the runs measured since the last of
     them, then each new run as soon as the next one starts. ``reduceSX``
     returns once SAMPLES are reduced; the rest runs in the background, and
     Workbench stays free (for other reductions too).
   - ``"status"``: how far the automatic reduction is.
   - ``"show"``:   load the last file reduced into the workspace
     ``last_auto_reduced``, to look at it (right-click > Show Slice Viewer).
   - ``"stop"``:   stop it; the run being reduced is finished first.

What to expect
--------------
The reduction log and the progress appear in the Messages window. The
automatic reduction stops by itself when a run was measured in other
conditions: wavelength, acquisition mode, or temperature, magnetic field or
pressure setpoint. The message, in red in the Messages window, names the run
and what changed, e.g. ``wavelength 3.2 A instead of 4.8 A (ELP reference)``.
Adapt the SET-UP to the new conditions (for a new wavelength: vanadium, ELP
reference and energy grid) with that run as first sample, and start again.
To resume after a stop, give the last run reduced as sample: the runs
measured since then are caught up. (On the complete experiment 4-01-1956,
starting from 318612 reduces runs 318612 to 318747 and stops at 318748, at
3.2 A.)

The Abort button of the script editor does not stop the automatic reduction
(it runs in its own thread): use ACTION = "stop". Closing Workbench ends it.
Its workspaces start with ``auto_``, so other reductions can run meanwhile.
"""

import os
import sys

from mantid.api import FileFinder
from mantid.simpleapi import LoadNXSPE, config


ACTION = "start"   # "check", "start", "status", "show" or "stop"


# ---------------------------------------------------------------------------
# SET-UP
# ---------------------------------------------------------------------------
EXPERIMENT = "/net4/serdon/illdata/263/in5/exp_4-01-1956"
RAW_DIRECTORY = f"{EXPERIMENT}/rawdata/"           # the runs being measured
VANADIUM_DIRECTORY = "/net4/serdon/illdata/262/in5/internalUse/rawdata/"
OUTPUT_DIRECTORY = os.path.expanduser("~/exp_4-01-1956/spe/4p8A_1p5K")

VANADIUM = "307530-307532"
ELP_REFERENCE = "318435-318437"     # elastic-peak reference runs
OFFSET = 368.3                      # rotation-table offset (deg)
ENERGY_BINS = [-1.0, 0.0125, 2.46]  # meV
SAMPLES = ["318612"]                # runs already measured, to check the set-up
CHECK_EVERY = 30                    # look for a new run every 30 s

# The development version of reductionlibSX: the folder above this file, or
# give it explicitly when the script is pasted into an unsaved tab.
LIBRARY_DIRECTORY = (
    os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if os.path.isfile(globals().get("__file__", ""))
    else "/path/to/reductionlibSX/dev"
)


# ---------------------------------------------------------------------------
# Library
# ---------------------------------------------------------------------------
# Workbench keeps the modules imported by earlier scripts: a reductionlibSX
# imported from another folder (e.g. the stable version) would be used
# instead of this one.
_loaded = sys.modules.get("reductionlibSX")
if _loaded is not None and os.path.dirname(os.path.realpath(_loaded.__file__)) != os.path.realpath(
    LIBRARY_DIRECTORY
):
    if getattr(_loaded, "_ACTIVE_REDUCTIONS", None):
        raise RuntimeError(
            f"An automatic reduction of {_loaded.__file__} is running: stop it first."
        )
    del sys.modules["reductionlibSX"]
if LIBRARY_DIRECTORY in sys.path:
    sys.path.remove(LIBRARY_DIRECTORY)
sys.path.insert(0, LIBRARY_DIRECTORY)

from reductionlibSX import (  # noqa: E402
    MeasurementConditions,
    __version__,
    reduceSX,
    stopAutomaticReduction,
)


def first_run(runs):
    """First run number of a run specification such as "318435-318437"."""
    return int("".join(c if c.isdigit() else " " for c in str(runs)).split()[0])


def conditions_of(run):
    """Measurement conditions of a run, found in Mantid's data search folders."""
    path = FileFinder.getFullPath(f"{run}.nxs")
    if not path:
        raise ValueError(f"Run {run} not found in the data search directories.")
    return MeasurementConditions.from_nexus(path)


def check_conditions():
    """Print the conditions of the ELP reference, the samples and the newest runs."""
    elp_run = first_run(ELP_REFERENCE)
    reference = conditions_of(elp_run)
    print(f"ELP reference {elp_run}: {reference.describe()}")
    newest = sorted(
        int(name[:-4]) for name in os.listdir(RAW_DIRECTORY)
        if name.endswith(".nxs") and name[:-4].isdigit()
    )[-3:]
    for label, run in [("sample", first_run(s)) for s in SAMPLES] + [("newest", r) for r in newest]:
        conditions = conditions_of(run)
        changes = reference.changes(conditions)
        verdict = "same conditions" if not changes else "DIFFERENT: " + "; ".join(changes)
        print(f"{label:>6} run {run}: {conditions.describe()}  -> {verdict}")
    print(f"The newest run ({newest[-1]}) is being measured: it is reduced when the next one starts.")


def show_status(reduction):
    print(repr(reduction))
    print(f"Status: {reduction.status}")
    if reduction.reduced_runs:
        print(f"Runs reduced automatically: {reduction.reduced_runs}")
    print(f"Files saved ({len(reduction.saved_files)}), the last ones:")
    for path in reduction.saved_files[-5:]:
        print(f"    {path}")
    if reduction.error is not None:
        print(f"Error: {type(reduction.error).__name__}: {reduction.error}")


# ---------------------------------------------------------------------------
# Actions
# ---------------------------------------------------------------------------
print(f"reductionlibSX {__version__}: ACTION = {ACTION!r}")
config.appendDataSearchDir(RAW_DIRECTORY)
config.appendDataSearchDir(VANADIUM_DIRECTORY)
# Kept from an earlier run of this script tab, if any.
reduction = globals().get("reduction")

if ACTION == "check":
    check_conditions()

elif ACTION == "start":
    os.makedirs(OUTPUT_DIRECTORY, exist_ok=True)
    config["defaultsave.directory"] = OUTPUT_DIRECTORY
    reduction = reduceSX(
        Vanadium=VANADIUM,
        ELPReferenceRun=ELP_REFERENCE,
        sampleRuns=SAMPLES,
        Offset=OFFSET,
        eBins=ENERGY_BINS,
        # emptyRuns="...", sampleTransmission=0.9,   # empty container, if any
        # MaskedTubes=[...], GroupBy=2,              # other options as usual
        WatchDirectory=RAW_DIRECTORY,
        CheckEvery=CHECK_EVERY,
        automaticReduction=True,
    )
    print(f"Files written to {OUTPUT_DIRECTORY}. Run this script with ACTION = "
          "'status' to follow the reduction, 'stop' to stop it.")

elif ACTION == "status":
    if reduction is None:
        print("No automatic reduction was started from this script tab.")
    else:
        show_status(reduction)

elif ACTION == "show":
    if reduction is None or not reduction.saved_files:
        print("No file reduced yet.")
    else:
        LoadNXSPE(Filename=reduction.saved_files[-1], OutputWorkspace="last_auto_reduced")
        print(f"{reduction.saved_files[-1]} loaded into the workspace last_auto_reduced.")

elif ACTION == "stop":
    stopAutomaticReduction()      # also works when ``reduction`` was lost
    if reduction is not None:
        show_status(reduction)

else:
    raise ValueError(f"Unknown ACTION {ACTION!r}: use check, start, status, show or stop.")
