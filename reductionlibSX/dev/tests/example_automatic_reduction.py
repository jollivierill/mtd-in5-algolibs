"""Example: automatic IN5 single-crystal reduction during the measurement.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

LiFeP2O7, (0KL) plane, 4.8 A, 1.5 K (experiment 4-01-1956). Run it from a
terminal, where it runs until Ctrl+C:

    conda activate mantid_env
    python example_automatic_reduction.py /path/to/rawdata/ /path/to/output/

For Mantid Workbench, use ``example_workbench_automatic_reduction.py``
instead: Workbench does not run the ``if __name__ == "__main__"`` block of a
script.

The runs of SAMPLES are reduced first, then the runs measured since the last
of them; then each new run of the raw-data directory is reduced as soon as
the next one starts. (On the complete experiment 4-01-1956, this reduces
runs 318612 to 318747, and stops at 318748, measured at 3.2 A.) The automatic
reduction stops by itself when the wavelength, the acquisition mode, or the
temperature, field or pressure setpoint changes. In Workbench, stop it with
``stopAutomaticReduction()``.
"""

import os
import sys

from mantid.simpleapi import config

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from reductionlibSX import reduceSX, stopAutomaticReduction  # noqa: E402,F401


EXPERIMENT = "/net4/serdon/illdata/263/in5/exp_4-01-1956"
VANADIUM_DIRECTORY = "/net4/serdon/illdata/262/in5/internalUse/rawdata/"

VANADIUM = "307530-307532"
ELP_REFERENCE = "318435-318437"   # elastic-peak reference runs
OFFSET = 368.3                    # rotation-table offset (deg)
ENERGY_BINS = [-1.0, 0.0125, 2.46]  # meV
SAMPLES = ["318612"]              # runs already measured, to check the set-up


if __name__ == "__main__":
    raw_directory = sys.argv[1] if len(sys.argv) > 1 else f"{EXPERIMENT}/rawdata/"
    output_directory = os.path.abspath(sys.argv[2] if len(sys.argv) > 2 else "spe")
    os.makedirs(output_directory, exist_ok=True)

    config.appendDataSearchDir(raw_directory)
    config.appendDataSearchDir(VANADIUM_DIRECTORY)
    config["defaultsave.directory"] = output_directory

    reduction = reduceSX(
        Vanadium=VANADIUM,
        ELPReferenceRun=ELP_REFERENCE,
        sampleRuns=SAMPLES,
        Offset=OFFSET,
        eBins=ENERGY_BINS,
        WatchDirectory=raw_directory,
        CheckEvery=30,              # look for a new run every 30 s
        automaticReduction=True,
    )
    print(reduction)                # status, number of runs reduced
