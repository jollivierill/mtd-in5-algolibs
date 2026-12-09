"""Example IN5 single-crystal reduction with reductionlibSX.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

LiFeP2O7, (0KL) plane, 4.8 A, 1.5 K (experiment 4-01-1956). Run it in a Mantid
Python environment; the output directory is created if needed.

    conda activate mantid_env
    python example_reduction.py /path/to/output/
"""

import os
import sys

from mantid.simpleapi import config, mtd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from reductionlibSX import reduceSX  # noqa: E402


EXPERIMENT = "/net4/serdon/illdata/263/in5/exp_4-01-1956"
VANADIUM_DIRECTORY = "/net4/serdon/illdata/262/in5/internalUse/rawdata/"

VANADIUM = "307530-307532"
ELP_REFERENCE = "318435-318437"   # elastic-peak reference runs
OFFSET = 368.3                    # rotation-table offset (deg)
ENERGY_BINS = [-1.0, 0.0125, 2.46]  # meV
SAMPLES = [str(run) for run in range(318612, 318613 + 1)]


if __name__ == "__main__":
    output_directory = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "spe")
    os.makedirs(output_directory, exist_ok=True)

    mtd.clear()
    config.appendDataSearchDir(f"{EXPERIMENT}/rawdata/")
    config.appendDataSearchDir(VANADIUM_DIRECTORY)
    config["defaultsave.directory"] = output_directory

    files = reduceSX(
        Vanadium=VANADIUM,
        ELPReferenceRun=ELP_REFERENCE,
        sampleRuns=SAMPLES,
        OutputPrefix="sqw_",
        Offset=OFFSET,
        eBins=ENERGY_BINS,
        FreeMemory=True,
    )
    print("\n".join(["Saved:"] + files))
