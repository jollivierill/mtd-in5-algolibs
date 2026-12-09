"""Example IN5 reduction using the refactored reductionlib interface.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

Run this script inside a Mantid Python environment where ``reductionlib`` and
its ``helpfuncs`` dependency are importable. The sample run range is included
in the output label, so the saved S(Q, E) file is named
``IN5-317129-317136-sqw.nxs``.
"""

from reductionlib import reduce


SAMPLE_RUNS = "317129-317136"
VANADIUM_RUNS = "307530-307532"
CADMIUM_RUNS = "316970-316975"
EMPTY_CONTAINER_RUNS = "316994-316999"

# Mantid output workspaces and files are prefixed with this label.
OUTPUT_LABEL = "IN5-{}".format(SAMPLE_RUNS)


if __name__ == "__main__":
    reduce(
        Vanadium=VANADIUM_RUNS,
        sampleRuns=SAMPLE_RUNS,
        OutputLabels=OUTPUT_LABEL,
        emptyRuns=EMPTY_CONTAINER_RUNS,
        cadmiumRuns=CADMIUM_RUNS,
        sampleTransmission=0.8,
        eBin="-5.0, 0.025, 2.75",
        SaveNexusSQW=True,
    )
