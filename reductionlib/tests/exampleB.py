"""Temperature scan: three samples, one empty container and cadmium for all.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
import os
from mantid.simpleapi import config, mtd
import sys
sys.path.insert(0,"/path/to/reductionlib/")
from reductionlib import reduce

mtd.clear()
scriptDir = os.path.dirname(os.path.abspath(__file__))
config.appendDataSearchDir("/net/serdon/i/263/in5/exp_7-03-283/rawdata/") # data
config.appendDataSearchDir("/net/serdon/i/262/in5/internalUse/rawdata/")  # vanadium
config["defaultsave.directory"] = os.path.join(scriptDir, "data/exampleB/")


temperatures = [300, 400, 500]
samples      = ["316852-316854", "316858-316869", "316886-316893"]
labels       = [f"LiSiPS_5A_{T}K" for T in temperatures]

reduce(
    sampleRuns=samples,
    OutputLabels=labels,
    Vanadium="307530-307532",
    emptyRuns=["316980+316999"] * len(samples),   # one container for all
    cadmiumRuns="316970-316975",
    sampleTransmission=0.8,                       # same T for all
    eBin="-5.0, 0.025, 2.75",
    qBin="0.2, 0.05, 2.5",
    SaveNexusSQW=True,
    SaveNexusSTW=True, NbGroups=20,
    FreeMemory=True,                              # keep memory low
)