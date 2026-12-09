"""Using an elastic reference and a mask file

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""

from mantid.simpleapi import config, mtd
import os
import sys
sys.path.insert(0,"/path/to/reductionlib/")
from reductionlib import reduce, release_unused_memory

mtd.clear()
release_unused_memory()

scriptDir = os.path.dirname(os.path.abspath(__file__))
config.appendDataSearchDir("/net/serdon/i/263/in5/exp_6-02-708/rawdata/")    # data
config.appendDataSearchDir("/net/serdon/i/262/in5/internalUse/rawdata/")     # vanadium
config["defaultsave.directory"] = os.path.join(scriptDir, "data/exampleE/")

SAMPLES   = ['313750-313765', '313822-313839' ]
OUTLABELS = ["H2Pb_4p8A_450bar", "H2Pb_4p8A_850bar"]
VANADIUM  = "307530-307532"
EMPTYS    = ["316994"] * len(SAMPLES)

reduce(
    sampleRuns=SAMPLES,
    OutputLabels=OUTLABELS,
    Vanadium=VANADIUM,
    ELPReferenceRun=VANADIUM,          # vanadium also used as elastic reference
    emptyRuns=EMPTYS,
    sampleTransmission=0.9,
    MaskFile="data/masks/Mask_PE_cell_ROI.xml", # For PE cell BT
    min2Theta=10.0,
    SaveNexusSQW=True,
)