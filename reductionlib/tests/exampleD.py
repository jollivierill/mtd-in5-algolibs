"""Comparing with and without self-shielding

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""

from mantid.simpleapi import config, mtd
import os
import sys
sys.path.insert(0,"/path/to/reductionlib/")
from reductionlib import reduce

mtd.clear()
scriptDir = os.path.dirname(os.path.abspath(__file__))
config.appendDataSearchDir("/net/serdon/i/263/in5/exp_7-03-283/rawdata/")    # data
config.appendDataSearchDir("/net/serdon/i/262/in5/internalUse/rawdata/")     # vanadium
config["defaultsave.directory"] = os.path.join(scriptDir, "data/exampleD/")

SAMPLES   = "317129-317136"
OUTLABELS = "LiSiPShybrid_500K_"
VANADIUM  = "316968-316968"
EMPTYS    = "316994-316999"
CADMIUM   = "316970-316975"


# ---- reduction with EC and Cd -----------------------------
common = dict(
    sampleRuns=SAMPLES, 
    Vanadium=VANADIUM,
    emptyRuns=EMPTYS, 
    cadmiumRuns=CADMIUM,
    sampleTransmission=0.8, 
    eBin="-5.0, 0.025, 2.75",
    SaveNexusSQW=True,
    SaveNXSpe=True)
    
# reduce ...    
# reduce(OutputLabels="LiSiPShybrid_500K_no_SS", **common)


# ---- Add standard Self-Shieding -----------------------------
selfshielding = dict(
                    SelfShielding=True,
                    SampleGeometry={"Shape": "HollowCylinder", "Height": 3.5,
                        "InnerRadius": 0.65, "OuterRadius": 0.75,
                        "Center": [0.0, 0.0, 0.0]},
                    SampleMaterial={"ChemicalFormula": "Li6 Si P S5 Br", "SampleMassDensity": 1.9},
                    EventsPerPoint=250, # extremely long ...
                    BeamHeight=3.5,
                    BeamWidth=1.6,
                   )

# reduce ...
reduce(OutputLabels="LiSiPShybrid_500K_with_SS", **common, **selfshielding)

