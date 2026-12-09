"""Strongly absorbing sample with full Paalman-Pings correction

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""

from mantid.simpleapi import config, mtd
import os
import sys
sys.path.insert(0,"/path/to/reductionlib/")
from reductionlib import reduce

mtd.clear()
scriptDir = os.path.dirname(os.path.abspath(__file__))
config.appendDataSearchDir("/net/serdon/i/263/in5/exp_7-03-283/rawdata/") # data
config.appendDataSearchDir("/net/serdon/i/262/in5/internalUse/rawdata/")  # vanadium
config["defaultsave.directory"] = os.path.join(scriptDir, "data/exampleC/")

SAMPLES   = "317129-317136"
OUTLABELS = "LiSiPShybrid_500K_PP"
VANADIUM  = "316968-316968"
EMPTYS    = "316994-316999"
CADMIUM   = "316970-316975"
 
reduce(
    sampleRuns=SAMPLES,
    OutputLabels=OUTLABELS,
    Vanadium=VANADIUM,
    emptyRuns=EMPTYS,
    cadmiumRuns=CADMIUM,
    ELPReferenceRun=VANADIUM,
    eBin="-5.0, 0.025, 2.75",
    SaveNexusSQW=True,
    # ----- Self-shielding with Paalman-Pings MonteCarlo ------
    SelfShielding=True,
    SelfShieldingMethod="PaalmanPingsMonteCarlo",
    SampleGeometry={"Shape": "HollowCylinder", "Height": 3.5,
                    "InnerRadius": 0.65, "OuterRadius": 0.75,
                    "Center": [0.0, 0.0, 0.0]},
    SampleMaterial={"ChemicalFormula": "Li6 Si P S5 Br", "SampleMassDensity": 1.9},
    ContainerGeometry={"Shape": "HollowCylinderHolder", "Height": 3.5,
                       "InnerRadius": 0.63, "InnerOuterRadius": 0.65,
                       "OuterInnerRadius": 0.75, "OuterRadius": 0.77,
                       "Center": [0.0, 0.0, 0.0]},
    ContainerMaterial={"ChemicalFormula": "Al", "SampleNumberDensity": 0.0602},
    EventsPerPoint=500,
    BeamHeight=3.5,
    BeamWidth=1.6,
    # ------------------------------------------------------------
    FreeMemory=True
)

