"""Setting a shape obtained in Python back into a workspace aborts Mantid on deletion.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

This is what PaalmanPingsMonteCarloAbsorption does with Shape="Preset"
(self._sample_shape / self._sample_env, then setShape / setEnvironment).

Usage:  python reproduce_shape_crash.py shape          -> Fatal Python error (GIL)
        python reproduce_shape_crash.py environment    -> Fatal Python error (GIL)
        python reproduce_shape_crash.py none           -> fine
"""
import sys

from mantid.api import Sample
from mantid.simpleapi import CreateSampleWorkspace, DeleteWorkspace, SetSample, mtd

CreateSampleWorkspace(OutputWorkspace="ws")
SetSample("ws",
          Geometry={"Shape": "Cylinder", "Height": 4.0, "Radius": 0.5, "Center": [0.0, 0.0, 0.0]},
          Material={"ChemicalFormula": "V"},
          ContainerGeometry={"Shape": "HollowCylinder", "Height": 4.0, "InnerRadius": 0.5,
                             "OuterRadius": 0.6, "Center": [0.0, 0.0, 0.0]},
          ContainerMaterial={"ChemicalFormula": "Al"})

ws = mtd["ws"]
if sys.argv[1] == "shape":
    shape = ws.sample().getShape()
    ws.setSample(Sample())
    ws.sample().setShape(shape)
    del shape
elif sys.argv[1] == "environment":
    environment = ws.sample().getEnvironment()
    ws.setSample(Sample())
    ws.sample().setEnvironment(environment)
    del environment
del ws

DeleteWorkspace("ws")
print("deleted without error")
