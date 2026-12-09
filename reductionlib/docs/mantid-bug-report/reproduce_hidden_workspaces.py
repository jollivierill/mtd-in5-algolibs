"""ApplyPaalmanPingsCorrection leaves full-size hidden workspaces in the ADS.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

Each call adds a new __python_op_tmpN (the result of `acsc / acc` in
_three_factor_corrections_approximation) and leaves __quotient behind.

Usage:  python reproduce_hidden_workspaces.py
"""
from mantid.simpleapi import (AddSampleLog, ApplyPaalmanPingsCorrection, CreateSimulationWorkspace,
                              PaalmanPingsMonteCarloAbsorption, SetSample, mtd)

CreateSimulationWorkspace(Instrument="IN5", BinParams="5000,40,9000", UnitX="TOF", OutputWorkspace="data")
AddSampleLog("data", LogName="Ei", LogText="3.27", LogType="Number", LogUnit="meV")
SetSample("data",
          Geometry={"Shape": "HollowCylinder", "Height": 3.5, "InnerRadius": 0.65, "OuterRadius": 0.75,
                    "Center": [0.0, 0.0, 0.0]},
          Material={"ChemicalFormula": "Li2 Si S", "SampleMassDensity": 1.0},
          ContainerGeometry={"Shape": "HollowCylinderHolder", "Height": 3.5, "InnerRadius": 0.63,
                             "InnerOuterRadius": 0.65, "OuterInnerRadius": 0.75, "OuterRadius": 0.77,
                             "Center": [0.0, 0.0, 0.0]},
          ContainerMaterial={"ChemicalFormula": "Al", "SampleNumberDensity": 0.0602})
PaalmanPingsMonteCarloAbsorption(InputWorkspace="data", CorrectionsWorkspace="factors", Shape="Preset",
                                 BeamHeight=3.5, BeamWidth=1.6, EventsPerPoint=100, SparseInstrument=True)

for i in range(3):
    ApplyPaalmanPingsCorrection(SampleWorkspace="data", CorrectionsWorkspace="factors", CanWorkspace="data",
                                OutputWorkspace=f"corrected{i}")
    hidden = sorted(name for name in mtd.getObjectNames() if name.startswith("__"))
    print(f"after call {i + 1}: hidden workspaces "
          + ", ".join(f"{name} ({mtd[name].getMemorySize() / 2**20:.0f} MB)" for name in hidden))
