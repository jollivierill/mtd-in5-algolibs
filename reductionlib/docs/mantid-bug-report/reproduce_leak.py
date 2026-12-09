"""PaalmanPingsMonteCarloAbsorption leaks its output workspaces.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

Runs the algorithm five times on a synthetic IN5 workspace, deleting every
output after each call, and prints the process memory (RSS). The control,
MonteCarloAbsorption called directly, stays flat.

Usage:  python reproduce_leak.py     (Linux: reads /proc/self/status)
"""
import gc

from mantid.simpleapi import (AddSampleLog, ConvertUnits, CreateSimulationWorkspace, DeleteWorkspace,
                              MonteCarloAbsorption, PaalmanPingsMonteCarloAbsorption, SetBeam, SetSample, mtd)


def rss_mb():
    with open("/proc/self/status") as status:
        for line in status:
            if line.startswith("VmRSS"):
                return int(line.split()[1]) / 1024


def delete_all_but(keep):
    for name in mtd.getObjectNames():
        if name != keep and mtd.doesExist(name):
            DeleteWorkspace(name)
    gc.collect()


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
MONTE_CARLO = dict(EventsPerPoint=100, SparseInstrument=True, NumberOfDetectorRows=5, NumberOfDetectorColumns=20)
print(f"size of one workspace: {mtd['data'].getMemorySize() / 2**20:.0f} MB")


def control():
    ConvertUnits("data", OutputWorkspace="wavelength", Target="Wavelength", EMode="Direct")
    SetBeam("wavelength", Geometry={"Shape": "Slit", "Width": 1.6, "Height": 3.5})
    MonteCarloAbsorption("wavelength", OutputWorkspace="factor", **MONTE_CARLO)


def paalman_pings():
    PaalmanPingsMonteCarloAbsorption(InputWorkspace="data", CorrectionsWorkspace="factors", Shape="Preset",
                                     BeamHeight=3.5, BeamWidth=1.6, **MONTE_CARLO)


for test in (control, paalman_pings):
    values = []
    for _ in range(5):
        test()
        delete_all_but("data")
        values.append(rss_mb())
    growth = (values[-1] - values[1]) / (len(values) - 2)
    print(f"{test.__name__:14s} RSS after each call (MB): {' '.join(f'{v:6.0f}' for v in values)}"
          f"   growth per call: {growth:5.0f} MB   workspaces left: {mtd.getObjectNames()}")
