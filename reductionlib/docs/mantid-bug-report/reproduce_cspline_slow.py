"""MonteCarloAbsorption with a sparse instrument and Interpolation="CSpline"
takes a time that grows with the square of the number of wavelength bins.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

DirectILLSelfShielding forces Interpolation="CSpline", so it is affected too.
The script uses a synthetic IN5 workspace (98 304 spectra), so it needs no
data files. It runs in about 4 minutes.

Usage:  python reproduce_cspline_slow.py
"""
import time

import numpy as np
from mantid.simpleapi import (AddSampleLog, ConvertUnits, CreateSimulationWorkspace, DirectILLSelfShielding,
                              MonteCarloAbsorption, SetSample, config)

config.setLogLevel(3)
SPARSE = {"SparseInstrument": True, "NumberOfDetectorRows": 5, "NumberOfDetectorColumns": 20}


def make_workspace(bins):
    """IN5 in wavelength (direct geometry, Ei = 3.27 meV) with `bins` bins per spectrum."""
    CreateSimulationWorkspace(Instrument="IN5", BinParams=f"5000,{4000 / bins},9000", UnitX="TOF",
                              OutputWorkspace="tof")
    AddSampleLog("tof", LogName="Ei", LogText="3.27", LogType="Number", LogUnit="meV")
    SetSample("tof", Geometry={"Shape": "HollowCylinder", "Height": 3.5, "InnerRadius": 0.6, "OuterRadius": 0.7,
                               "Center": [0.0, 0.0, 0.0]},
              Material={"ChemicalFormula": "Li2 Si S", "SampleMassDensity": 1.0})
    ConvertUnits("tof", OutputWorkspace="wavelength", Target="Wavelength", EMode="Direct")


def timed(**kwargs):
    start = time.time()
    factors = MonteCarloAbsorption("wavelength", OutputWorkspace="factors", EventsPerPoint=50, **kwargs)
    return time.time() - start, factors.extractY()


print("1. MonteCarloAbsorption, sparse instrument 5 x 20, 50 events per point")
for bins in (10, 20, 40, 80):
    make_workspace(bins)
    t_linear, _ = timed(Interpolation="Linear", **SPARSE)
    t_spline, _ = timed(Interpolation="CSpline", **SPARSE)
    print(f"   {bins:3d} bins: Linear {t_linear:6.1f} s   CSpline {t_spline:6.1f} s")

print("2. Same with the full instrument (no sparse interpolation)")
make_workspace(40)
t_linear, _ = timed(Interpolation="Linear", SparseInstrument=False)
t_spline, _ = timed(Interpolation="CSpline", SparseInstrument=False)
print(f"    40 bins: Linear {t_linear:6.1f} s   CSpline {t_spline:6.1f} s")

print("3. Results, sparse instrument, 40 bins")
_, linear = timed(Interpolation="Linear", **SPARSE)
_, spline = timed(Interpolation="CSpline", **SPARSE)
_, other_seed = timed(Interpolation="Linear", SeedValue=42, **SPARSE)
print(f"   Linear vs CSpline:          max relative difference {np.nanmax(abs(linear - spline) / spline):.1e}")
print(f"   seed 123456789 vs 42:       median relative difference "
      f"{np.nanmedian(abs(other_seed - linear) / linear):.1e} (Monte Carlo noise)")

print("4. DirectILLSelfShielding (forces CSpline), sparse instrument, 40 bins")
start = time.time()
DirectILLSelfShielding(InputWorkspace="tof", OutputWorkspace="directill", EventsPerPoint=50)
print(f"   {time.time() - start:.1f} s")
