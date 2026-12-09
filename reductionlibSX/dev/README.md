<div align="center">

# reductionlibSX — development version

**IN5 single-crystal reduction with an automatic reduction mode during the measurement.**

![Version](https://img.shields.io/badge/version-2026.12.08--dev-yellow)
![Python](https://img.shields.io/badge/python-3.11-3776AB?logo=python&logoColor=white)
![Mantid](https://img.shields.io/badge/Mantid-6.13-1f6feb)
![Instrument](https://img.shields.io/badge/instrument-ILL%20IN5-orange)

[Automatic reduction](#automatic-reduction) •
[Conditions checked](#conditions-checked) •
[Quick start](#quick-start) •
[Stopping](#stopping-and-following) •
[Changes from the stable version](#changes-from-the-stable-version) •
[Tests](#tests)

</div>

---

## About

This directory holds the development version of `reductionlibSX`. The stable version,
`../reductionlibSX.py` (2026.12.07), is unchanged, and its [README](../README.md)
documents the reduction itself: parameters, masks, energy grids, empty container.
The [user manual](docs/user_manual.md) ([HTML](docs/user_manual.html)) covers both, in
plain words, with recipes and a FAQ.

Everything in the stable version works the same here. The one addition is the
**automatic reduction**: once a reduction is set up, `automaticReduction=True` keeps
reducing the new runs as they are measured, with no loop in the script.

## Automatic reduction

```mermaid
flowchart LR
    S[Set-up:<br/>references +<br/>sampleRuns] --> W{New run<br/>in rawdata?}
    W -- no --> T[wait CheckEvery s] --> W
    W -- yes --> C{Previous run:<br/>same conditions?}
    C -- yes --> R[Reduce it<br/>→ NXSPE] --> W
    C -- no --> X[Stop +<br/>message]
```

1. The references (vanadium, ELP reference, masks, energy grid) are prepared once, and
   the `sampleRuns` given, if any, are reduced as usual. Wrong inputs raise an error
   here, before anything runs in the background.
2. The raw-data directory (`WatchDirectory`, default `../rawdata/`) is then scanned
   every `CheckEvery` seconds (default 30 s).
3. The newest file is the run being measured. **When a new run appears, the previous one
   is complete** and is reduced. Each run is reduced once, in run-number order.
4. **Before reducing a run**, its measurement conditions are compared with those of the
   reference run. On any change, the automatic reduction **stops** and says why: in the
   Mantid Workbench *Messages* window (as an error) or, outside Workbench, on the
   terminal (standard error).

The first run reduced automatically:

- with `sampleRuns` whose last run is in the raw-data directory, it is the run after
  that one. The runs measured since the set-up are reduced first, so none is missed.
- otherwise, it is the run being measured when the automatic reduction starts.

New runs are reduced with the empty container and transmission of the last sample run.
If no `sampleRuns` are given, they use the single `emptyRuns` / `sampleTransmission`.

## Conditions checked

Each condition is read from the NeXus file of the run (with `h5py`, without loading the
data):

| Condition | NeXus field |
|---|---|
| Incident wavelength | `entry0/wavelength` |
| Acquisition mode | `entry0/acquisition_mode` (0 elastic, 1 inelastic/TOF) |
| Temperature setpoint | `entry0/sample/setpoint_temperature` |
| Magnetic field setpoint | `entry0/sample/additional_environment/MagneticField/setpoint_field` |
| Pressure setpoint | `entry0/sample/additional_environment/SampleSettings/setpoint_pressure` |

- **Reference:** the last sample run when its file is in the raw-data directory,
  otherwise the first run reduced automatically.
- **ELP wavelength:** the wavelength of every run is also checked against that of the ELP
  reference.
- **Tolerance:** values are equal within the single precision they are stored in. A field
  missing from the file (no magnet) must stay missing: a magnet that appears also stops
  the reduction.

Example of the message (experiment 4-01-1956, change of wavelength):

```text
Automatic reduction stopped: run 318748 was not measured in the conditions of run 318612:
    wavelength 3.2 A instead of 4.8 A (ELP reference)
3 run(s) reduced automatically (318613 to 318615). Set up a new reduction for the new conditions.
```

## Quick start

In the Mantid Workbench script editor:

```python
import sys
sys.path.append("/path/to/reductionlibSX/dev/")
from mantid.simpleapi import config
from reductionlibSX import reduceSX, stopAutomaticReduction

config.appendDataSearchDir("/path/to/exp/rawdata/")
config.appendDataSearchDir("/net4/serdon/illdata/262/in5/internalUse/rawdata/")  # vanadium
config["defaultsave.directory"] = "/path/to/exp/processed/spe/"

reduction = reduceSX(
    Vanadium="307530-307532",
    ELPReferenceRun="318435-318437",
    sampleRuns=["318612"],             # optional: the runs already measured
    Offset=368.3,
    eBins=[-1.0, 0.0125, 2.46],
    WatchDirectory="/path/to/exp/rawdata/",   # default: ../rawdata/
    CheckEvery=30,                     # scan period (s), default 30
    automaticReduction=True,
)
```

In Workbench (or an interactive Python or IPython session), `reduceSX` returns as soon as
the set-up is done. The automatic reduction then runs in the background, and Workbench
stays free for other work, including other reductions. In a terminal script, `reduceSX`
blocks until the automatic reduction stops; **Ctrl+C** stops it cleanly.

`tests/example_workbench_automatic_reduction.py` is a complete Workbench script: one tab
checks the conditions, starts, follows, shows and stops the automatic reduction
(`ACTION = "check" | "start" | "status" | "show" | "stop"`).
`tests/example_automatic_reduction.py` is the terminal version. Workbench does not run a
script's `if __name__ == "__main__":` block, so that one does nothing in Workbench.

## Stopping and following

```python
stopAutomaticReduction()      # stop (the run being reduced is finished first)

reduction                     # <AutomaticReduction of …/rawdata: running, 12 run(s) reduced, last 318624>
reduction.status              # "running", "stopped by the user", "stopped: conditions changed at run …", …
reduction.reduced_runs        # [318613, 318614, …]
reduction.saved_files         # paths of the NXSPE files written
reduction.stop()              # same as stopAutomaticReduction()
```

`stopAutomaticReduction()` works even when the returned object was not kept. In
Workbench, `reduction` exists only in the script tab that started it. The
Workbench *Abort* button does not reach the background reduction: use
`stopAutomaticReduction()`.

Only one automatic reduction can run at a time in a Mantid session. Its workspaces are
named `auto_…` (`auto_Vanadium`, `auto_318613-raw`, …), so a manual reduction can run at
the same time without a clash. With `FreeMemory=True` (the default), they are all
deleted when the automatic reduction ends.

The last run of a measurement has no successor, so it is never reduced automatically.
Reduce it as usual once it is complete.

## Changes from the stable version

| | Stable 2026.12.07 | Development |
|---|---|---|
| Reduction during the measurement | `CheckEvery` + an external `while True` loop, `len(sampleRuns)` runs per call | `automaticReduction=True`: no loop, all new runs, in the background |
| Conditions of the new runs | not checked | wavelength, acquisition mode, temperature, field and pressure setpoints: stop on change |
| `sampleRuns` | required | optional with `automaticReduction` |
| `CheckEvery` | needed for the watch mode | scan period of the automatic reduction (default 30 s); alone, still the former watch mode |
| Return value | list of the saved files | the same, or the `AutomaticReduction` with `automaticReduction` |
| `RawDataWatcher.next_run()` | returns the run number as a string | returns it as an integer |

The reduction of each run is the same code as in the stable version. The outputs are
**bit-identical**; this was checked on runs 318612–318615 against the files written
during experiment 4-01-1956.

New in the API: `AutomaticReduction`, `MeasurementConditions`, `stopAutomaticReduction`,
`IN5SXReducer.reduce_run()` (reduces one run and returns the file path) and
`IN5SXReducer.finish()`.

## Tests

```bash
conda activate mantid_env
cd dev
python -m pytest tests/          # unit tests, with a fake Mantid and small NeXus files
```

## Layout

```text
dev/
├── reductionlibSX.py                    # development version of the library
├── README.md
├── docs/
│   ├── user_manual.md                   # user manual
│   └── user_manual.html                 # the same, for a browser
└── tests/
    ├── test_reductionlibSX.py           # unit tests (fake Mantid, h5py)
    ├── example_automatic_reduction.py   # automatic reduction, terminal script
    └── example_workbench_automatic_reduction.py  # the same, driven from Workbench
```

---

<sub>This version was written with the help of Claude Opus 5.5 (Anthropic), an AI assistant.</sub>
