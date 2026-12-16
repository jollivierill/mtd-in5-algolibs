<div align="center">

# reductionlib

**One-call data reduction for the IN5 time-of-flight spectrometer at the ILL, built on Mantid.**

![Version](https://img.shields.io/badge/version-2026.12.16-blue)
![Python](https://img.shields.io/badge/python-3.12-3776AB?logo=python&logoColor=white)
![Mantid](https://img.shields.io/badge/Mantid-6.16-1f6feb)
![Instrument](https://img.shields.io/badge/instrument-ILL%20IN5-orange)

[Features](#features) •
[Requirements](#requirements) •
[Quick start](#quick-start) •
[Examples](#examples) •
[Documentation](#documentation) •
[Project layout](#project-layout)

</div>

---

> [!NOTE]
> The reference copy of this library is kept on GitLab, in the sub-directory
> `.../algorithms/dev/`.

## About

`reductionlib` converts raw IN5 NeXus files into normalised, background-subtracted
spectra, S(Q, ω) and S(2θ, ω), in a single `reduce(...)` call. It wraps Mantid's
official **DirectILL** algorithms, so you do not have to chain them yourself, and it
can process a whole series of samples (for example a temperature scan) in one go.

## Features

- **Run handling**: Mantid run syntax (`"317129-317136"`, `"317129+317131"`) and batches of many samples.
- **Normalisation** to the monitor or to the counting time, and to vanadium.
- **Background removal**: empty container and cadmium subtraction, `S = M − T·EC − (1−T)·Cd`.
- **Elastic-peak reference (ELP)** taken from a separate run.
- **Detector masking** by 2θ range, by detector ID or from a mask file.
- **Flat-background subtraction**, estimated from the data and scaled by a factor you choose.
- **Self-shielding (self-absorption) correction**, with three Mantid methods:

  | Method | Mantid algorithm | Container treatment |
  |---|---|---|
  | `"DirectILL"` *(default)* | `MonteCarloAbsorption`, same calculation as `DirectILLSelfShielding`² | `T · EC`, with the given transmission |
  | `"PaalmanPingsMonteCarlo"` | `MonteCarloAbsorption`, same calculation as `PaalmanPingsMonteCarloAbsorption`¹ | Paalman-Pings factors `A_c,sc / A_c,c` |
  | `"PaalmanPingsNumerical"` | `PaalmanPingsAbsorptionCorrection` | Paalman-Pings factors (elastic approximation) |

  ¹ Run step by step, because `PaalmanPingsMonteCarloAbsorption` and `ApplyPaalmanPingsCorrection`
  leak about 13 GB per IN5 sample in Mantid 6.13. The results are identical.

  ² With linear instead of spline interpolation: 7 s instead of about 5 hours per IN5 sample
  (1024 channels), for the same factor (difference below 0.004 %, about 1000 times smaller than
  the Monte Carlo noise).

  With `"Full Instrument"`, these calculations can take hours. Each one starts with a warning giving the expected
  duration, then shows a progress bar with the time left. In Workbench the bar is in its
  own window; elsewhere it is a text bar.
- **Memory control**: `FreeMemory=True` deletes the workspaces of each sample once it is saved,
  then the shared references, and gives the memory back to the system, in Workbench and in plain
  Python. A warning is printed once if the memory is not recovered.

- **Flexible output**: NeXus S(Q, ω) and S(2θ, ω), grouped 2θ spectra, and NXSPE files for MSlice or Horace.

## How it works

```mermaid
flowchart LR
    A[Raw runs] --> B[Load and add<br/>DirectILLCollectData]
    B --> C[Normalise<br/>monitor or time, vanadium]
    C --> D[Subtract EC and Cd]
    D --> E[Mask detectors]
    E --> F[Flat background<br/><i>optional</i>]
    F --> G[Self-shielding<br/><i>optional</i>]
    G --> H["Convert to S(Q,ω) and S(2θ,ω)<br/>DirectILLReduction"]
    H --> I[(Save files)]
```

Vanadium and the ELP reference are loaded **once per batch** and reused for every sample.
The cadmium is loaded once too when an `ELPReferenceRun` is given; otherwise it is
reloaded for each sample, like the empty container, to match that sample's time axis.

## Requirements

| Requirement | Notes |
|---|---|
| [Mantid](https://www.mantidproject.org/) | Tested with 6.16 (Python 3.12). Workbench or a `conda` environment both work. |
| `numpy`, `scipy` | Shipped with Mantid. |
| `helpfuncs.py` | Only needed when `flatBkgScaling` is used. |

Mantid is imported only when a reduction starts, so the module can be imported (for
example to read its documentation) outside a Mantid session.

## Installation

Inside the ILL or through `visa.ill.fr` there is nothing to build or copy. Point Python to the directory where
`reductionlib.py` sits, written `/path/to/reductionlib/` below, and you always
use its current version.

Either add the directory at the top of your reduction script:

```python
import sys
sys.path.append("/path/to/reductionlib/")
from reductionlib import reduce
```

or set it once in your shell (for example in `~/.bashrc`):

```bash
export PYTHONPATH="/path/to/reductionlib/:$PYTHONPATH"
```

From *command line* with `conda` environment, run your scripts from the `Mantid` environment after activating when necessary:

```bash
conda activate mantid_env
python my_reduction.py
```

## Quick start

```python
from mantid.simpleapi import config
from reductionlib import reduce

config.appendDataSearchDir("/path/to/rawdata/")             # where the raw files are
config["defaultsave.directory"] = "/path/to/processed/"     # where results are written

reduce(
    sampleRuns="317129-317136",
    OutputLabels="IN5-317129-317136",
    Vanadium="307530-307532",
    emptyRuns="316994-316999",       # (optional)
    cadmiumRuns="316970-316975",     # (optional)
    sampleTransmission=0.8,          # required whenever emptyRuns is given
    eBin="-5.0, 0.025, 2.75",        # meV: start, step, end
    SaveNexusSQW=True,
)
```

This produces the workspaces `IN5-317129-317136-sqw` and `IN5-317129-317136-stw`, and
the file `IN5-317129-317136-sqw.nxs` in the save directory.

> [!IMPORTANT]
> `sampleTransmission` must be set explicitly whenever `emptyRuns` is given.
> Otherwise the reduction stops with a `ValueError` before any data are loaded.
> The Paalman-Pings methods are exempt, because they compute the container factor themselves.

## Examples

(see also the full examples at the subdirectory `.../tests/`)

<details>
<summary><b>Temperature series in the same container</b></summary>

```python
temperatures = [10, 100, 200, 300]
reduce(
    sampleRuns=["317129-317136", "317137-317144", "317145-317152", "317153-317160"],
    OutputLabels=[f"LiPS_5A_{t}K" for t in temperatures],
    emptyRuns=["316994-316999"] * len(temperatures),   # one entry per sample
    sampleTransmission=0.8,                            # one value for all, or one per sample
    Vanadium="307530-307532",
    cadmiumRuns="316970-316975",
    eBin="-5.0, 0.025, 2.75",
    SaveNexusSQW=True,
    FreeMemory=True,
)
```

</details>

<details>
<summary><b>Self-shielding correction (DirectILL)</b></summary>

```python
reduce(
    sampleRuns="317129-317136",
    OutputLabels="LiPS_5A_ssc",
    Vanadium="307530-307532",
    emptyRuns="316994-316999",
    cadmiumRuns="316970-316975",
    sampleTransmission=0.8,
    SelfShielding=True,
    SampleGeometry={"Shape": "Cylinder", "Height": 4.0, "Radius": 0.5,
                    "Center": [0.0, 0.0, 0.0]},                        # cm
    SampleMaterial={"ChemicalFormula": "Li2 S", "SampleMassDensity": 1.66},
    ContainerGeometry={"Shape": "HollowCylinder", "Height": 4.0,
                       "InnerRadius": 0.5, "OuterRadius": 0.55,
                       "Center": [0.0, 0.0, 0.0]},
    ContainerMaterial={"ChemicalFormula": "Al", "SampleNumberDensity": 0.0602},
    SaveNexusSQW=True,
)
```

</details>

<details>
<summary><b>Full Paalman-Pings correction</b></summary>

```python
reduce(
    ...,                                         # same runs, sample and container as above
    SelfShielding=True,
    SelfShieldingMethod="PaalmanPingsMonteCarlo",   # or "PaalmanPingsNumerical"
    # sampleTransmission is not used: A_c,sc / A_c,c scales the empty container
)
```

`S = ((M − Cd) − A_c,sc / A_c,c · (EC − Cd)) / A_s,sc`. Without a container this becomes `S = M / A_s,s`.

</details>

<details>
<summary><b>Object-oriented interface</b></summary>

```python
from dataclasses import replace
from reductionlib import ReductionOptions, IN5Reducer

options = ReductionOptions(sampleRuns="317129-317136", OutputLabels="IN5-T05",
                           Vanadium="307530-307532", emptyRuns="316994-316999",
                           sampleTransmission=0.8, SaveNexusSQW=True)
IN5Reducer(options).run()

# Re-run with one setting changed
IN5Reducer(replace(options, OutputLabels="IN5-T09", sampleTransmission=0.9)).run()
```

</details>

## Output files

| Option | Default | Writes |
|---|:---:|---|
| `SaveNexusSQW` | `False` | `<label>-sqw.nxs`: S(Q, ω) |
| `SaveNexusSTW` | `False` | `<label>-stw.nxs`: S(2θ, ω); `<label>-<N>-groups-stw.nxs` with `NbGroups=N` |
| `SaveNXSpe` | `False` | `<label>-stw.nxspe`, for MSlice or Horace |

Files go to Mantid's `defaultsave.directory`, and an existing file with the same name is
overwritten. When a flat background is subtracted the names change; see
[§7.8 of the manual](docs/user_manual.md#78-saving-the-results).

## Documentation

The **[user manual](docs/user_manual.md)** is written for non-specialists and covers:

- every option, with its default value ([parameter reference](docs/user_manual.md#8-complete-parameter-reference));
- step-by-step diagrams of the processing;
- self-shielding geometry and material definitions;
- ready-to-use recipes;
- a troubleshooting guide that lists every error message.

The docstrings of `reduce`, `ReductionOptions` and `IN5Reducer` give the same
information in Python:

```python
import reductionlib
help(reductionlib.reduce)
```

## Project layout

```text
reductionlib/                # sub-project of mtd-in5-algolibs
├── reductionlib.py          # the library
├── helpfuncs.py             # helper functions
├── README.md
├── docs/
│   ├── user_manual.md       # user manual
│   ├── user_manual.html     # HTML rendering of the manual
│   └── mantid-bug-report/   # Mantid issues found while writing the library
├── data/mtd/                # sample output files (.nxs, .nxspe)
└── tests/                   # example scripts (exampleA.py … exampleE.py) and their data
```

The single-crystal companion, [`reductionlibSX`](../reductionlibSX/README.md), is in the
same repository.

## Known limitations

- The vanadium is not corrected for self-shielding.
- Multiple scattering is not corrected.
- The Monte Carlo self-shielding is slow with `SimulationInstrument="Full Instrument"`.
  Keep the default sparse instrument, and lower `EventsPerPoint` for quick checks.
- One IN5 workspace takes about 2.3 GB, and a reduction with container, cadmium and
  self-shielding holds 5 to 10 at once. Use `FreeMemory=True` for long series, or
  `mtd.clear()` followed by `reductionlib.release_unused_memory()` between two sets
  ([manual §7.9](docs/user_manual.md#79-memory-and-messages)).

## Versioning

Versions follow the release date (`YYYY.MM.DD`) and are available as
`reductionlib.__version__`. The version is also printed at the start of every reduction.

---

<sub>This version was written with the help of Claude Opus 5.5 (Anthropic), an AI assistant.</sub>
