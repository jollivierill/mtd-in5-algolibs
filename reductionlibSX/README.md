<div align="center">

# reductionlibSX

**One-call reduction of IN5 single-crystal rotation scans to NXSPE files, built on Mantid.**

![Version](https://img.shields.io/badge/version-2026.12.16-blue)
![Python](https://img.shields.io/badge/python-3.11-3776AB?logo=python&logoColor=white)
![Mantid](https://img.shields.io/badge/Mantid-6.13-1f6feb)
![Instrument](https://img.shields.io/badge/instrument-ILL%20IN5-orange)

[Features](#features) •
[Quick start](#quick-start) •
[Examples](#examples) •
[Parameters](#parameters) •
[Changes from the previous version](#changes-from-the-previous-version) •
[Troubleshooting](#troubleshooting)

</div>

---

## About

`reductionlibSX` converts every raw IN5 file of a single-crystal rotation scan into one
normalised NXSPE file, with the sample rotation angle `Psi` taken from the `SRot` log. The
files are ready for Horace or MSlice. It is the single-crystal companion of `reductionlib`
(powders and liquids), and wraps Mantid's **DirectILL** algorithms the same way.

## Features

- **Rotation scans**: one NXSPE file per run, `Psi = (Offset − 180) − SRot` (Horace convention).
- **Common elastic-peak reference (ELP)**: every run is put on the elastic channel fitted on a reference run.
- **Vanadium normalisation** with the integrated vanadium.
- **Empty-container subtraction**, `S = M − T·EC`, one container for all runs or one per run.
- **Detector masking**, combined: counts threshold, whole tubes, mask file, vanadium diagnostics, 2θ range.
- **Energy grid** common to all files: constant or variable steps, or the *natural* steps of the TOF channels.
- **Pixel grouping** N×N to reduce file size and the Horace processing time.
- **Watch mode**: reduce the new runs as they are measured.
- **Memory control**: intermediate workspaces are deleted as soon as they are used.

## How it works

```mermaid
flowchart LR
    A[Vanadium] --> B[Integral<br/>+ diagnostics]
    R[ELP reference] --> C[Elastic channel<br/>+ energy grid]
    S[Sample run] --> D[Load on the<br/>ELP channel]
    D --> E["Subtract T·EC<br/><i>optional</i>"]
    E --> F[Mask]
    F --> G[÷ vanadium integral]
    G --> H[TOF → ΔE<br/>rebin]
    H --> I["Group N×N<br/><i>optional</i>"]
    I --> J[(NXSPE, Psi)]
```

Vanadium, ELP reference and mask are prepared **once per batch**. Each different empty
container is loaded once. All inputs are checked **before** the first file is loaded.

## Quick start

```python
import sys
sys.path.append("/path/to/reductionlibSX/")
from mantid.simpleapi import config
from reductionlibSX import reduceSX

config.appendDataSearchDir("/path/to/exp/rawdata/")                          # samples
config.appendDataSearchDir("/net4/serdon/illdata/262/in5/internalUse/rawdata/")  # vanadium
config["defaultsave.directory"] = "/path/to/exp/processed/spe/"             # output

reduceSX(
    Vanadium="307530-307532",
    ELPReferenceRun="318435-318437",
    sampleRuns=[str(run) for run in range(318587, 318612)],
    Offset=368.3,                      # rotation-table offset (deg)
    eBins=[-1.0, 0.0125, 2.46],        # meV: Emin, step, Emax
)
```

This writes `sqw_318587.nxspe`, …, `sqw_318611.nxspe` in the save directory, and returns
their paths.

Existing scripts written for the previous version (`import reductionlibSX as rd;
rd.reduceSX(...)`) work unchanged, except in the cases listed in
[Changes from the previous version](#changes-from-the-previous-version).

## Examples

<details>
<summary><b>Empty-container subtraction</b></summary>

```python
reduceSX(
    Vanadium="307530-307532",
    ELPReferenceRun="318435-318437",
    sampleRuns=samples,
    emptyRuns="200769-200775",      # one container for all runs (loaded once) ...
    # emptyRuns=[...],              # ... or one per run (None: no subtraction for that run)
    sampleTransmission=0.75,        # required with emptyRuns: S = M - 0.75 * EC
    Offset=368.3,
    eBins=[-1.0, 0.0125, 2.46],
)
```

</details>

<details>
<summary><b>Masks, natural energy steps and pixel grouping</b></summary>

```python
reduceSX(
    ...,
    eBins=[-1.0, 0, 2.46],    # step 0: the natural steps of the TOF channels in [-1, 2.46] meV
    MaskThreshold=5.0,        # pixels with < 5 counts in the ELP reference (e.g. magnet shadow)
    MaskedTubes=[149],        # noisy tube: 5th panel from large angles, tube 21 = 4*32 + 21
    MaskWithVana=True,        # + pixels rejected by the vanadium diagnostics
    MaskFile="Mask.xml",      # + a Mantid mask file
    min2Theta=5.0,            # + 2theta < 5 deg
    GroupBy=4,                # average 4 tubes x 4 pixels
)
```

All the masks given are combined.

</details>

<details>
<summary><b>Reduction during the measurement (watch mode)</b></summary>

```python
while True:
    reduceSX(
        Vanadium="307530-307532",
        ELPReferenceRun="318435-318437",
        sampleRuns=["next"] * 10,      # reduce the next 10 runs; the names are not used
        Offset=368.3,
        eBins=[-1.0, 0.0125, 2.46],
        CheckEvery=41,                 # look for new files every 41 s
        WatchDirectory="/path/to/exp/rawdata/",   # default: ../rawdata/
    )
```

The newest file of the directory is still being written, so a run is reduced as soon as a
newer file appears. The run being measured when `reduceSX` starts is the first one
reduced. Each run is reduced once, in run-number order.

</details>

<details>
<summary><b>Object-oriented interface</b></summary>

```python
from dataclasses import replace
from reductionlibSX import SXReductionOptions, IN5SXReducer

options = SXReductionOptions(Vanadium="307530-307532", ELPReferenceRun="318435-318437",
                             sampleRuns=samples, Offset=368.3, eBins=[-1.0, 0.0125, 2.46])
files = IN5SXReducer(options).run()

# Same scan, grouped 4 x 4, with another prefix
IN5SXReducer(replace(options, GroupBy=4, OutputPrefix="sqw4x4_")).run()
```

</details>

## Parameters

| Parameter | Default | Meaning |
|---|:---:|---|
| `Vanadium` | *required* | Vanadium run(s) for the detector normalisation. |
| `ELPReferenceRun` | *required* | Run(s) whose fitted elastic channel is used for every sample and container. |
| `sampleRuns` | *required* | Sample run(s), one output file per entry. Strings or integers; `"a+b"` sums runs. |
| `OutputPrefix` | `"sqw_"` | Files are named `<OutputPrefix><run>.nxspe`, in `defaultsave.directory`; an existing file is replaced. |
| `Offset` | `None` | Rotation-table offset (deg): `Psi = (Offset − 180) − SRot`. A missing offset counts as 0 (with a warning). |
| `eBins` | *required* | Energy grid (meV): `dE`, `[Emin, dE, Emax]`, `[E0, dE1, E1, dE2, E2, …]`, or `0` / `[Emin, 0, Emax]` for the natural steps. A string `"-1, 0.0125, 2.46"` is accepted. |
| `emptyRuns` | `None` | Empty container run(s): one for all, or one per sample (`None` entries allowed). |
| `sampleTransmission` | `None` | Transmission `T` in [0, 1], one value or one per sample. Required with `emptyRuns`. |
| `MaskThreshold` | `None` | Mask pixels whose integrated ELP-reference counts are below this value. |
| `MaskedTubes` | `None` | Tube number(s) to mask, 0–383 from the large angles. |
| `MaskWithVana` | `None` | If true, mask the pixels rejected by `DirectILLDiagnostics` on the vanadium. |
| `MaskFile` | `None` | Mantid mask file to apply. |
| `min2Theta` / `max2Theta` | `None` | Mask below / above this scattering angle (deg). |
| `GroupBy` | `None` | Average N tubes × N pixels; N in 2, 4, 8, 16, 32, 64, 128. |
| `CheckEvery` | `None` | Watch mode: period (s) of the check for new raw files. |
| `WatchDirectory` | `../rawdata/` | Raw-data directory watched in watch mode. |
| `FreeMemory` | `True` | Delete each intermediate workspace once used, and the shared references at the end, then give the memory back to the system. A warning is printed once if the memory is not recovered. |
| `LogLevel` | `3` | Mantid log level (3: errors only). |

## Changes from the previous version

The previous version is kept as `reductionlibSX_v_2026_10_16.py`. For the usual settings (a list of
sample runs, no empty container, one mask), the output files are **bit-identical** to
those of the previous version; this was checked on runs 318612–318613 of experiment
4-01-1956, including against the files written during the experiment.

Bugs fixed:

| Previous behaviour | Now |
|---|---|
| With a different empty container per run, no container was ever loaded: the reduction crashed, or subtracted the wrong container. | Each different container is loaded once, when it is first needed. |
| `GroupBy` always grouped 8×8, whatever the value given; an even value not dividing 384 and 256 (e.g. 6) crashed after loading everything. | Groups `GroupBy`×`GroupBy`; invalid values are rejected before loading. |
| `MaskedTubes` also masked the last pixel of the previous tube (IDs `256·t` to `256·(t+1)`). | Masks exactly the 256 pixels of the tube (IDs `256·t+1` to `256·(t+1)`). |
| Masks did not combine: `MaskedTubes` replaced `MaskThreshold`, `MaskFile` replaced both, `MaskWithVana` was ignored when another mask was given. | All the masks given are combined. |
| `eBins=0.1` (a plain number) crashed; `eBins=[0]` did not select the natural binning. | Both work as documented. |
| In watch mode, once one new file had appeared, the same file was reduced again at every iteration without waiting. | Each new run is reduced once, when it is complete. |
| An existing output file was looked for in `spe/` instead of the save directory. | The file in the save directory is replaced. |
| The `emptyRuns` / `sampleTransmission` lists of the calling script were modified, and a one-value tuple of transmissions silently reduced only the first sample. | Inputs are never modified; lists and tuples behave the same. |
| `sampleTransmission` defaulted to 0: a given container was silently not subtracted. | `sampleTransmission` is required with `emptyRuns` (`ValueError` otherwise). |
| Missing `eBins` printed an error and returned; other wrong inputs failed after minutes of loading. | Every input is checked before loading; errors raise `ValueError`. |
| Integer run numbers crashed. | Accepted. |
| Without `Offset`, `Psi = −SRot`, but `Psi = (Offset − 180) − SRot` with it: leaving the offset out was not the same as `Offset=0` (180° apart). | `Psi = (Offset − 180) − SRot` always; a missing offset counts as 0, with a warning. Scripts without `Offset` now get Psi shifted by −180°. |
| Four full-size workspaces per run were kept until the end of the run. | With `FreeMemory`, at most two at a time; nothing is left in Mantid at the end. |
| In Workbench, the memory was not recovered although the workspaces were deleted (43 GB left after 4 runs with an empty container, Mantid 6.16). | Less than 1 GB left, whatever the machine and its Mantid settings (2026.12.16). |

Behaviour kept on purpose (unchanged physics):

- The sample is loaded with the default flat-background subtraction of
  `DirectILLCollectData`, the vanadium and the empty container without it.
- `CorrectKiKf` and `DetectorEfficiencyCorUser` are not applied.

New options: `max2Theta`, `WatchDirectory`. `reduceSX` now returns the list of saved files.

## Troubleshooting

| Message | Cause and fix |
|---|---|
| `Vanadium must be defined.` / `ELPReferenceRun must be defined.` | Both runs are required. |
| `eBins must be defined …` / `eBins must have 1 or an odd number of values` | See the `eBins` forms above. |
| `A zero eBins step is only allowed for the natural binning` | Use `0` or `[Emin, 0, Emax]`, or give a non-zero step. |
| `emptyRuns requires sampleTransmission …` | Give `T`, one value or one per sample. |
| `The number of emptyRuns (…) and sample runs (…) does not match` | Give one container for all, or one per sample (same for `sampleTransmission`). |
| `GroupBy=…: N x N pixel groups need N to divide …` | Use 2, 4, 8, 16, 32, 64 or 128. |
| `Raw data directory to watch not found` | Set `WatchDirectory`, or start the script from `.../processed/`. |
| A tube number is out of range | Tubes are numbered 0–383 from the large angles. |

## Tests

```bash
conda activate mantid_env
python -m pytest tests/          # unit tests, with a fake Mantid: no data needed
```

`tests/example_reduction.py` is a complete reduction script for experiment 4-01-1956.

## Project layout

```text
reductionlibSX/
├── reductionlibSX.py          # the library
├── reductionlibSX_v_2026_10_16.py  # previous version, for reference
├── README.md
├── dev/                       # development version (automatic reduction), see dev/README.md
└── tests/
    ├── test_reductionlibSX.py # unit tests (fake Mantid)
    └── example_reduction.py   # example script on real data
```

## Versioning

Versions follow the release date (`YYYY.MM.DD`) and are available as
`reductionlibSX.__version__`. The version is printed at the start of every reduction.

---

<sub>This version was written with the help of Claude Opus 5.5 (Anthropic), an AI assistant.</sub>
