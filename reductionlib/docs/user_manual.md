# `reductionlib` — User Manual

*Data reduction for the IN5 time-of-flight spectrometer (ILL), running inside Mantid.*
*Library version 2026.12.16.*

---

## Contents

1. [What does `reductionlib` do?](#1-what-does-reductionlib-do)
2. [Before you start](#2-before-you-start)
3. [Quick start: your first reduction](#3-quick-start-your-first-reduction)
4. [Key ideas in plain words](#4-key-ideas-in-plain-words)
5. [What happens to your data, step by step](#5-what-happens-to-your-data-step-by-step)
6. [Telling the library which runs to use](#6-telling-the-library-which-runs-to-use)
7. [Feature guide](#7-feature-guide)
   - 7.1 [Normalisation (vanadium, monitor or time)](#71-normalisation-vanadium-monitor-or-time)
   - 7.2 [Removing the container and the instrument background](#72-removing-the-container-and-the-instrument-background)
   - 7.3 [Elastic-peak reference (ELP)](#73-elastic-peak-reference-elp)
   - 7.4 [Masking detectors](#74-masking-detectors)
   - 7.5 [Flat-background subtraction](#75-flat-background-subtraction)
   - 7.6 [Choosing the energy and Q grids](#76-choosing-the-energy-and-q-grids)
   - 7.7 [Self-shielding (self-absorption) correction](#77-self-shielding-self-absorption-correction)
   - 7.8 [Saving the results](#78-saving-the-results)
   - 7.9 [Memory and messages](#79-memory-and-messages)
8. [Complete parameter reference](#8-complete-parameter-reference)
9. [Ready-to-use recipes](#9-ready-to-use-recipes)
10. [Advanced: the object-oriented interface](#10-advanced-the-object-oriented-interface)
11. [Troubleshooting and FAQ](#11-troubleshooting-and-faq)

---

## 1. What does `reductionlib` do?

When you measure a sample on IN5, the raw files contain *neutron counts per
detector and per time-of-flight channel*. Those numbers are not yet physics:
they still contain the signal of the sample holder, the instrument background,
detector-efficiency differences, and so on.

`reductionlib` turns raw IN5 files into clean, normalised spectra that you can
analyse or fit. With **one function call** (`reduce(...)`) it:

- loads and adds up your runs,
- normalises them (to the monitor or to the counting time, and to vanadium),
- subtracts the empty container and the cadmium background,
- masks bad or unwanted detectors,
- optionally removes a flat background,
- optionally corrects for **self-shielding** (neutrons absorbed or scattered
  away by the sample itself),
- converts the data to energy transfer and momentum transfer,
- saves the results to files.

It can process **many samples in one go** (for example a temperature series).

> [!NOTE] 
> The library uses the official Mantid "DirectILL" algorithms under the hood. You
> never need to call those algorithms yourself.

---

## 2. Before you start

You need:

| Requirement | Why |
|---|---|
| A **Mantid** Python environment (Mantid Workbench, or a conda environment with `mantid`) | All the computations are done by Mantid. |
| The file `reductionlib.py` in a folder Python can see (e.g. the folder of your script) | So that `from reductionlib import reduce` works. |
| The raw IN5 data files (`.nxs`) in a folder Mantid can see | So that Mantid can find runs by their number. |
| *(Only if you use `flatBkgScaling`)* the helper module `helpfuncs.py`, also importable | Used to estimate the flat background (see §7.5). |

### Telling `Mantid` where your files are

Put these lines at the top of your script (adapt the paths):

```python
from mantid.simpleapi import config

# Where the raw data files are (you can add several folders)
config.appendDataSearchDir("/path/to/my/experiment/rawdata/")

# Where the result files will be written
config["defaultsave.directory"] = "/path/to/my/experiment/processed/"
```

> **Important.** Output files are written to Mantid's
> `defaultsave.directory`, **not** necessarily to the folder from which you run
> the script.

---

## 3. Quick start: your first reduction

The script below reduces one sample measured in a container, using a vanadium,
an empty-container and a cadmium measurement. It saves the result S(Q, ω) to a
file.

```python
from mantid.simpleapi import config
from reductionlib import reduce

config.appendDataSearchDir("/path/to/rawdata/")
config["defaultsave.directory"] = "/path/to/processed/"

reduce(
    sampleRuns="317129-317136",          # the sample: runs 317129 to 317136 added together
    OutputLabels="IN5-317129-317136",    # a name for the result (used for workspaces and files)
    Vanadium="307530-307532",            # vanadium, for normalisation
    emptyRuns="316994-316999",           # the empty container
    cadmiumRuns="316970-316975",         # the cadmium (instrument background)
    sampleTransmission=0.8,              # fraction of neutrons going through the sample (see §7.2)
    eBin="-5.0, 0.025, 2.75",            # energy grid: from -5 to 2.75 meV in steps of 0.025 meV
    SaveNexusSQW=True,                   # save S(Q, ω) to a file
)
```

What you get:

- In `Mantid`, a workspace **`IN5-317129-317136-sqw`** (S(Q, ω)) and a
  workspace **`IN5-317129-317136-stw`** (S(2θ, ω)).
- On disk, a file **`IN5-317129-317136-sqw.nxs`** in the save directory.

Run the script in `Mantid` Workbench (or with the `python` of your `Mantid`
environment). Messages in the console tell you what is happening.

---

## 4. Key ideas in plain words

| Term | What it means |
|---|---|
| **Run** | One measurement file, identified by a 6-digit number (e.g. `317129`). |
| **Label** (`OutputLabels`) | A name *you* choose for each sample. All workspaces and files of that sample start with it. |
| **Vanadium** | A reference sample that scatters neutrons equally in all directions. It is used to correct for the different efficiency of each detector, and to find broken detectors. |
| **Empty container (EC)** | A measurement of the empty sample holder. Its signal must be removed from the sample measurement. |
| **Cadmium (Cd)** | A measurement with a cadmium absorber at the sample position. It shows the background that does not come from the sample: electronic noise, room background, etc. |
| **Transmission (T)** | The fraction of neutrons that cross the sample without being stopped (between 0 and 1). For example, 0.8 means 80 % get through. It tells how much of the container signal is still seen when the sample is inside. |
| **Monitor** | A small detector before the sample that counts the incoming neutrons. Dividing by it makes runs of different length or flux comparable. |
| **Elastic peak (ELP)** | The strong peak of neutrons that did not change energy. Its position in time is used to set "zero energy transfer". |
| **Energy transfer (ω or E)** | The energy (in meV) the neutron gave to or received from the sample. |
| **Momentum transfer (Q)** | How much the neutron's direction and speed changed (in Å⁻¹). Related to distances in the sample. |
| **2θ** | The scattering angle: the angle between the incoming beam and the detector. |
| **S(Q, ω)** | The final result: scattered intensity as a function of Q and energy transfer. Saved as `<label>-sqw`. |
| **S(2θ, ω)** | Intermediate result: intensity as a function of angle and energy transfer. Saved as `<label>-stw`. |
| **Self-shielding / self-absorption** | The sample itself absorbs or deflects some neutrons before or after they scatter. The measured signal is therefore too low by a factor that depends on angle and energy. See §7.7. |
| **Workspace** | Mantid's name for a dataset held in memory. You can see them in the *Workspaces* panel of Mantid Workbench. |

---

## 5. What happens to your data, step by step

### When an empty container is given (`emptyRuns` set)

```bash
 raw sample runs ──► load, add, normalise to monitor/time         (<label>-raw)
                           │
 empty container ──────────┤  subtract the container
 cadmium ──────────────────┤  subtract the cadmium
                           ▼
                    mask angles / detectors / mask file
                           ▼
                    flat background (optional)
                           ▼
                    self-shielding correction (optional)
                           ▼
 vanadium ─────────► normalise, convert to energy and Q            (<label>-sqw, <label>-stw)
                           ▼
                    save files (optional), free memory (optional)
```

The container and cadmium subtraction is:

- **Default method:** `S = M − T × EC − (1 − T) × Cd`.
  M is the measured sample, EC the empty container, Cd the cadmium and T the
  transmission.
- **With a Paalman-Pings self-shielding method:** the transmission is replaced
  by a computed factor (see §7.7).

### When no empty container is given (`emptyRuns` not set)

The sample is loaded and normalised, then masked, and the flat background and
self-shielding steps are applied if requested. Finally it is converted and
saved. **No container and no cadmium subtraction is done in this case**, even
if `cadmiumRuns` is given.

### Reference measurements are loaded once

Vanadium and the ELP reference are loaded **only once** per call to `reduce`,
even if you reduce many samples. The cadmium is also loaded only once when you
give an `ELPReferenceRun`. Without one, each sample is its own elastic
reference and gets a slightly different time axis, so the cadmium is reloaded
for every sample, just like the empty container.

---

## 6. Telling the library which runs to use

### Run-number syntax

Run numbers are given as text (a Python string) and follow Mantid's syntax:

| You write | Meaning |
|---|---|
| `"317129"` | One run. |
| `"317129-317136"` | Runs 317129 to 317136 **added together** into one measurement. |
| `"317129+317131"` | Runs 317129 and 317131 added together. |

### One sample or many samples

- **One sample:** give `sampleRuns` and `OutputLabels` as single strings.
- **Several samples:** give **lists** of the same length. Each sample is
  reduced separately, with the label at the same position in the list.

```python
reduce(
    sampleRuns=["317129-317136", "317137-317144"],
    OutputLabels=["LiPS_300K", "LiPS_500K"],
    ...
)
```

### Rules for the other runs

| Parameter | How many? | Notes |
|---|---|---|
| `Vanadium` | **one** | If you give a list, only its first item is used (with a warning). |
| `cadmiumRuns` | **one** | Same rule. Used only when `emptyRuns` is given. |
| `ELPReferenceRun` | **one** | Same rule. |
| `emptyRuns` | **one per sample** | The list must have the same length as `sampleRuns`. The same container run may appear several times. |
| `sampleTransmission` | **one value, or one per sample** | A single value is used for all samples. |

Example: three samples, the same container for all, different transmissions:

```python
reduce(
    sampleRuns=["400001", "400002", "400003"],
    OutputLabels=["S_10K", "S_100K", "S_200K"],
    emptyRuns=["399990"] * 3,                 # same container, written 3 times
    sampleTransmission=[0.85, 0.85, 0.83],
    ...
)
```

---

## 7. Feature guide

### 7.1 Normalisation (vanadium, monitor or time)

| Parameter | Default | Effect |
|---|---|---|
| `Vanadium` | none | Vanadium run(s). The vanadium is used to correct detector efficiencies and to detect bad detectors, which are then masked automatically. **Strongly recommended.** |
| `NormaliseToTime` | `False` | `False`: divide by the **monitor** counts (standard). `True`: divide by the **counting time** instead (use it if the monitor was faulty). A warning is printed. |

```python
reduce(..., Vanadium="307530-307532")                       # standard
reduce(..., Vanadium="307530-307532", NormaliseToTime=True) # monitor problem
```

> The vanadium itself is **not** corrected for self-shielding.

### 7.2 Removing the container and the instrument background

| Parameter | Default | Effect |
|---|---|---|
| `emptyRuns` | none | Empty-container run(s), one per sample. Turns on container subtraction. |
| `cadmiumRuns` | none | Cadmium run (one). Used only together with `emptyRuns`. |
| `sampleTransmission` | none (**required** with `emptyRuns`) | Transmission T of the sample (0 to 1), one value or one per sample. |
| `EcShiftELP` | `False` | Shift the empty container by this **number of time channels** (an integer, positive or negative). Use it if the container's elastic peak is not at the same channel as the sample's. |

**How to choose the transmission.** T is the fraction of neutrons that cross
the sample. It can be measured, or estimated from the sample composition and
thickness. Typical values are 0.7–0.95.

> ⚠️ **`sampleTransmission` is required when you give `emptyRuns`.** If it is
> missing, the reduction stops at once with an error, before any data is
> loaded. The only exception is a Paalman-Pings self-shielding method (§7.7),
> which computes the container factor itself.
>
> `sampleTransmission=0.0` is accepted, but think twice: with T = 0 the
> container is *not* subtracted at all, and the full cadmium signal is
> subtracted instead.

```python
reduce(
    ...,
    emptyRuns="316994-316999",
    cadmiumRuns="316970-316975",
    sampleTransmission=0.8,
    EcShiftELP=2,          # optional: move the container data by 2 channels
)
```

If Mantid's container subtraction fails (for example because the sample and
container have different numbers of channels), the library prints a warning.
It then does a simple direct subtraction instead.

### 7.3 Elastic-peak reference (ELP)

To convert time of flight to energy, `Mantid` must know where the elastic peak
is for each detector.

| Parameter | Default | Effect |
|---|---|---|
| `ELPReferenceRun` | none | A run (often a vanadium or an elastic measurement) whose elastic-peak positions are used for **all** samples. Together with `emptyRuns`, the bad detectors it finds are also masked. |
| `ELPRef` | `False` | `True`: use an elastic-peak reference **already in `Mantid` memory** (workspace `ELP_Ref`), e.g. from a previous `reduce` call in the same session. Only used when `emptyRuns` is given. |

Without either option, each sample defines its own elastic-peak positions and
incident energy. The container and cadmium then use the sample's values.

```python
# Use run 317000 as the elastic reference for every sample
reduce(..., ELPReferenceRun="317000")
```

> [!NOTE]
> Use an ELP reference when your sample has a weak or unusual elastic peak, so
> that its own peak cannot be located reliably.

### 7.4 Masking detectors

Masked detectors are ignored in the results.

| Parameter | Default | Effect |
|---|---|---|
| `min2Theta` | `5.0` | Mask all detectors below this scattering angle (degrees). This removes the direct beam region. |
| `max2Theta` | `135.0` | Mask all detectors above this angle (degrees). |
| `MaskdetectorIDs` | none | A list of detector numbers to mask. |
| `MaskFile` | none | A `Mantid` mask file (XML), e.g. created with `Mantid's` *Instrument View*. |

Bad detectors found by the vanadium are also masked automatically. When
`emptyRuns` are used, so are those found by the ELP reference (§7.3).

```python
reduce(
    ...,
    min2Theta=8.0,
    max2Theta=120.0,
    MaskdetectorIDs=[1024, 1025, 1026],
    MaskFile="/path/to/my_mask.xml",
)
```

To create a mask file: open a raw workspace in `Mantid` Workbench, right-click it
and choose *Show Instrument*. Draw shapes in the *Draw* tab, then use *Apply and
Save → As Detector Mask to file*.

### 7.5 Flat-background subtraction

Some background is constant in time (for example cosmic or room background).
It appears as a flat "floor" under the spectra.

| Parameter | Default | Effect |
|---|---|---|
| `flatBkgScaling` | `0.0` (off) | When non-zero, a flat background is estimated and multiplied by this factor, then subtracted from every detector and channel. |

How the background is estimated: the library uses detectors between 30° and
110° in the horizontal plane, near the centre of the detector height. It smooths
their spectrum and takes its **minimum** as the flat level.

```python
reduce(..., flatBkgScaling=1.0)   # subtract the estimated flat background
reduce(..., flatBkgScaling=0.5)   # subtract only half of it
```

Notes:

- This feature needs the module `helpfuncs.py`, which is not part of
  `reductionlib`.
- The scaling value is written into the output file names (see §7.8).
- The same value is passed to `Mantid` when loading the vanadium and the ELP
  reference.

### 7.6 Choosing the energy and Q grids

| Parameter | Default | Effect |
|---|---|---|
| `eBin` | automatic | Energy grid, as `"start, step, end"` in meV. |
| `qBin` | automatic | Q grid, as `"start, step, end"` in Å⁻¹. |

```python
reduce(..., eBin="-5.0, 0.025, 2.75", qBin="0.2, 0.05, 2.5")
```

`Mantid`'s convention is *energy transfer = incident energy − final energy*.
**Positive** values are neutrons that **gave** energy to the sample. **Negative**
values are neutrons that **gained** energy from it. The positive side cannot go
beyond the incident energy: at 5 Å (3.27 meV), the example grid stops at
2.75 meV. Do not choose an energy step smaller than the instrument resolution
allows; the data would only get noisier.

`qBin` is optional at first reduciotn.

### 7.7 Self-shielding (self-absorption) correction

#### Why?

Neutrons can be absorbed or scattered by the sample on their way in and on
their way out. As a result, the measured intensity is **lower** than it should
be. The loss depends on:

- the sample's shape and size (geometry),
- the sample's composition (some elements, like boron, lithium-6, cadmium or
  gadolinium, absorb strongly),
- the scattering angle,
- the neutron energy.

The correction divides the data by an **attenuation factor A** (between 0 and 1) computed for each detector and each time channel. It is worth using when the sample absorbs or scatters a lot: for example, when the transmission is below about 0.9, or when you need absolute intensities.

#### Turning it on

You must describe the sample (and, if wanted, the container):

| Parameter | Default | Effect |
|---|---|---|
| `SelfShielding` | `False` | `True` turns the correction on. |
| `SampleGeometry` | none | Shape and size of the sample (a dictionary, see below). **Required.** |
| `SampleMaterial` | none | Composition and density of the sample (a dictionary). **Required.** |
| `ContainerGeometry` | none | Shape and size of the container walls. Optional (but see the Paalman-Pings rule below). |
| `ContainerMaterial` | none | Composition and density of the container. Must be given together with `ContainerGeometry`. |
| `SelfShieldingMethod` | `"DirectILL"` | Which calculation to use (see below). |

If you give a geometry or material but leave `SelfShielding=False`, a warning
reminds you that no correction will be done.

#### Describing the shape (`SampleGeometry`, `ContainerGeometry`)

All lengths are in **centimetres**. `Center` is the position of the centre
of the shape, normally `[0.0, 0.0, 0.0]`.

| Shape | Keys | Typical use |
|---|---|---|
| `"Cylinder"` | `Height`, `Radius`, `Center` | Powder or liquid filling a cylindrical can. |
| `"HollowCylinder"` | `Height`, `InnerRadius`, `OuterRadius`, `Center` | Annular sample (powder in a thin ring), **or** the wall of a cylindrical can. |
| `"FlatPlate"` | `Height`, `Width`, `Thick`, `Center`, `Angle` | Flat sample. `Angle` (degrees) is the rotation of the plate around the vertical axis. |
| `"HollowCylinderHolder"` *(container only)* | `Height`, `InnerRadius`, `InnerOuterRadius`, `OuterInnerRadius`, `OuterRadius`, `Center` | Annular can: an inner wall (from `InnerRadius` to `InnerOuterRadius`) and an outer wall (from `OuterInnerRadius` to `OuterRadius`). |
| `"FlatPlateHolder"` *(container only)* | `Height`, `Width`, `Thick`, `FrontThick`, `BackThick`, `Center`, `Angle` | Flat can: front and back walls around a sample of thickness `Thick`. |

The shapes of sample and container must fit together without overlapping. For
example, a cylindrical can wall starts where the sample ends.

#### Describing the material (`SampleMaterial`, `ContainerMaterial`)

| Key | Meaning | Example |
|---|---|---|
| `ChemicalFormula` | Elements separated by spaces (or dashes). A number after an element is the number of atoms. *Isotopes go in parentheses*. | `"V"`, `"H2 O"`, `"Li2 S"`, `"(Li7)2 S"` |
| `SampleMassDensity` | Density in g/cm³ (the "normal" density of the material, or of the powder as packed in the can). | `1.66` |
| `SampleNumberDensity` | *Alternative to mass density:* number of atoms per Å³. | `0.0722` (vanadium) |

Give **either** `SampleMassDensity` **or** `SampleNumberDensity`. The keys
keep these names (starting with `Sample…`) also inside `ContainerMaterial`.

> 💡 For a powder, use the **packing density** (mass of powder divided by the
> volume it fills), not the density of the bulk crystal.

Common container material — aluminium:
`{"ChemicalFormula": "Al", "SampleNumberDensity": 0.0602}`.

#### Example shapes

```python
# 1. Powder filling a cylindrical aluminium can (radius 0.5 cm, wall 0.05 cm)
SampleGeometry    = {"Shape": "Cylinder", "Height": 4.0, "Radius": 0.5,
                     "Center": [0.0, 0.0, 0.0]}
ContainerGeometry = {"Shape": "HollowCylinder", "Height": 4.0,
                     "InnerRadius": 0.5, "OuterRadius": 0.55,
                     "Center": [0.0, 0.0, 0.0]}

# 2. Annular sample (1 mm thick ring) in an annular can
SampleGeometry    = {"Shape": "HollowCylinder", "Height": 4.0,
                     "InnerRadius": 0.6, "OuterRadius": 0.7,
                     "Center": [0.0, 0.0, 0.0]}
ContainerGeometry = {"Shape": "HollowCylinderHolder", "Height": 4.0,
                     "InnerRadius": 0.55, "InnerOuterRadius": 0.6,
                     "OuterInnerRadius": 0.7, "OuterRadius": 0.75,
                     "Center": [0.0, 0.0, 0.0]}

# 3. Flat plate, 1 mm thick, turned by 45 degrees, in a flat can
SampleGeometry    = {"Shape": "FlatPlate", "Height": 4.0, "Width": 3.0,
                     "Thick": 0.1, "Center": [0.0, 0.0, 0.0], "Angle": 45}
ContainerGeometry = {"Shape": "FlatPlateHolder", "Height": 4.0, "Width": 3.0,
                     "Thick": 0.1, "FrontThick": 0.05, "BackThick": 0.05,
                     "Center": [0.0, 0.0, 0.0], "Angle": 45}
```

#### Different samples in one batch

Each of the four dictionaries can be either **one dictionary** (used for all
samples) or a **list of dictionaries**, one per sample:

```python
SampleMaterial=[
    {"ChemicalFormula": "Li2 S", "SampleMassDensity": 1.0},   # first sample
    {"ChemicalFormula": "Li2 S", "SampleMassDensity": 1.2},   # second sample
]
```

#### Choosing the method (`SelfShieldingMethod`)

| Method | What it does | Container handling | When to use it |
|---|---|---|---|
| `"DirectILL"` *(default)* | Simulates one attenuation factor for the sample (Monte Carlo, the calculation of Mantid's `DirectILLSelfShielding`, made much faster; see "How long does it take?" below). | Container subtracted with your `sampleTransmission`: `S = (M − T·EC − (1−T)·Cd) / A` | Simple, standard ILL workflow. You know the transmission. |
| `"PaalmanPingsMonteCarlo"` | Simulates the four Paalman-Pings factors (same calculation as Mantid's `PaalmanPingsMonteCarloAbsorption`, see the note below). | Container scaled by a **computed** factor instead of T: `S = ((M − Cd) − A_c,sc/A_c,c · (EC − Cd)) / A_s,sc` | Most complete correction. **Recommended** for strongly absorbing samples and for inelastic data. |
| `"PaalmanPingsNumerical"` | Same four factors, by numerical integration (Mantid `PaalmanPingsAbsorptionCorrection`). | Same as above. | Quick check, or data close to the elastic line. **Approximate for large energy transfers** (it assumes the neutron keeps its energy). |

**What are the four Paalman-Pings factors?** Each is the fraction of neutrons
surviving absorption, for a given combination of where they scatter and what
absorbs them:

| Factor | Scattered in… | Attenuated by… |
|---|---|---|
| A_s,s | sample | sample |
| A_s,sc | sample | sample and container |
| A_c,sc | container | sample and container |
| A_c,c | container | container (empty can) |

The ratio A_c,sc / A_c,c says how much of the empty-container signal is still
seen when the sample is inside. It replaces your guessed transmission with a
computed value.

> ⚠️ **Paalman-Pings rule.** With `"PaalmanPingsMonteCarlo"` or
> `"PaalmanPingsNumerical"`:
> - if you give `emptyRuns`, you **must** give `ContainerGeometry` and
>   `ContainerMaterial`;
> - if you do not give `emptyRuns`, you **must not** give them.
>
> In these modes, `sampleTransmission` is **ignored**.

#### Tuning the calculation

| Parameter | Default | Used by | Effect |
|---|---|---|---|
| `SimulationInstrument` | `"Sparse Instrument"` | both Monte Carlo methods | `"Sparse Instrument"`: compute on a coarse grid of detectors and interpolate (much faster). `"Full Instrument"`: compute for every detector (slow). |
| `SparseInstrumentRows` | `5` | both Monte Carlo methods | Rows of the coarse detector grid. |
| `SparseInstrumentColumns` | `20` | both Monte Carlo methods | Columns of the coarse detector grid. |
| `EventsPerPoint` | `300` | both Monte Carlo methods | Simulated neutrons per point. More gives less noise but is slower. |
| `BeamHeight`, `BeamWidth` | automatic | `"PaalmanPingsMonteCarlo"` | Beam size in cm. By default twice the size of the outermost shape (container if given), so the sample is fully illuminated. Required if the shape has no `Height` or no `Width`/`Radius`/`OuterRadius`. |
| `ElementSize` | `1.0` | `"PaalmanPingsNumerical"` | Size (mm) of the small cubes the sample is cut into. Smaller is more precise but slower. Keep it smaller than the sample thickness. |
| `NumberOfWavelengthPoints` | all | `"PaalmanPingsNumerical"` | Compute at fewer wavelengths and interpolate (faster). |

#### How long does it take? (warning and progress bar)

With the default settings, the `"DirectILL"` method takes a few seconds per
sample. As a guide, a full IN5 sample (98 304 spectra × 1024 channels,
300 events per point, sparse instrument) took 7 s on an 8-core computer. The
time grows with `EventsPerPoint`, with the number of factors (the
`"PaalmanPingsMonteCarlo"` method runs four simulations when a container is
given) and, above all, with `"Full Instrument"`, which can take hours. Test
your settings on one sample first.

> **Why not Mantid's `DirectILLSelfShielding`?** That algorithm forces a
> spline interpolation from the simulated detectors to all the others. In
> Mantid 6.16 its cost grows with the square of the number of time channels:
> about 5 hours per IN5 sample with 1024 channels. The library runs the same
> steps itself (`ConvertUnits` → `MonteCarloAbsorption` → `ConvertUnits`, same
> seed) with linear interpolation. The factor is the same: the difference is
> below 0.004 %, about 1000 times smaller than the Monte Carlo noise.

Before each calculation, the library prints a warning that says what will be
computed and on how much data:

```text
WARNING: the DirectILL self-shielding correction runs a Monte Carlo simulation (300 events per point, Sparse Instrument 5 x 20) on 98304 spectra x 1024 channels. It can take a long time (from seconds to hours per sample, depending on the settings); do not stop or close Mantid meanwhile.
Expected duration: not known yet (it is measured on this sample and used to estimate the next ones).
```

A progress bar then follows the calculation:

- **In Mantid Workbench**, a small window called *IN5 reduction: Self-shielding*
  opens above the main window. It shows the step running (for example
  *Monte Carlo simulation of A_s,sc*), the elapsed time and, when known, the
  time left. It closes by itself at the end. Its start and its end are also
  written in the *Messages* window.
- **In a terminal**, a text bar is redrawn in place every second:

  ```text
  Self-shielding [#########.....................]  31% | step 3/6: Monte Carlo simulation of A_s,sc | 4 min 10 s, about 9 min left
  ```

- **In a log file** (output redirected), the same line is written every minute.

Mantid's simulation algorithms do not say how far they have got. The library
therefore times each step, and the bar moves step by step:

- **First sample:** the duration is not known yet. The window shows a moving
  "busy" bar and the elapsed time.
- **Next samples:** the durations measured on the first one, with the same data
  size and settings, give the percentage and the time left. The warning then
  says *Expected duration: about …*.

These timings are kept until Mantid is closed, so a second reduction set
with the same settings is estimated from the start.

#### Complete example

```python
reduce(
    sampleRuns="317129-317136",
    OutputLabels="LiPS_500K_abs",
    Vanadium="307530-307532",
    emptyRuns="316994-316999",
    cadmiumRuns="316970-316975",
    eBin="-5.0, 0.025, 2.75",
    SaveNexusSQW=True,
    # --- self-shielding ---
    SelfShielding=True,
    SelfShieldingMethod="PaalmanPingsMonteCarlo",
    SampleGeometry={"Shape": "Cylinder", "Height": 4.0, "Radius": 0.5,
                    "Center": [0.0, 0.0, 0.0]},
    SampleMaterial={"ChemicalFormula": "Li2 S", "SampleMassDensity": 1.0},
    ContainerGeometry={"Shape": "HollowCylinder", "Height": 4.0,
                       "InnerRadius": 0.5, "OuterRadius": 0.55,
                       "Center": [0.0, 0.0, 0.0]},
    ContainerMaterial={"ChemicalFormula": "Al", "SampleNumberDensity": 0.0602},
)
```

#### What is *not* corrected

- The **vanadium** is not corrected for its own self-shielding.
- **Multiple scattering** (neutrons scattering twice or more) is not corrected.

#### Extra workspaces created

| Workspace | Content |
|---|---|
| `<label>-self-shielding` | Attenuation factors (`"DirectILL"` method). |
| `<label>-ssc` | Sample after the `"DirectILL"` correction. |
| `PaalmanPings` (group) with `PaalmanPings_ass`, `_assc`, `_acsc`, `_acc` | Paalman-Pings factors. **Overwritten for each sample**, so only the last sample's factors remain (deleted with `FreeMemory=True`). |
| `<label>-ppc` | Sample after the Paalman-Pings correction. |
| `<label>-Cd`, `<label>-EC-Cd` | Sample and container minus cadmium (Paalman-Pings with cadmium). |

> **Note — why the library does not call two Mantid algorithms directly.**
> In Mantid 6.16, `PaalmanPingsMonteCarloAbsorption` and
> `ApplyPaalmanPingsCorrection` keep memory after every call that can never be
> recovered, not even by deleting all workspaces: about 13 GB per IN5 sample
> (the factors are four workspaces the size of the data). After a few samples,
> Mantid used tens of GB. The library therefore runs the same steps itself
> (`MonteCarloAbsorption` for each factor, then `Divide`, `Multiply`,
> `Minus`). The results are **identical** (checked to the last digit,
> including masked detectors), and no memory is lost.

### 7.8 Saving the results

| Parameter | Default | Saves |
|---|---|---|
| `SaveNexusSQW` | `False` | S(Q, ω) as a NeXus file (`.nxs`). |
| `SaveNexusSTW` | `False` | S(2θ, ω) as a NeXus file. |
| `NbGroups` | none | With `SaveNexusSTW`: first group the angles into this number of equal-width 2θ groups, then save (fewer, less noisy spectra). |
| `SaveNXSpe` | `False` | S(2θ, ω) in NXSPE format, read by sub-programs such as `mslice` or  Horace under `matlab`. |
| `ELPCorrection` | `False` | Before writing the NXSPE file, move each spectrum so that its elastic peak sits exactly at zero energy. This changes the `<label>-stw` workspace in memory. To be used cautiously. |

Files are written to `Mantid`'s `defaultsave.directory` (see §2). An existing
file with the same name is **replaced**.

**File names** (`<label>` is your label; `<s>` is `flatBkgScaling` written with
`p` instead of the decimal point, e.g. `0p50`; `<N>` is `NbGroups`):

| Output | No flat background | With flat background, **with** container | With flat background, **without** container |
|---|---|---|---|
| S(Q, ω) | `<label>-sqw.nxs` | `<label>-fBG<s>-sqw.nxs` | `<label>-fBS=<s>-sqw.nxs` |
| S(2θ, ω) | `<label>-stw.nxs` | `<label>-fBS=<s>-stw.nxs` | `<label>-fBS=<s>-stw.nxs` |
| S(2θ, ω) grouped | `<label>-<N>-groups-stw.nxs` | `<label>-<N>-groups-stw.nxs` | `<label>-fBS=<s>-<N>-groups-stw.nxs` |
| NXSPE | `<label>-stw.nxspe` | `<label>-stw.nxspe` | `<label>-fBS=<s>-stw.nxspe` |

```python
reduce(
    ...,
    SaveNexusSQW=True,
    SaveNexusSTW=True, NbGroups=20,
    SaveNXSpe=True, ELPCorrection=True,
)
```

> 💡 Choose **labels that describe the measurement** (sample, temperature,
> wavelength, corrections). The file names are built from them, e.g.
> `"LiPS_5A_500K_EC0p8_Cd"`.

### 7.9 Memory and messages

| Parameter | Default | Effect |
|---|---|---|
| `FreeMemory` | `False` | `True`: after each sample is saved, delete all its workspaces (every workspace whose name contains the label), the Paalman-Pings factors and Mantid's temporary workspaces. At the end of the batch, also delete the shared references (vanadium, empty container, cadmium, ELP, diagnostics; `reduce` reloads them at every call anyway). The freed memory is then given back to the system. Useful for long series, but you can no longer inspect the results in Mantid, so **combine it with the `Save…` options**. |
| `LogLevel` | `3` | How talkative Mantid is: `3` errors only, `4` warnings, `5` notices, `6` information, `7` debug. The library's own messages are always printed. |

#### Why the memory monitor still shows memory in use

One IN5 workspace takes about **2.3 GB** (98 304 detectors × 1024
time channels). A reduction with an empty container, cadmium and self-shielding
keeps several of them at once (5 to 10), so 10–30 GB in use during a reduction
is normal.

Deleting a workspace is not enough to recover its memory:

- the Workbench window holds the deleted workspaces until it has processed all its
  messages, which takes time when it is busy or displayed on a remote desktop;
- Mantid keeps its last finished algorithms, with their output workspaces;
- some algorithms leave hidden workspaces (`__…`), which are not listed by default;
- the memory manager (oneTBB in the Workbench of Mantid 6.16, jemalloc in older
  versions) keeps the freed memory for later use. The system monitor then still shows
  it as used, although Mantid can reuse it.

`FreeMemory=True` takes care of all of them after each sample. Between two samples,
oneTBB still keeps part of the memory for the next one; it is given back at the end of
the batch. If the memory is not recovered, a warning is printed once; the results are
not affected. Running the script in a terminal (`python script.py`) instead of
Workbench uses the least memory.

To check a machine, run `docs/mantid-bug-report/workbench_memory_check.py`.

You can also release the memory yourself between two reduction sets, for example
after deleting workspaces by hand:

```python
from mantid.simpleapi import mtd
from reductionlib import release_unused_memory

mtd.clear()               # delete every workspace (including hidden ones)
release_unused_memory()   # give the freed memory back to the system
```

Measured on example C (strongly absorbing sample, full Paalman-Pings
correction), three times in a row in the same Mantid session:

| | Before version 2026.12.02 | Now |
|---|---|---|
| Memory at the end of each run (`FreeMemory=True`) | 34 GB, then 50 GB, … | **1 GB** |
| Memory lost for good after each run | 15 GB | **none** |

---

## 8. Complete parameter reference

All parameters are optional keyword arguments of `reduce(...)`. In practice
you always need `sampleRuns` and `OutputLabels`.

| Parameter | Type | Default | Section | Short description |
|---|---|---|---|---|
| `sampleRuns` | str or list | — | §6 | Sample run(s); one entry per sample and/or condition. |
| `OutputLabels` | str or list | — | §6 | Name of each sample's results; same length as `sampleRuns`. |
| `Vanadium` | str | none | §7.1 | Vanadium run for normalisation and bad-detector detection. |
| `NormaliseToTime` | bool | `False` | §7.1 | Normalise to time instead of monitor. |
| `emptyRuns` | str or list | none | §7.2 | Empty-container run(s), one per sample. |
| `cadmiumRuns` | str | none | §7.2 | Cadmium run (used only with `emptyRuns`). |
| `sampleTransmission` | float or list | none | §7.2 | Sample transmission T. **Required with `emptyRuns`** (except Paalman-Pings). |
| `EcShiftELP` | int | `False` | §7.2 | Shift the container by this many time channels. |
| `ELPReferenceRun` | str | none | §7.3 | Run used as elastic-peak reference for all samples. |
| `ELPRef` | bool | `False` | §7.3 | Re-use the `ELP_Ref` workspace already in memory. |
| `min2Theta` | float | `5.0` | §7.4 | Mask below this angle (degrees). |
| `max2Theta` | float | `135.0` | §7.4 | Mask above this angle (degrees). |
| `MaskdetectorIDs` | list of int | none | §7.4 | Detector numbers to mask. |
| `MaskFile` | str | none | §7.4 | Mantid XML mask file. |
| `flatBkgScaling` | float | `0.0` | §7.5 | Flat-background scale factor (0 = off). |
| `eBin` | str | automatic | §7.6 | Energy grid `"start, step, end"` (meV). |
| `qBin` | str | automatic | §7.6 | Q grid `"start, step, end"` (Å⁻¹). |
| `SelfShielding` | bool | `False` | §7.7 | Turn on the self-shielding correction. |
| `SelfShieldingMethod` | str | `"DirectILL"` | §7.7 | `"DirectILL"`, `"PaalmanPingsMonteCarlo"` or `"PaalmanPingsNumerical"`. |
| `SampleGeometry` | dict or list | none | §7.7 | Sample shape. |
| `SampleMaterial` | dict or list | none | §7.7 | Sample composition and density. |
| `ContainerGeometry` | dict or list | none | §7.7 | Container shape. |
| `ContainerMaterial` | dict or list | none | §7.7 | Container composition and density. |
| `SimulationInstrument` | str | `"Sparse Instrument"` | §7.7 | `"Sparse Instrument"` or `"Full Instrument"`. |
| `SparseInstrumentRows` | int | `5` | §7.7 | Rows of the sparse detector grid. |
| `SparseInstrumentColumns` | int | `20` | §7.7 | Columns of the sparse detector grid. |
| `EventsPerPoint` | int | `300` | §7.7 | Monte Carlo neutrons per point. |
| `BeamHeight` | float | automatic | §7.7 | Beam height (cm), Paalman-Pings Monte Carlo. |
| `BeamWidth` | float | automatic | §7.7 | Beam width (cm), Paalman-Pings Monte Carlo. |
| `ElementSize` | float | `1.0` | §7.7 | Integration cube size (mm), numerical Paalman-Pings. |
| `NumberOfWavelengthPoints` | int | all | §7.7 | Wavelength points, numerical Paalman-Pings. |
| `SaveNexusSQW` | bool | `False` | §7.8 | Save S(Q, ω). |
| `SaveNexusSTW` | bool | `False` | §7.8 | Save S(2θ, ω). |
| `NbGroups` | int | none | §7.8 | Number of 2θ groups for the S(2θ, ω) file. |
| `SaveNXSpe` | bool | `False` | §7.8 | Save S(2θ, ω) as NXSPE. |
| `ELPCorrection` | bool | `False` | §7.8 | Align elastic peaks to zero energy before saving NXSPE. |
| `FreeMemory` | bool | `False` | §7.9 | Delete workspaces after each sample and the references at the end, then give the memory back to the system. |
| `LogLevel` | int | `3` | §7.9 | Mantid message level. |

---

## 9. Ready-to-use recipes

> [!TIP]
>
> See also the full examples in the subdirectory `.../tests/`.
>

### Recipe A — Sample without container (no empty-can subtraction)

```python
from mantid.simpleapi import config
from reductionlib import reduce

config.appendDataSearchDir("/path/to/rawdata/")
config["defaultsave.directory"] = "/path/to/processed/"

reduce(
    sampleRuns="317129-317136",
    OutputLabels="Sample_noEC",
    Vanadium="307530-307532",
    eBin="-5.0, 0.025, 2.75",
    SaveNexusSQW=True,
    SaveNXSpe=True,
)
```

### Recipe B — Temperature series, same container

```python
from mantid.simpleapi import config
from reductionlib import reduce

config.appendDataSearchDir("/path/to/rawdata/")
config["defaultsave.directory"] = "/path/to/processed/"

temperatures = [100, 200, 300, 400, 500]
samples      = ["400101-400104", "400105-400108", "400109-400112",
                "400113-400116", "400117-400120"]
labels       = [f"LiPS_5A_{T}K" for T in temperatures]

reduce(
    sampleRuns=samples,
    OutputLabels=labels,
    Vanadium="307530-307532",
    emptyRuns=["316994-316999"] * len(samples),   # one container for all
    cadmiumRuns="316970-316975",
    sampleTransmission=0.8,                       # same T for all
    eBin="-5.0, 0.025, 2.75",
    qBin="0.2, 0.05, 2.5",
    SaveNexusSQW=True,
    SaveNexusSTW=True, NbGroups=20,
    FreeMemory=True,                              # keep memory low
)
```

### Recipe C — Strongly absorbing sample with full Paalman-Pings correction

```python
from mantid.simpleapi import config
from reductionlib import reduce

config.appendDataSearchDir("/path/to/rawdata/")
config["defaultsave.directory"] = "/path/to/processed/"

reduce(
    sampleRuns="317129-317136",
    OutputLabels="LiPS_500K_PP",
    Vanadium="307530-307532",
    emptyRuns="316994-316999",
    cadmiumRuns="316970-316975",
    eBin="-5.0, 0.025, 2.75",
    SaveNexusSQW=True,
    SelfShielding=True,
    SelfShieldingMethod="PaalmanPingsMonteCarlo",
    SampleGeometry={"Shape": "HollowCylinder", "Height": 4.0,
                    "InnerRadius": 0.6, "OuterRadius": 0.7,
                    "Center": [0.0, 0.0, 0.0]},
    SampleMaterial={"ChemicalFormula": "Li2 S", "SampleMassDensity": 1.0},
    ContainerGeometry={"Shape": "HollowCylinderHolder", "Height": 4.0,
                       "InnerRadius": 0.55, "InnerOuterRadius": 0.6,
                       "OuterInnerRadius": 0.7, "OuterRadius": 0.75,
                       "Center": [0.0, 0.0, 0.0]},
    ContainerMaterial={"ChemicalFormula": "Al", "SampleNumberDensity": 0.0602},
    EventsPerPoint=500,
)
```

### Recipe D — Comparing with and without self-shielding

Run the same reduction twice with different labels, then compare the two
`-sqw` workspaces in Mantid (e.g. *Plot Spectrum* or *Show Slice Viewer*):

```python
common = dict(
    sampleRuns="317129-317136", Vanadium="307530-307532",
    emptyRuns="316994-316999", cadmiumRuns="316970-316975",
    sampleTransmission=0.8, eBin="-5.0, 0.025, 2.75",
)
reduce(OutputLabels="test_noSS", **common)
reduce(OutputLabels="test_SS", SelfShielding=True,
       SampleGeometry={"Shape": "Cylinder", "Height": 4.0, "Radius": 0.5,
                       "Center": [0.0, 0.0, 0.0]},
       SampleMaterial={"ChemicalFormula": "Li2 S", "SampleMassDensity": 1.0},
       **common)
```

### Recipe E — Using an elastic reference and a mask file

```python
reduce(
    sampleRuns=["317200", "317201"],
    OutputLabels=["S1", "S2"],
    Vanadium="307530-307532",
    ELPReferenceRun="307530",          # vanadium also used as elastic reference
    emptyRuns=["316994", "316994"],
    sampleTransmission=0.9,
    MaskFile="/path/to/IN5_mask.xml",
    min2Theta=10.0,
    SaveNexusSQW=True,
)
```

---

## 10. Advanced: the object-oriented interface

`reduce(...)` is a shortcut. The same work can be done in two steps, which is
handy when you want to build the settings programmatically or re-use them:

```python
from reductionlib import ReductionOptions, IN5Reducer

options = ReductionOptions(
    sampleRuns="317129-317136",
    OutputLabels="IN5-317129-317136",
    Vanadium="307530-307532",
    emptyRuns="316994-316999",
    cadmiumRuns="316970-316975",
    sampleTransmission=0.8,
    eBin="-5.0, 0.025, 2.75",
    SaveNexusSQW=True,
)

reducer = IN5Reducer(options)
reducer.run()
```

`ReductionOptions` accepts exactly the same parameter names as `reduce`
(section 8). You can change a setting and run again:

```python
from dataclasses import replace

reducer = IN5Reducer(replace(options, OutputLabels="IN5-T09", sampleTransmission=0.9))
reducer.run()
```

---

## 11. Troubleshooting and FAQ

### Error messages from the library

| Message | Cause | What to do |
|---|---|---|
| `The number of sample labels and runs does not match.` | `sampleRuns` and `OutputLabels` have different lengths. | Give one label per sample. |
| `The number of sample runs and empty runs does not match.` | `emptyRuns` has a different length than `sampleRuns`. | Repeat the container run, e.g. `["316994"] * 3`. |
| `emptyRuns requires sampleTransmission: …` | Empty-container runs given without a transmission (or a list containing `None`). | Add `sampleTransmission=0.8` (your value), one value or one per sample. |
| `The number of sample runs and transmission values does not match.` | Several transmissions given, but not one per sample. | Give one value, or one per sample. |
| `SelfShielding requires both SampleGeometry and SampleMaterial.` | Correction turned on without describing the sample. | Add both dictionaries (§7.7). |
| `ContainerGeometry and ContainerMaterial must be given together.` | Only one of them given. | Give both, or neither. |
| `Paalman-Pings corrections need ContainerGeometry and ContainerMaterial exactly when emptyRuns are given.` | Paalman-Pings rule broken (§7.7). | Add the container description when using `emptyRuns`, or remove it when not. |
| `Unknown SelfShieldingMethod ...` | Misspelled method name. | Use `"DirectILL"`, `"PaalmanPingsMonteCarlo"` or `"PaalmanPingsNumerical"` (case matters). |
| `The number of Geometry entries (…) and sample runs (…) does not match.` | A list of shapes or materials with the wrong length. | Give one dictionary for all, or one per sample. |
| `Cannot derive the beam size from the geometry; set BeamHeight and BeamWidth (cm).` | Unusual shape for Paalman-Pings Monte Carlo. | Set `BeamHeight` and `BeamWidth`. |
| `WARNING: … should not be a list; using its first item.` | A list given for `Vanadium`, `cadmiumRuns` or `ELPReferenceRun`. | Give a single run string (use `"a-b"` to add runs). |
| `WARNING: Mantid self-shielding subtraction failed. Applying direct container subtraction instead.` | Mantid could not subtract the container (e.g. different binning). | Usually harmless; check that sample and container were measured with the same settings. |
| `ERROR: Cannot write the file …` | The NXSPE file could not be written. | Check the save directory exists and is writable. |

### Frequently asked questions

**Mantid says it cannot find my run.**
The data folder is not in Mantid's search path. Add
`config.appendDataSearchDir("/path/to/rawdata/")` before calling `reduce`.

**My files are not where I expected.**
They are in `config["defaultsave.directory"]`. Print it with
`print(config["defaultsave.directory"])`.

**The container does not seem to be subtracted.**
Check that `sampleTransmission` is not `0.0`: T = 0 means "no container
subtraction". Set the real value (e.g. `0.8`).

**I gave `cadmiumRuns` but nothing changed.**
Cadmium is only used together with `emptyRuns`.

**The self-shielding correction is very slow.**
Use `SimulationInstrument="Sparse Instrument"` (the default): `"Full Instrument"`
simulates every one of the 98 304 detectors. Lower `EventsPerPoint` for quick
checks. You can also try `"PaalmanPingsNumerical"` with a larger
`ElementSize` and fewer `NumberOfWavelengthPoints`. Test on one sample first.

**Which self-shielding method should I use?**
- Your transmission is known and the sample absorbs weakly: `"DirectILL"`.
- Strong absorber, or you need reliable intensities over a wide energy range:
  `"PaalmanPingsMonteCarlo"`.
- Quick estimate, or quasi-elastic data close to zero energy transfer:
  `"PaalmanPingsNumerical"`.

**Mantid Workbench uses a lot of memory after a reduction, although few workspaces are left.**
See §7.9: use `FreeMemory=True`, or `mtd.clear()` followed by
`release_unused_memory()`. Versions before 2026.12.02 also lost about 13 GB for
good at every Paalman-Pings Monte Carlo correction; only restarting Mantid
recovered it.

**After `FreeMemory=True` my results are gone from Mantid.**
That is expected: workspaces are deleted after saving. Use the `Save…` options
to keep the results on disk, or turn `FreeMemory` off.

**Flat-background subtraction fails with `No module named 'helpfuncs'`.**
`flatBkgScaling` needs the separate `helpfuncs.py` module. Put it next to your
script, or set `flatBkgScaling=0.0`.

---

<sub>This version was written with the help of Claude Opus 5.5 (Anthropic), an AI assistant.</sub>
