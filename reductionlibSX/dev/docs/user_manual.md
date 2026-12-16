# `reductionlibSX` — User Manual

*Single-crystal data reduction for the IN5 time-of-flight spectrometer (ILL), running inside Mantid.*
*Development version 2026.12.16-dev.*

---

## Contents

1. [What does `reductionlibSX` do?](#1-what-does-reductionlibsx-do)
2. [Before you start](#2-before-you-start)
3. [Quick start: your first rotation scan](#3-quick-start-your-first-rotation-scan)
4. [Key ideas in plain words](#4-key-ideas-in-plain-words)
5. [What happens to your data, step by step](#5-what-happens-to-your-data-step-by-step)
6. [Telling the library which runs to use](#6-telling-the-library-which-runs-to-use)
7. [Feature guide](#7-feature-guide)
   - 7.1 [The rotation angle Psi and the offset](#71-the-rotation-angle-psi-and-the-offset)
   - 7.2 [Vanadium and elastic-peak reference](#72-vanadium-and-elastic-peak-reference)
   - 7.3 [Removing the empty container](#73-removing-the-empty-container)
   - 7.4 [Masking detectors](#74-masking-detectors)
   - 7.5 [Choosing the energy grid](#75-choosing-the-energy-grid)
   - 7.6 [Grouping pixels](#76-grouping-pixels)
   - 7.7 [Saving the results](#77-saving-the-results)
   - 7.8 [Memory and messages](#78-memory-and-messages)
8. [Automatic reduction during the measurement](#8-automatic-reduction-during-the-measurement)
   - 8.1 [Turning it on](#81-turning-it-on)
   - 8.2 [Which runs are reduced, and when](#82-which-runs-are-reduced-and-when)
   - 8.3 [Measurement conditions: when it stops by itself](#83-measurement-conditions-when-it-stops-by-itself)
   - 8.4 [Following and stopping it](#84-following-and-stopping-it)
   - 8.5 [Working in Mantid while it runs](#85-working-in-mantid-while-it-runs)
   - 8.6 [The former watch mode](#86-the-former-watch-mode)
9. [Complete parameter reference](#9-complete-parameter-reference)
10. [Ready-to-use recipes](#10-ready-to-use-recipes)
11. [Advanced: the object-oriented interface](#11-advanced-the-object-oriented-interface)
12. [Troubleshooting and FAQ](#12-troubleshooting-and-faq)

---

## 1. What does `reductionlibSX` do?

In a single-crystal experiment on IN5, the crystal is turned step by step
around a vertical axis, and one run is measured at each angle: this is a
**rotation scan**. Each raw file contains *neutron counts per detector and per
time-of-flight channel*, at one crystal angle.

`reductionlibSX` turns every run of a rotation scan into one normalised file in
the **NXSPE** format. The file records the crystal angle, so that **Horace**
(or MSlice) can put all the runs together into a four-dimensional S(**Q**, ω)
data set.

With **one function call** (`reduceSX(...)`) it:

- loads each run on a common elastic-peak reference,
- optionally subtracts the empty sample holder,
- masks bad or unwanted detectors,
- normalises by the vanadium,
- converts time of flight to energy transfer, on one energy grid for all runs,
- optionally groups neighbouring pixels to make the files smaller,
- saves one NXSPE file per run, with the crystal angle `Psi`.

New in this development version, it can also **follow the experiment**. With
`automaticReduction=True`, it reduces each new run as soon as it is complete.
It stops by itself when the measurement conditions change: wavelength,
acquisition mode, temperature, magnetic field or pressure.

The library uses Mantid's official "DirectILL" algorithms. You never need to
call those algorithms yourself.

---

## 2. Before you start

You need:

| Requirement | Why |
|---|---|
| A **Mantid** Python environment (Mantid Workbench, or a conda environment with `mantid`) | All the computations are done by Mantid. |
| The folder containing `reductionlibSX.py` in Python's path | So that `from reductionlibSX import reduceSX` works. |
| The raw IN5 data files (`.nxs`) in a folder Mantid can see | So that Mantid can find runs by their number. |
| *(Automatic reduction only)* the `h5py` package | To read the measurement conditions of the new files. It comes with Mantid. |

### Telling Python and Mantid where things are

Put these lines at the top of your script (adapt the paths):

```python
import sys
sys.path.append("/path/to/reductionlibSX/dev/")

from mantid.simpleapi import config
from reductionlibSX import reduceSX

# Where the raw data files are (you can add several folders)
config.appendDataSearchDir("/path/to/my/experiment/rawdata/")
# The vanadium is often in another cycle's folder
config.appendDataSearchDir("/net4/serdon/illdata/262/in5/internalUse/rawdata/")

# Where the result files will be written
config["defaultsave.directory"] = "/path/to/my/experiment/processed/spe/"
```

> **Important.** Output files are written to Mantid's
> `defaultsave.directory`, **not** necessarily to the folder from which you run
> the script. Never write results into the `rawdata` folder.

---

## 3. Quick start: your first rotation scan

The script below reduces 25 runs of a rotation scan (runs 318612 to 318636). Each run becomes one NXSPE
file.

```python
import sys
sys.path.append("/path/to/reductionlibSX/dev/")
from mantid.simpleapi import config
from reductionlibSX import reduceSX

config.appendDataSearchDir("/path/to/exp/rawdata/")
config.appendDataSearchDir("/net4/serdon/illdata/262/in5/internalUse/rawdata/")
config["defaultsave.directory"] = "/path/to/exp/processed/spe/"

files = reduceSX(
    Vanadium="307530-307532",                  # vanadium, for normalisation
    ELPReferenceRun="318435-318437",           # elastic-peak reference (see §7.2)
    sampleRuns=[str(run) for run in range(318612, 318637)],   # the scan: 25 runs
    Offset=368.3,                              # rotation-table offset, in degrees (§7.1)
    eBins=[-1.0, 0.0125, 2.46],                # energy grid: -1 to 2.46 meV, steps of 0.0125 meV
)
```

What you get:

- On disk, the files **`sqw_318612.nxspe`** to **`sqw_318636.nxspe`** in the
  save directory.
- In Python, `files` is the list of their full paths.
- In Mantid, nothing: the intermediate workspaces are deleted as you go, to
  save memory (§7.8).

Run the script in Mantid Workbench, or with the `python` of your Mantid
environment. Messages tell you what is happening, run after run:

```text
IN5 single-crystal reduction version 2026.12.16-dev
---------------------------------------------
Energy binning: range [-1, 2.46] meV by steps of 0.0125 meV.
Load the vanadium run(s) 307530-307532 ...
Load the run(s) 318435-318437 as elastic-peak (ELP) reference ...

Load the sample run(s) 318612 ...
Processing 318612 at Psi = -61.70 deg (SRot = 250.00 deg) ...
Save in /path/to/exp/processed/spe/sqw_318612.nxspe
...
```

---

## 4. Key ideas in plain words

| Term | What it means |
|---|---|
| **Run** | One measurement file, identified by a 6-digit number (e.g. `318612`). |
| **Rotation scan** | A series of runs of the same crystal, each at a different rotation angle. |
| **SRot** | The motor that turns the sample table. Its angle is recorded in each run. |
| **Psi** | The crystal angle written into each NXSPE file, used by Horace. It is computed from `SRot` and your `Offset` (§7.1). |
| **Offset** | A constant angle, in degrees, that relates the `SRot` reading to the orientation of your crystal in Horace. |
| **Vanadium** | A reference sample that scatters neutrons equally in all directions. It corrects for the different efficiency of each detector. |
| **Elastic peak (ELP)** | The strong peak of neutrons that did not change energy. Its position in time defines "zero energy transfer". |
| **ELP reference** | A run whose elastic peak is fitted once and then used for all the runs of the scan. Then all the runs share exactly the same energy scale. |
| **Empty container (EC)** | A measurement of the empty sample holder, whose signal can be subtracted. |
| **Transmission (T)** | The fraction of neutrons that cross the sample without being stopped (0 to 1). |
| **Energy transfer (E or ω)** | The energy (in meV) the neutron gave to or received from the sample. |
| **2θ** | The scattering angle: the angle between the incoming beam and the detector. |
| **Tube, pixel** | The IN5 detector has 384 vertical tubes of 256 pixels each: 98 304 pixels. |
| **NXSPE** | The file format of the results: intensity per pixel and per energy, plus the angle `Psi`. Read by Horace and MSlice. |
| **Workspace** | Mantid's name for a data set held in memory. You can see them in the *Workspaces* panel of Mantid Workbench. |
| **Measurement conditions** | Here: the wavelength, the acquisition mode, and the temperature, magnetic-field and pressure setpoints of a run. |

---

## 5. What happens to your data, step by step

### Prepared once, for all the runs

```text
 vanadium ─────────► load, find bad detectors, integrate the elastic peak
 ELP reference ────► load, fit the elastic peak of every detector
 masks ────────────► combine every mask requested into one (§7.4)
 energy grid ──────► fixed once (§7.5)
```

### For each run of the scan

```text
 sample run ──► load on the elastic peak of the ELP reference,
                normalise to the monitor, subtract the flat background
                     │
 empty container ────┤  S = M − T × EC                    (only with emptyRuns)
                     ▼
               mask detectors
                     ▼
               divide by the vanadium integral
                     ▼
               time of flight → energy transfer, on the common energy grid
                     ▼
               group pixels N × N                         (only with GroupBy)
                     ▼
               save <OutputPrefix><run>.nxspe, with Psi = (Offset − 180) − SRot
```

A few details, for the record:

- The sample runs are loaded with the flat (time-independent) background
  subtracted. The vanadium and the empty container are loaded without it.
- No `CorrectKiKf` and no detector-efficiency correction versus energy are
  applied.
- Each different empty container is loaded **once**, however many runs use it.

### Everything is checked first

Before the first (slow) file is loaded, every parameter is checked: run
numbers, energy grid, masks, transmission, grouping. A mistake stops the
reduction **at once** with a `ValueError` that explains what is wrong. You
never wait minutes for a typing error.

---

## 6. Telling the library which runs to use

### Run-number syntax

Run numbers follow Mantid's syntax. Give them as text (`"318612"`) or as
plain numbers (`318612`):

| You write | Meaning |
|---|---|
| `"318612"` or `318612` | One run. |
| `"318435-318437"` | Runs 318435 to 318437 **added together** into one measurement. |
| `"318612+318613"` | Runs 318612 and 318613 added together. |

### The scan: `sampleRuns`

`sampleRuns` is a **list**. Each entry is reduced to **its own file**, named
after the entry:

```python
sampleRuns=["318612", "318613", "318614"]              # 3 files
sampleRuns=[str(run) for run in range(318612, 318650)]  # 38 files
sampleRuns=["318612+318613"]                            # 1 file, sqw_318612+318613.nxspe
```

A single run can be given without a list: `sampleRuns="318612"`.

With the automatic reduction (§8), `sampleRuns` is optional.

### Rules for the other runs

| Parameter | How many? | Notes |
|---|---|---|
| `Vanadium` | **one** | Use `"a-b"` to add runs. If you give a list, only its first item is used (with a warning). |
| `ELPReferenceRun` | **one** | Same rule. |
| `emptyRuns` | **one for all, or one per sample** | Entries may be `None`: no subtraction for that sample. |
| `sampleTransmission` | **one for all, or one per sample** | Required with `emptyRuns`. |

The lists you give are never modified by the library.

---

## 7. Feature guide

### 7.1 The rotation angle Psi and the offset

Each NXSPE file stores the crystal angle **Psi**, computed as:

> **Psi = (Offset − 180) − SRot**

`SRot` is the sample-table angle recorded in the run, and `Offset` is the value
you give, in degrees. The −180° and the minus sign before `SRot` convert the
IN5 rotation into the Horace convention.

| Parameter | Default | Effect |
|---|---|---|
| `Offset` | none | Rotation-table offset, in degrees. Without it, 0 is used, with a warning. |

Example: with `Offset=368.3`, a run at `SRot = 250°` gets
`Psi = (368.3 − 180) − 250 = −61.7°`.

> ⚠️ Keep the **same `Offset`** for all the runs you put into one Horace file.
> Leaving it out is the same as `Offset=0`.

How to find the offset: it is the angle that brings your crystal axes to the
orientation you use in Horace. It is usually determined once, at the start of
the experiment, from a Bragg peak of known indices.

### 7.2 Vanadium and elastic-peak reference

| Parameter | Default | Effect |
|---|---|---|
| `Vanadium` | *required* | Vanadium run(s). Every run is divided by the integrated vanadium elastic peak of each detector, which corrects the detector efficiencies. |
| `ELPReferenceRun` | *required* | Run(s) whose elastic peak is fitted once and used for **all** the runs (and the empty container). |

**Why an ELP reference?** If each run found its own elastic peak, the energy
scale would change slightly from one run to the next, and Horace would mix
slightly different energies. With one reference, all the files share the same
time-to-energy conversion. A good reference is a run, or a sum of runs, with a
strong elastic signal, measured at the **same wavelength** as the scan.

### 7.3 Removing the empty container

| Parameter | Default | Effect |
|---|---|---|
| `emptyRuns` | none | Empty-container run(s): one for all samples, or one per sample. Turns on the subtraction. |
| `sampleTransmission` | none (**required** with `emptyRuns`) | Transmission T (0 to 1), one value for all or one per sample. |

The subtraction is **S = M − T × EC**: M is the measured run and EC the empty
container, which is loaded on the same elastic reference as the sample.

```python
reduceSX(
    ...,
    emptyRuns="399990-399995",     # one container for all runs (loaded once)
    sampleTransmission=0.9,        # S = M - 0.9 * EC
)

# Different containers, or none for some runs:
reduceSX(
    ...,
    sampleRuns=["400001", "400002", "400003"],
    emptyRuns=["399990", "399990", None],      # no subtraction for 400003
    sampleTransmission=[0.9, 0.9, 0.9],
)
```

> ⚠️ **`sampleTransmission` is required when you give `emptyRuns`.** If it is
> missing, the reduction stops at once with an error, before any data is
> loaded. `sampleTransmission` without `emptyRuns` is ignored, with a warning.

### 7.4 Masking detectors

Masked pixels are left out of the results. **All the masks you give are
combined**: a pixel is masked if any of them masks it.

| Parameter | Default | Effect |
|---|---|---|
| `MaskThreshold` | none | Mask the pixels whose total counts in the ELP reference are **below** this number. Useful for pixels hidden by a magnet or a pressure cell. |
| `MaskedTubes` | none | Tube number(s) to mask, from 0 to 383. |
| `MaskWithVana` | none | `True`: also mask the pixels that the vanadium diagnostics find bad (noisy, dead, or with a strange elastic peak). |
| `MaskFile` | none | A Mantid mask file (XML), for example drawn in Mantid's *Instrument View*. |
| `min2Theta` | none | Mask all pixels below this scattering angle (degrees), e.g. around the direct beam. |
| `max2Theta` | none | Mask all pixels above this scattering angle (degrees). |

**Numbering of the tubes.** The tubes are numbered **0 to 383**, starting from
the **large scattering angles**. The detector has 12 panels of 32 tubes. Tube
21 of the 5th panel is therefore `4 × 32 + 21 = 149`.

```python
reduceSX(
    ...,
    MaskThreshold=5.0,      # pixels with fewer than 5 counts in the ELP reference
    MaskedTubes=[149],      # a noisy tube
    MaskWithVana=True,      # + the bad pixels found on the vanadium
    MaskFile="Mask.xml",    # + a hand-made mask
    min2Theta=5.0,          # + everything below 5 degrees
)
```

The number of masked pixels is printed, e.g.
`17324 detectors masked (17.62%).`

> **Tip.** To choose `MaskThreshold`, look at the integrated ELP reference in
> the Instrument View: the shadowed pixels stand out with very few counts.

### 7.5 Choosing the energy grid

All the files of a scan must have the **same energy grid**, because Horace
combines them. You choose it with `eBins` (in meV):

| You write | Meaning |
|---|---|
| `0.05` | Steps of 0.05 meV over the whole range of the data. |
| `[-1.0, 0.0125, 2.46]` | From −1 to 2.46 meV, in steps of 0.0125 meV. |
| `[-2, 0.05, 0, 0.02, 2]` | Steps of 0.05 meV from −2 to 0, then 0.02 meV from 0 to 2 meV. |
| `0` | The **natural** steps of the time-of-flight channels, over the whole range. |
| `[-1.0, 0, 2.46]` | The natural steps, between −1 and 2.46 meV. |

A text string such as `"-1, 0.0125, 2.46"` works too.

**Natural steps.** The time-of-flight channels are evenly spaced in time, so
the energy steps they give get wider at large energy transfer. With the
natural grid, each energy bin is exactly one channel: no channel is split
between two bins, and no information is lost. The grid is taken from the ELP
reference, and its size is printed:

```text
Natural energy grid: <number> bins from <Emin> to <Emax> meV.
```

> **Tip.** A step much smaller than the natural step does not add
> information: it only makes the files bigger.

### 7.6 Grouping pixels

| Parameter | Default | Effect |
|---|---|---|
| `GroupBy` | none | Average the pixels by blocks of N tubes × N pixels. N must be 1, 2, 4, 8, 16, 32, 64 or 128. |

Grouping makes the files N × N times smaller, and Horace faster, at the cost of
angular resolution. `GroupBy=4` turns the 98 304 pixels into 6 144 groups.
`GroupBy=1` means no grouping. The pixels are **averaged**, not summed, so the
intensity scale does not change.

### 7.7 Saving the results

| Parameter | Default | Effect |
|---|---|---|
| `OutputPrefix` | `"sqw_"` | The files are named `<OutputPrefix><run>.nxspe`. |

- The files are written to `config["defaultsave.directory"]`, or to Python's
  current folder if that setting is empty.
- **An existing file with the same name is replaced.**
- `reduceSX` returns the list of the full paths of the files written.

To keep several versions of the same scan, change the prefix:
`OutputPrefix="sqw4x4_"` for a grouped version, for example.

### 7.8 Memory and messages

| Parameter | Default | Effect |
|---|---|---|
| `FreeMemory` | `True` | Delete each intermediate workspace as soon as it has been used, and the shared references (vanadium, ELP reference, masks) at the end. The memory is also handed back to the system, and a warning is printed once if it is not recovered. |
| `LogLevel` | `3` | Amount of Mantid's own messages: 3 = errors only, 4 = also warnings, 5 = also notices. |

A full IN5 workspace takes roughly 1 GB. With `FreeMemory=True`, at most two are
in memory at any time, and nothing is left in Mantid at the end.

Set `FreeMemory=False` only to inspect the intermediate steps of a few runs.
Each run then leaves four large workspaces (`<run>-raw`, `<run>-vnormed`,
`<run>-En`, `<run>-rebin`).

> Keep `LogLevel` at 3 or more. The automatic reduction reports its stop
> messages as Mantid errors (§8.3), and a lower level would hide them.

---

## 8. Automatic reduction during the measurement

During an experiment, you usually want to look at the data while the scan is
still running. The automatic reduction does this for you: **once your
reduction is set up, it keeps reducing the new runs as they are measured**,
with no loop in your script.

### 8.1 Turning it on

Add `automaticReduction=True` to a reduction that works:

```python
reduction = reduceSX(
    Vanadium="307530-307532",
    ELPReferenceRun="318435-318437",
    sampleRuns=["318612"],                  # optional: the runs already measured
    Offset=368.3,
    eBins=[-1.0, 0.0125, 2.46],
    WatchDirectory="/path/to/exp/rawdata/", # where the new files appear
    CheckEvery=30,                          # look for new files every 30 s
    automaticReduction=True,
)
```

| Parameter | Default | Effect |
|---|---|---|
| `automaticReduction` | `False` | `True`: after the `sampleRuns`, keep reducing the new runs. |
| `WatchDirectory` | `../rawdata/` | The raw-data folder where the new files appear. |
| `CheckEvery` | `30` | How often (seconds) the folder is checked. |

Then:

1. The vanadium, the ELP reference, the masks and the energy grid are
   prepared, exactly as for a normal reduction. The `sampleRuns`, if any, are
   reduced. Any mistake in the parameters stops everything here, with an
   error.
2. The automatic reduction starts: the folder is checked every `CheckEvery`
   seconds, and each new run is reduced as soon as it is complete (§8.2).
3. It goes on until you stop it (§8.4), or until a run was measured in other
   conditions (§8.3).

> **Tip.** In Mantid Workbench, always give `WatchDirectory`. The default
> `../rawdata/` is taken relative to Python's current folder, which in
> Workbench is not necessarily the folder of your script.

### 8.2 Which runs are reduced, and when

**A run is reduced when the next one starts.** While a run is being measured,
its file is still being written, so the newest file of the folder is never
touched. As soon as a newer file appears, the previous run is complete and is
reduced.

```text
 rawdata/  318612  318613  318614  318615
                                     └─ being measured: waits
           ────────────────────────
           complete: reduced in order, each once
```

**Where does it start?**

| Situation | First run reduced automatically |
|---|---|
| `sampleRuns` given, and the last of them is in `WatchDirectory` | The run just after it. The runs measured since the set-up are reduced first, so **none is missed**. |
| No `sampleRuns`, or the last one is not in `WatchDirectory` | The run being measured when the automatic reduction starts (once it is complete). |

The message at the start says which case applies:

```text
Automatic reduction of the new runs of /path/to/exp/rawdata, from the runs after 318612, checked every 30 s.
```

**Empty container.** The new runs use the empty container and the
transmission of the **last** sample run. Without `sampleRuns`, give a single
`emptyRuns` and a single `sampleTransmission`.

> ⚠️ **The last run of a measurement is never reduced automatically.** No
> newer file appears after it, so it never looks complete. Reduce it as
> usual, once it is finished.

> **Catching up can mean many runs.** If the last sample run is old, all the
> runs measured since then (in the same conditions) are reduced first. To start
> from now instead, leave `sampleRuns` out.

### 8.3 Measurement conditions: when it stops by itself

A rotation scan only makes sense if all its runs were measured in the same
conditions. Before reducing a run, the library reads its conditions from the
raw file. This is fast: the data themselves are not loaded.

| Condition | Read from the NeXus file |
|---|---|
| Incident wavelength | `entry0/wavelength` |
| Acquisition mode (0 = elastic, 1 = inelastic / time of flight) | `entry0/acquisition_mode` |
| Temperature **setpoint** | `entry0/sample/setpoint_temperature` |
| Magnetic field **setpoint** | `entry0/sample/additional_environment/MagneticField/setpoint_field` |
| Pressure **setpoint** | `entry0/sample/additional_environment/SampleSettings/setpoint_pressure` |

They are compared with:

- the **reference run**: the last sample run if its file is in
  `WatchDirectory`, otherwise the first run reduced automatically. Its
  conditions are printed when it is chosen:

  ```text
  Reference conditions (run 318612): wavelength 4.8 A, acquisition mode 1, temperature setpoint 1.1 K, pressure setpoint 0.
  ```

- the **wavelength of the ELP reference**: the energy scale of the reduction
  is only right at that wavelength.

If anything differs, the run is **not** reduced, and the automatic reduction
**stops**, with a message that says what changed:

```text
Automatic reduction stopped: run 318748 was not measured in the conditions of run 318612:
    wavelength 3.2 A instead of 4.8 A (ELP reference)
3 run(s) reduced automatically (318613 to 318615). Set up a new reduction for the new conditions.
```

Where the message appears:

- **In Mantid Workbench**: in the *Messages* window, as an error (in red),
  whatever script tab is active.
- **Outside Workbench**: on the terminal (standard error).

Good to know:

- **Setpoints** are compared, not the measured values. A temperature that
  drifts around its setpoint does not stop anything. A new setpoint
  (a temperature step) does.
- Values are compared with the precision they are stored with, so tiny
  rounding differences do not count.
- A condition that is not recorded (no magnet) must stay unrecorded. A magnet
  that appears in the files also stops the reduction.
- After a stop, set up a new reduction for the new conditions (Recipe F,
  §10).

### 8.4 Following and stopping it

**Where does it run?**

| You run the script… | Behaviour |
|---|---|
| In **Mantid Workbench** (or IPython, `python -i`, Jupyter) | It runs **in the background**. `reduceSX` returns as soon as the set-up is done, and Workbench stays free. |
| As a **terminal script** (`python my_script.py`) | `reduceSX` waits until the automatic reduction ends. **Ctrl+C** stops it cleanly. |

**Stopping it** (in the background):

```python
from reductionlibSX import stopAutomaticReduction
stopAutomaticReduction()
```

- The run being reduced is finished first, then the reduction stops and frees
  its memory.
- This works even if you did not keep the object returned by `reduceSX`.
- The *Abort* button of Workbench's script editor does **not** reach the
  background reduction: use `stopAutomaticReduction()`.
- Closing Mantid Workbench ends it too.

**Following it.** `reduceSX` returns an `AutomaticReduction` object:

```python
reduction                 # <AutomaticReduction of /path/to/exp/rawdata: running, 12 run(s) reduced, last 318624>
reduction.running         # True while it runs
reduction.status          # see below
reduction.reduced_runs    # [318613, 318614, ...]
reduction.saved_files     # paths of all the NXSPE files written (sampleRuns included)
reduction.error           # the error that stopped it, if any
reduction.stop()          # same as stopAutomaticReduction()
```

> **In Workbench**, each script tab has its own variables: `reduction`
> exists only in the tab that ran `reduceSX`. Look at it from **that tab**
> (run the script again with other lines, or select one line and run the
> selection). The Python console and other tabs do not see it, but
> `stopAutomaticReduction()` works from anywhere once imported.

| `status` | Meaning |
|---|---|
| `"running"` | Working, or waiting for the next run. |
| `"stopped by the user"` | `stopAutomaticReduction()` or `reduction.stop()` was called. |
| `"stopped by the user (Ctrl+C)"` | Stopped from the terminal. |
| `"stopped: conditions changed at run N"` | Run N was measured in other conditions (§8.3). |
| `"stopped by an error: …"` | Something went wrong, e.g. a file could not be read. The message is shown in red, like a conditions change. |

While it waits, it says once which run it is waiting for:

```text
Waiting for run 318615 to complete (checked every 30 s) ...
```

### 8.5 Working in Mantid while it runs

- **Only one automatic reduction at a time** in a Mantid session. Starting a
  second one gives the error *"An automatic reduction is already running …"*,
  before anything is loaded.
- Its workspaces are named **`auto_…`** (`auto_Vanadium`, `auto_318613-raw`,
  …). A normal reduction (for example of another scan, or with another
  grouping) can therefore run **at the same time** without any clash.
- **Do not delete the `auto_…` workspaces** (e.g. with *Clear all* or
  `mtd.clear()`). The automatic reduction needs them, and would stop with an
  error.
- Keep `FreeMemory=True` (the default). With `FreeMemory=False`, every run
  reduced during the night would stay in memory.

### 8.6 The former watch mode

Scripts of the previous versions used `CheckEvery` **without**
`automaticReduction`, inside a `while True:` loop. This still works unchanged:
each call waits for `len(sampleRuns)` new runs (the names in `sampleRuns` are
not used), reduces them, and returns. It does **not** check the measurement
conditions and does not catch up.

Replace it with `automaticReduction=True`:

```python
# Before                                      # Now
while True:                                   reduceSX(...,
    reduceSX(...,                                      WatchDirectory=raw,
             sampleRuns=["next"] * 10,                 CheckEvery=41,
             CheckEvery=41)                            automaticReduction=True)
```

---

## 9. Complete parameter reference

| Parameter | Type | Default | Meaning | See |
|---|---|:---:|---|---|
| `Vanadium` | run | *required* | Vanadium run(s), for the detector normalisation. | §7.2 |
| `ELPReferenceRun` | run | *required* | Run(s) whose elastic peak is used for all runs. | §7.2 |
| `sampleRuns` | run or list | *required*¹ | The runs to reduce, one file per entry. | §6 |
| `OutputPrefix` | text | `"sqw_"` | File names `<OutputPrefix><run>.nxspe`. | §7.7 |
| `Offset` | number | `None` (= 0) | Rotation-table offset (deg): `Psi = (Offset − 180) − SRot`. | §7.1 |
| `eBins` | number, list or text | *required* | Energy grid (meV). | §7.5 |
| `emptyRuns` | run or list | `None` | Empty container(s): one for all, or one per sample. | §7.3 |
| `sampleTransmission` | number or list | `None` | Transmission T (0 to 1). Required with `emptyRuns`. | §7.3 |
| `MaskThreshold` | number | `None` | Mask pixels with fewer counts in the ELP reference. | §7.4 |
| `MaskedTubes` | integer or list | `None` | Tubes to mask, 0–383 from the large angles. | §7.4 |
| `MaskWithVana` | `True`/`False` | `None` | Mask the pixels rejected by the vanadium diagnostics. | §7.4 |
| `MaskFile` | file name | `None` | Mantid mask file. | §7.4 |
| `min2Theta` | number | `None` | Mask below this angle (deg, 0–180). | §7.4 |
| `max2Theta` | number | `None` | Mask above this angle (deg, 0–180). | §7.4 |
| `GroupBy` | integer | `None` | Average N tubes × N pixels (1, 2, 4, …, 128). | §7.6 |
| `FreeMemory` | `True`/`False` | `True` | Delete workspaces once used. | §7.8 |
| `LogLevel` | integer | `3` | Mantid message level (3 = errors). | §7.8 |
| `automaticReduction` | `True`/`False` | `False` | Keep reducing the new runs. | §8 |
| `WatchDirectory` | folder | `../rawdata/` | Folder of the new raw files. | §8.1 |
| `CheckEvery` | seconds | `30`² | How often the folder is checked. | §8.1, §8.6 |

¹ Optional with `automaticReduction=True`.
² Without `automaticReduction`, giving `CheckEvery` turns on the former watch
mode (§8.6).

**Returned value:** the list of the NXSPE files written or, with
`automaticReduction=True`, the `AutomaticReduction` object (§8.4).

---

## 10. Ready-to-use recipes

All the recipes assume the lines of §2 (paths and `config`) at the top of the
script.

### Recipe A — A rotation scan, no container

```python
reduceSX(
    Vanadium="307530-307532",
    ELPReferenceRun="318435-318437",
    sampleRuns=[str(run) for run in range(318587, 318650)],
    Offset=368.3,
    eBins=[-1.0, 0.0125, 2.46],
)
```

### Recipe B — With an empty container

```python
reduceSX(
    Vanadium="307530-307532",
    ELPReferenceRun="318435-318437",
    sampleRuns=[str(run) for run in range(318587, 318650)],
    emptyRuns="399990-399995",
    sampleTransmission=0.9,
    Offset=368.3,
    eBins=[-1.0, 0.0125, 2.46],
)
```

### Recipe C — In a magnet: mask the shadows and the bad pixels

```python
reduceSX(
    ...,
    MaskThreshold=5.0,      # pixels shadowed by the magnet legs
    MaskWithVana=True,      # bad pixels from the vanadium
    min2Theta=5.0,          # around the direct beam
    max2Theta=130.0,
)
```

### Recipe D — Small files for Horace: natural steps and 4 × 4 groups

```python
reduceSX(
    ...,
    eBins=[-1.0, 0, 2.46],      # natural steps between -1 and 2.46 meV
    GroupBy=4,                  # 16 times fewer pixels
    OutputPrefix="sqw4x4_",     # keeps the full-resolution files apart
)
```

### Recipe E — Automatic reduction during the experiment, in Workbench

Check the reduction on the first runs of the scan, then leave it running:

```python
reduction = reduceSX(
    Vanadium="307530-307532",
    ELPReferenceRun="318435-318437",
    sampleRuns=["318612"],                      # a run already measured
    Offset=368.3,
    eBins=[-1.0, 0.0125, 2.46],
    WatchDirectory="/path/to/exp/rawdata/",
    automaticReduction=True,
)
```

Later, in the **same script tab** (select a line, then run the selection):

```python
reduction                  # how far it is
stopAutomaticReduction()   # stop it
```

A ready-made script does all this from one Workbench tab:
`dev/tests/example_workbench_automatic_reduction.py`. Open it in Workbench,
adapt its *SET-UP* section, then run it with:

| `ACTION` | What it does |
|---|---|
| `"check"` | Shows the conditions of the ELP reference, of the sample runs and of the three newest runs, and whether they differ. Nothing is reduced. Use it to choose the set-up. |
| `"start"` | Starts the automatic reduction. |
| `"status"` | Shows how far it is: status, runs reduced, last files. |
| `"show"` | Loads the last file reduced into the workspace `last_auto_reduced`, to look at it (e.g. with the Slice Viewer). |
| `"stop"` | Stops it. |

Change `ACTION` and run the script again, always from the same tab.

> **Note.** Workbench does not run the `if __name__ == "__main__":` block of
> a script, so terminal scripts built that way (like Recipe H's) do nothing
> in Workbench.

### Recipe F — After a stop: set up the next conditions

The automatic reduction stopped at run 318748, measured at 3.2 Å instead of
4.8 Å. Set up the reduction for 3.2 Å: a vanadium and an ELP reference at
3.2 Å, an energy grid for that wavelength, and run 318748 as first sample. The
automatic reduction then goes on from there:

```python
reduceSX(
    Vanadium="<vanadium at 3.2 A>",
    ELPReferenceRun="<ELP reference at 3.2 A>",
    sampleRuns=["318748"],          # the first run in the new conditions
    Offset=368.3,
    eBins=[-3.0, 0.05, 7.0],        # an energy grid suited to 3.2 A
    WatchDirectory="/path/to/exp/rawdata/",
    automaticReduction=True,
)
```

For a temperature step, keep the same references and change only the sample
run (and perhaps the `OutputPrefix`, to keep the temperatures apart).

### Recipe G — Restart after a pause

You stopped the automatic reduction after run 318640, and runs went on being
measured. Give the last reduced run as sample: it is reduced again (its file
is replaced), and every run measured since then is caught up:

```python
reduceSX(..., sampleRuns=["318640"], WatchDirectory=raw, automaticReduction=True)
```

### Recipe H — Automatic reduction from a terminal

```bash
conda activate mantid_env
python my_automatic_reduction.py      # runs until Ctrl+C or a change of conditions
```

A complete terminal script is in `dev/tests/example_automatic_reduction.py`
(for Workbench, see Recipe E).

---

## 11. Advanced: the object-oriented interface

`reduceSX` is a thin wrapper around two classes, which are useful in larger
scripts:

```python
from dataclasses import replace
from reductionlibSX import SXReductionOptions, IN5SXReducer

options = SXReductionOptions(
    Vanadium="307530-307532",
    ELPReferenceRun="318435-318437",
    sampleRuns=samples,
    Offset=368.3,
    eBins=[-1.0, 0.0125, 2.46],
)
files = IN5SXReducer(options).run()

# The same scan grouped 4 x 4, with another prefix
IN5SXReducer(replace(options, GroupBy=4, OutputPrefix="sqw4x4_")).run()
```

`SXReductionOptions` has one field per `reduceSX` parameter, with the same
names and defaults.

**Checking the conditions of a file yourself:**

```python
from reductionlibSX import MeasurementConditions

before = MeasurementConditions.from_nexus("/path/to/exp/rawdata/318747.nxs")
after = MeasurementConditions.from_nexus("/path/to/exp/rawdata/318748.nxs")
print(before.describe())   # wavelength 4.8 A, acquisition mode 1, temperature setpoint 1.1 K, pressure setpoint 0
print(before.changes(after))   # ['wavelength 3.2 A instead of 4.8 A']
```

**Other building blocks**, for special needs:

| Name | Use |
|---|---|
| `IN5SXReducer.reduce_run(run, source, empty, transmission)` | Reduce one run once the references are prepared; returns the file path. |
| `IN5SXReducer.finish()` | Delete the shared references (with `FreeMemory`). |
| `AutomaticReduction` | The automatic reduction: `start()` (background), `run()` (blocking), `stop()`, `wait()`. |
| `RawDataWatcher` | Finds the complete runs of a raw-data folder. |
| `EnergyBinning` | Checks and describes an `eBins` value. |
| `pixel_grouping_pattern(N)`, `tube_detector_ids(tubes)` | The pixel groups and the detector numbers of tubes. |
| `release_unused_memory()` | Hand the memory of deleted workspaces back to the system. |

---

## 12. Troubleshooting and FAQ

### Error messages from the library

| Message | Cause | What to do |
|---|---|---|
| `Vanadium must be defined.` / `ELPReferenceRun must be defined.` | A required reference is missing. | Give both. |
| `sampleRuns must give at least one sample run.` | No run to reduce. | Give `sampleRuns`, or use `automaticReduction=True`. |
| `eBins must be defined …` / `eBins must have 1 or an odd number of values` | Wrong energy grid. | See the forms in §7.5. |
| `A zero eBins step is only allowed for the natural binning` | A step of 0 inside a longer list. | Use `0` or `[Emin, 0, Emax]`, or give a non-zero step. |
| `eBins boundaries must increase` | e.g. `[2, 0.1, 1]`. | Write the lower limit first. |
| `emptyRuns requires sampleTransmission …` | Container without a transmission. | Add `sampleTransmission=…`. |
| `The number of emptyRuns (…) and sample runs (…) does not match` | A list of the wrong length (same for `sampleTransmission`). | One value for all, or one per sample. |
| `sampleTransmission must be between 0 and 1` | e.g. a percentage. | Write `0.9`, not `90`. |
| `GroupBy=…: N x N pixel groups need N to divide …` | e.g. `GroupBy=6`. | Use 1, 2, 4, 8, 16, 32, 64 or 128. |
| `MaskedTubes: tube … is not in 0-383.` | Wrong tube number. | Tubes are numbered 0–383 from the large angles (§7.4). |
| `min2Theta must be smaller than max2Theta.` | The two limits are swapped. | Swap them. |
| `Offset must be a finite number` | e.g. `Offset="368.3"` (text). | Write a number: `Offset=368.3`. |
| `CheckEvery must be a positive time in seconds.` | `0` or negative. | e.g. `CheckEvery=30`. |
| `Raw data directory to watch not found: …` | Wrong or missing `WatchDirectory`. | Give the full path of the `rawdata` folder. |
| `An automatic reduction is already running in this session …` | A second automatic reduction. | `stopAutomaticReduction()` first. |
| `Reading the measurement conditions needs h5py.` | `h5py` not installed. | Install it in the Mantid environment (`conda install h5py`). |
| `WARNING: Offset not defined, 0 used …` | No `Offset`. | Fine if intended; see §7.1. |
| `WARNING: the last sample run is not in …` | The last sample run is not in `WatchDirectory`. | The automatic reduction starts from the run being measured (§8.2). |

### Frequently asked questions

**Mantid says it cannot find my run.**
The folder of the raw data is not in Mantid's search path. Add
`config.appendDataSearchDir("/path/to/rawdata/")` before `reduceSX`. Do the
same for the vanadium, which is often in another folder.

**My files are not where I expected.**
They are in `config["defaultsave.directory"]`. Print it with
`print(config["defaultsave.directory"])`.

**The runs are rotated by 180° in Horace.**
Check `Offset`. Without it, 0 is used, and `Psi = −180 − SRot`. Files reduced
with and without an offset must not be mixed.

**I started the automatic reduction and nothing happens.**
That is normal at first: the run being measured is only reduced once the next
one starts. Type `reduction` to see the status. If it stays at 0 runs, check
that `WatchDirectory` is the folder where the new files appear.

**The automatic reduction stopped by itself.**
Read the red message in *Messages* (or on the terminal). Either the
conditions changed (§8.3): set up a new reduction (Recipe F); or there was an
error: `reduction.error` tells which.

**I want each temperature of a temperature scan to be reduced automatically.**
The automatic reduction stops at each new temperature setpoint, on purpose:
the runs of another temperature belong to another data set. Start it again
for the new temperature (Recipe F), with another `OutputPrefix` if you want
to keep the temperatures apart.

**The last run of the night was not reduced.**
It never looked complete, because no newer run started (§8.2). Reduce it
with a normal `reduceSX` call.

**A file was written again.**
Reducing a run again replaces its file. Each automatic reduction reduces
each run only once. After a restart (Recipe G), the run given as sample is
reduced again.

**Can I reduce something else while the automatic reduction is running?**
Yes, with a normal `reduceSX` call: the automatic reduction uses its own
`auto_…` workspaces (§8.5). Just do not clear all the workspaces.

**Workbench's *Abort* button does not stop the automatic reduction.**
That is expected: it runs on its own. Use `stopAutomaticReduction()`.

**Mantid Workbench uses a lot of memory.**
Keep `FreeMemory=True`. After a reduction with `FreeMemory=False`, delete the
workspaces, then call `release_unused_memory()` to hand the memory back to
the system. During a reduction, Workbench (Mantid 6.16) keeps part of the freed
memory for the next run: the memory in use is then steady, not growing.
