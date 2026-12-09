# mtd-in5-algolibs

Python/Mantid libraries for the reduction of time-of-flight data from **IN5**, the
time-of-flight spectrometer at the [Institut Laue-Langevin (ILL)](https://www.ill.eu/).

Documentation site: <https://jollivierill.github.io/ill-in5-libs-docs/>

## Sub-projects

| Library | Purpose | Documentation |
|---|---|---|
| [**reductionlib**](reductionlib/) | Powders and liquids: raw NeXus files to S(Q, ω) and S(2θ, ω) in one `reduce(...)` call | [README](reductionlib/README.md) · [User manual](reductionlib/docs/user_manual.md) |
| [**reductionlibSX**](reductionlibSX/) | Single crystals: one NXSPE file per run of a rotation scan, for Horace or MSlice, in one `reduceSX(...)` call | [README](reductionlibSX/README.md) · [Development version](reductionlibSX/dev/README.md) · [User manual](reductionlibSX/dev/docs/user_manual.md) |

Both wrap Mantid's **DirectILL** algorithms. Each sub-project is self-contained: add its
folder to Python's path to use it.

```python
import sys
sys.path.append("/path/to/reductionlib/")     # or "/path/to/reductionlibSX/"
from reductionlib import reduce               # or: from reductionlibSX import reduceSX
```

## Layout

```text
mtd-in5-algolibs/
├── README.md               # this file
├── reductionlib/           # powders and liquids
│   ├── reductionlib.py
│   ├── helpfuncs.py
│   ├── docs/               # user manual, Mantid bug reports
│   ├── data/mtd/           # sample output files
│   └── tests/              # example scripts and their data
└── reductionlibSX/         # single crystals
    ├── reductionlibSX.py   # stable version
    ├── tests/              # unit tests and example script
    └── dev/                # development version: automatic reduction during the measurement
        ├── reductionlibSX.py
        ├── docs/           # user manual
        └── tests/
```

---

<sub>This version was written with the help of Claude Opus 5.5 (Anthropic), an AI assistant.</sub>
