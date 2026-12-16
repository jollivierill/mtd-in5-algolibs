"""Check the memory of deleted workspaces on this machine, without data files.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

Run it twice: in Mantid Workbench (open it and press Run), then in a terminal
with ``python workbench_memory_check.py``. Linux only (reads /proc/self/status).

A workspace is made and deleted several times, first with nothing else, then
with ``release_unused_memory()`` of reductionlib after each deletion. With it,
the memory must not grow from one call to the next.
"""
import ctypes
import os
import sys

import mantid
import mantid.simpleapi as api
from mantid.api import mtd
from mantid.kernel import ConfigService

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from reductionlib import release_unused_memory  # noqa: E402

CALLS = 6


def rss_mb():
    with open("/proc/self/status") as status:
        for line in status:
            if line.startswith("VmRSS"):
                return int(line.split()[1]) / 1024


def allocator():
    process = ctypes.CDLL(None)
    if hasattr(process, "__TBB_malloc_proxy"):
        return "oneTBB"
    return "jemalloc" if hasattr(process, "mallctl") else "C library"


def measure(release):
    values = []
    for _ in range(CALLS):
        api.Scale(InputWorkspace="data", Factor=2.0, OutputWorkspace="scaled")
        api.DeleteWorkspace("scaled")
        if release:
            release_unused_memory()
        values.append(rss_mb())
    return values


lines = [
    f"Mantid {mantid.__version__}, in Workbench: {'workbench' in sys.modules}, "
    f"memory allocator: {allocator()}, hidden workspaces listed: "
    f"{ConfigService['MantidOptions.InvisibleWorkspaces'] == '1'}"
]
api.CreateSimulationWorkspace(Instrument="IN5", BinParams="5000,4,9000", UnitX="TOF", OutputWorkspace="data")
lines.append(f"size of one workspace: {mtd['data'].getMemorySize() / 2**20:.0f} MB")
for release in (False, True):
    label = "with release_unused_memory()" if release else "deleted only"
    memory = " ".join(f"{value:6.0f}" for value in measure(release))
    lines.append(f"{label:29s} memory after each call (MB): {memory}")
api.DeleteWorkspace("data")
release_unused_memory()
lines.append(f"{'all deleted and released':29s} memory (MB): {rss_mb():.0f}")
print("\n".join(lines))
