"""Minimal pattern: a child GroupWorkspaces fed with workspace objects leaks them.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

Inside PyExec of a Python algorithm, a child algorithm makes a workspace, which
is added to the ADS and grouped with a child GroupWorkspaces. When
InputWorkspaces is given the workspace *objects* (as
PaalmanPingsMonteCarloAbsorption._group_ws does), the workspace is never freed,
even after it is deleted from the ADS. With its *name*, there is no leak.
The same calls made from a script (outside PyExec) do not leak.

Usage:  python minimal_group_leak.py     (Linux: reads /proc/self/status)
"""
import gc

import mantid.simpleapi as api
from mantid.api import DataProcessorAlgorithm, MatrixWorkspaceProperty, mtd
from mantid.kernel import Direction


def rss_mb():
    with open("/proc/self/status") as status:
        for line in status:
            if line.startswith("VmRSS"):
                return int(line.split()[1]) / 1024


class GroupPattern(DataProcessorAlgorithm):
    by_name = False

    def PyInit(self):
        self.declareProperty(MatrixWorkspaceProperty("InputWorkspace", "", direction=Direction.Input))

    def PyExec(self):
        scale = self.createChildAlgorithm("Scale", enableLogging=False)
        scale.setProperty("InputWorkspace", self.getProperty("InputWorkspace").value)
        scale.setProperty("Factor", 2.0)
        scale.execute()
        scaled = scale.getProperty("OutputWorkspace").value
        mtd.addOrReplace("scaled", scaled)

        group = self.createChildAlgorithm("GroupWorkspaces", enableLogging=False)
        group.setProperty("InputWorkspaces", ["scaled"] if self.by_name else [scaled])
        group.execute()


api.CreateSimulationWorkspace(Instrument="IN5", BinParams="5000,40,9000", UnitX="TOF", OutputWorkspace="data")
print(f"size of one workspace: {mtd['data'].getMemorySize() / 2**20:.0f} MB")
for by_name in (False, True):
    GroupPattern.by_name = by_name
    values = []
    for _ in range(5):
        algorithm = GroupPattern()
        algorithm.initialize()
        algorithm.setProperty("InputWorkspace", "data")
        algorithm.execute()
        del algorithm
        for name in mtd.getObjectNames():
            if name != "data" and mtd.doesExist(name):
                api.DeleteWorkspace(name)
        gc.collect()
        values.append(rss_mb())
    growth = (values[-1] - values[1]) / (len(values) - 2)
    label = "by name" if by_name else "by object"
    print(f"InputWorkspaces {label:9s} RSS after each call (MB): {' '.join(f'{v:6.0f}' for v in values)}"
          f"   growth per call: {growth:5.0f} MB")
