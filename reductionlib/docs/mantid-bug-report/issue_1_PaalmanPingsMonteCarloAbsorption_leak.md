# PaalmanPingsMonteCarloAbsorption leaks its output workspaces (~5 workspaces per call)

## Describe the bug

Every call to `PaalmanPingsMonteCarloAbsorption` keeps about five times the size of
the input workspace in memory, permanently. The memory is not owned by any workspace
in the ADS, so deleting the outputs, `mtd.clear()`, `AlgorithmManager.clear()` and
`gc.collect()` do not recover it. Only restarting Mantid does.

With real IN5 data (98 305 spectra × 1024 bins = 2.25 GB per workspace), each call
leaks about 10 GB. A batch reduction of a temperature series in Workbench reaches
tens of GB after a few samples.

There are two causes in the algorithm, and they are linked:

1. **Leak: `_group_ws` passes workspace objects to a child `GroupWorkspaces`.**
   Inside `PyExec`, `group_alg.setProperty("InputWorkspaces", workspaces)` with
   workspace *objects* (it is a `StringArrayProperty`) keeps those workspaces alive
   for ever. Passing their *names* does not leak. The same call from a script,
   outside `PyExec`, does not leak either. `minimal_group_leak.py` reproduces this
   with a 20-line Python algorithm.

2. **Crash, hidden by the leak: the `Shape="Preset"` shapes are passed through Python.**
   `PyExec` stores `input_wave_ws.sample().getShape()` and `getEnvironment()` as
   Python objects (`self._sample_shape`, `self._sample_env`), and `_set_sample` sets
   them back with `ws.sample().setShape()` / `setEnvironment()`. A workspace holding
   such a shape aborts Mantid when it is deleted:

   ```bash
   Fatal Python error: PyThreadState_Get: the function must be called with the GIL held,
   but the GIL is released (the current Python thread state is NULL)
   ```

   `reproduce_shape_crash.py` reproduces this in a few lines, without
   `PaalmanPingsMonteCarloAbsorption`. Inside the algorithm the crash never shows,
   because the leak (cause 1) keeps these workspaces alive. Fixing only cause 1 turns
   the leak into this crash (tested), so both have to be fixed together. The crash
   itself looks like a problem in the Python bindings of `setShape` /
   `setEnvironment` and may deserve its own issue.

## To reproduce

All scripts use a synthetic IN5 workspace made by `CreateSimulationWorkspace` (225 MB),
so no data files are needed. They read the RSS from `/proc/self/status` (Linux).

`python reproduce_leak.py`: five calls, every output deleted after each call.
`MonteCarloAbsorption` on its own is the control:

```
size of one workspace: 225 MB
control        RSS after each call (MB):    789    789    789    789    789   growth per call:     0 MB   workspaces left: ['data']
paalman_pings  RSS after each call (MB):   1844   2944   4057   5170   6284   growth per call:  1113 MB   workspaces left: ['data']
```

The same happens with jemalloc preloaded, as Workbench runs on Linux
(`LD_PRELOAD=$CONDA_PREFIX/lib/libjemalloc.so.2`): 1203 MB per call. With jemalloc's
`stats.allocated` I checked that this is memory still allocated by the program, not
freed memory kept by the allocator.

`python minimal_group_leak.py`: the `_group_ws` pattern alone:

```
size of one workspace: 225 MB
InputWorkspaces by object RSS after each call (MB):    672    868   1066   1263   1460   growth per call:   197 MB
InputWorkspaces by name   RSS after each call (MB):   1657   1658   1658   1658   1658   growth per call:     0 MB
```

`python reproduce_shape_crash.py shape` (or `environment`): aborts with the fatal GIL
error above. `python reproduce_shape_crash.py none` prints `deleted without error`.

## Expected behavior

Memory used by `PaalmanPingsMonteCarloAbsorption` is released when its output
workspaces are deleted, as it is for `MonteCarloAbsorption`.

## Proposed fix (tested)

`PaalmanPingsMonteCarloAbsorption.patch` (against the file in
`Framework/PythonInterface/plugins/algorithms/WorkflowAlgorithms/`):

- `_group_ws`: pass `[workspace.name() for workspace in workspaces]`. All the
  workspaces it groups have just been added to the ADS with `mtd.addOrReplace`.
- `Shape="Preset"`: do not keep the shape and environment as Python objects; copy
  them from the untouched input workspace with a child `CopySample` (`CopyShape` +
  `CopyMaterial` for the sample, `CopyEnvironment` for the container). This removes
  `self._sample_shape` / `self._sample_env`.

Results with the patched algorithm, on the same synthetic workspace:

- Memory growth per call: −5 MB (flat), against +1109 MB for the original.
- No crash on deleting the outputs.
- The four factors (`ass`, `assc`, `acsc`, `acc`) are identical to the original's,
  with max |ΔY| = max |ΔE| = 0, with and without a container.

I did not run the Mantid unit or system tests.

## Platform / Version

- Mantid 6.13.1 (conda-forge, `mantid`, `mantidworkbench`), Python 3.11
- Ubuntu 22.04.5 LTS, x86-64, 8 cores, 124 GB RAM
- Seen in Workbench (jemalloc) and in plain `python` (glibc malloc)

## Additional context

Found while running the IN5 (ILL) direct-geometry reduction with full Paalman-Pings
self-shielding (`Shape="Preset"`, sample in a `HollowCylinderHolder` can, sparse
instrument). As a workaround, our reduction script now runs the same steps itself:
`ConvertUnits` → `SetBeam` → `SetSample` + `MonteCarloAbsorption` for each factor →
`ConvertUnits` → `GroupWorkspaces` by name. The results are identical, and the memory
is released.

Attached files: `reproduce_leak.py`, `minimal_group_leak.py`,
`reproduce_shape_crash.py`, `PaalmanPingsMonteCarloAbsorption.patch`.
