# ApplyPaalmanPingsCorrection leaves full-size hidden workspaces (`__python_op_tmpN`, `__quotient`)

## Describe the bug

With a container and three or more correction factors,
`_three_factor_corrections_approximation` leaves two hidden workspaces of the size of
the data in the ADS:

- `__python_op_tmpN`: the result of `acsc / acc`. Python workspace operators store
  their result in the ADS under this name, and nothing deletes it. `N` increases at
  every call, so these accumulate.
- `__quotient`: from `Divide(..., OutputWorkspace="__quotient")`.

They are hidden in Workbench by default, so users only notice the memory growing.
With IN5 data, each `__python_op_tmpN` is 2.25 GB.

## To reproduce

`python reproduce_hidden_workspaces.py` (synthetic IN5 workspace, no data files):

```
after call 1: hidden workspaces __python_op_tmp0 (225 MB), __quotient (225 MB)
after call 2: hidden workspaces __python_op_tmp0 (225 MB), __python_op_tmp1 (225 MB), __quotient (225 MB)
after call 3: hidden workspaces __python_op_tmp0 (225 MB), __python_op_tmp1 (225 MB), __python_op_tmp2 (225 MB), __quotient (225 MB)
```

## Expected behavior

No intermediate workspace is left in the ADS after the algorithm finishes.

## Suggested fix (not tested)

Compute the ratio with `Divide(acsc, acc, StoreInADS=False)` instead of `acsc / acc`,
and use `StoreInADS=False` for the final `Divide` too (the same applies to
`__difference` in `_two_factor_corrections_approximation`).

## Platform / Version

Mantid 6.13.1 (conda-forge), Python 3.11, Ubuntu 22.04.5 LTS.

## Additional context

On real IN5 data (2.25 GB workspaces, masked detectors, sample and container after
cadmium subtraction), I also measured with jemalloc's `stats.allocated` that each
call kept about 3 GB allocated after deleting every workspace, including the hidden
ones. I could not reproduce that part on synthetic data, and I can share the data
files and script if useful.
