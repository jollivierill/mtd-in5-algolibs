# DirectILLSelfShielding takes hours on IN5 data: CSpline interpolation from the sparse instrument scales as bins²

## Describe the bug

`DirectILLSelfShielding` forces `Interpolation="CSpline"` when it calls `MonteCarloAbsorption`.
With the sparse instrument (its default), `MonteCarloAbsorption` then takes a time that grows
with the **square of the number of wavelength bins**. With linear interpolation the time
stays almost constant, and the factors are the same.

For IN5 (98 304 spectra × 1024 TOF channels), the extrapolation from the timings below is
**about 5 hours per sample** with `CSpline`. The same calculation with `Linear` takes **7 s**.

The slow part is not the Monte Carlo simulation. It is the interpolation from the 5 × 20 sparse
detectors to every detector of the instrument (`MonteCarloAbsorption::interpolateFromSparse`).
With the full instrument, where this interpolation does not run, `CSpline` and `Linear` take
the same time.

## To reproduce

`python reproduce_cspline_slow.py` (synthetic IN5 workspace, no data files, about 4 minutes):

```
1. MonteCarloAbsorption, sparse instrument 5 x 20, 50 events per point
    10 bins: Linear    0.4 s   CSpline    1.6 s
    20 bins: Linear    0.5 s   CSpline    6.1 s
    40 bins: Linear    0.6 s   CSpline   24.9 s
    80 bins: Linear    0.7 s   CSpline  102.9 s
2. Same with the full instrument (no sparse interpolation)
    40 bins: Linear    7.1 s   CSpline    7.1 s
3. Results, sparse instrument, 40 bins
   Linear vs CSpline:          max relative difference 3.3e-05
   seed 123456789 vs 42:       median relative difference 3.6e-02 (Monte Carlo noise)
4. DirectILLSelfShielding (forces CSpline), sparse instrument, 40 bins
   25.2 s
```

Each doubling of the bins multiplies the `CSpline` time by about 4. At 80 bins, the cost is
about 1 ms of wall time per spectrum, with 8 threads. Extrapolated to IN5's 1024 channels: 103 s × (1024 / 80)² ≈ 4.7 h
(8 cores; not run at full size). With `Linear` and 1024 channels, the same call takes 3.8 s.

The difference between `Linear` and `CSpline` (3.3e-5 at most) is about 1000 times smaller
than the Monte Carlo noise (3.6e-2 median, from a change of seed).

## Cause (from the v6.13.1 source)

In the sparse path, the wavelength interpolation runs once for **every target detector**:
[`MonteCarloAbsorption.cpp` L421-L440](https://github.com/mantidproject/mantid/blob/v6.13.1/Framework/Algorithms/src/MonteCarloAbsorption.cpp#L421-L440)

```cpp
const auto spatiallyInterpHisto = sparseWS.bilinearInterpolateFromDetectorGrid(lat, lon);
if (spatiallyInterpHisto.size() > 1) {
  auto targetHisto = targetWS.histogram(i);
  interpOpt.applyInPlace(spatiallyInterpHisto, targetHisto);
```

With `CSpline`, each call goes to `interpolateYCSplineInplace`
([`Interpolate.cpp` L109-L180](https://github.com/mantidproject/mantid/blob/v6.13.1/Framework/HistogramData/src/Interpolate.cpp#L109-L180)).
For n wavelength points, that function does the following:

- It builds a **dense** (n−2) × (n−2) `Kernel::Matrix` for the tridiagonal system, using a
  double loop over all elements.
- It calls `h.invertTridiagonal(...)`. The inverse of a tridiagonal matrix is dense, and
  `ypp = h * d` is then a dense matrix-vector product.
- It runs an n × n loop to compute the covariance `u_ypp_ypp` from the elements of the inverse.
  `MonteCarloAbsorption` always sets `calculateErrors` to true
  ([L161](https://github.com/mantidproject/mantid/blob/v6.13.1/Framework/Algorithms/src/MonteCarloAbsorption.cpp#L161)),
  and the loop is not gated on it in any case.

That is O(n²) work for each of the 98 304 spectra. The linear interpolation is O(n) per spectrum.

The matrix and its inverse depend only on the x values of the input. In the sparse path, every
sparse spectrum shares one wavelength grid, built once by `SparseWorkspace::modelHistogram`
([`SparseWorkspace.cpp` L60-L61](https://github.com/mantidproject/mantid/blob/v6.13.1/Framework/Algorithms/src/SampleCorrections/SparseWorkspace.cpp#L60-L61)).
So the same matrix is built and inverted 98 304 times.

## Expected behavior

`DirectILLSelfShielding` on a normal IN5 workspace takes seconds to minutes, not hours.

## Proposed fix

1. **`DirectILLSelfShielding` (tested):** pass `Interpolation="Linear"`. That is
   `MonteCarloAbsorption`'s default and what `PaalmanPingsMonteCarloAbsorption` uses. See
   `DirectILLSelfShielding.patch`. I ran the patched algorithm, renamed, against the original
   on the synthetic workspace:

   | | Original | Patched | max relative \|ΔY\| | X |
   |---|---|---|---|---|
   | Sparse Instrument, 40 bins | 25.9 s | 0.7 s | 3.3e-05 | identical |
   | Full Instrument, 10 bins | 4.5 s | 4.5 s | 0 | identical |

   With the full instrument every point is simulated and nothing is interpolated, so the change
   has no effect there. It is included so that both branches use the same interpolation.
   I did not run the Mantid unit or system tests. A system test with reference factors computed
   with `CSpline` may need its tolerance or its reference updated.

2. **`interpolateYCSplineInplace` (suggestion, not tested):** any caller that interpolates many
   spectra with a cubic spline pays the O(n²) cost per spectrum. Two possible changes:
   - Compute the x-dependent quantities (the inverse of `h` and the `dyppidyk` derivatives) once
     when all inputs share one x grid, as in `interpolateFromSparse`.
   - Solve for `ypp` with an O(n) tridiagonal solver, and run the covariance loop only when
     `calculateErrors` is true.

## Platform / Version

- Mantid 6.13.1 (conda-forge, `mantid`, `mantidworkbench`), Python 3.11
- Ubuntu 22.04.5 LTS, x86-64, 8 cores, 124 GB RAM

## Additional context

Found while running the IN5 (ILL) direct-geometry reduction with self-shielding
(`DirectILLSelfShielding`, default sparse instrument 5 × 20, 300 events per point). As a
workaround, our reduction script now runs the same steps itself: `ConvertUnits` →
`MonteCarloAbsorption` with `Interpolation="Linear"` and the same seed (123456789) →
`ConvertUnits`. A full IN5 sample then takes 7 s.

As far as I can see, the other algorithms that use `CSpline` (`IndirectAnnulusAbsorption2`,
`IndirectCylinderAbsorption2`, `IndirectFlatPlateAbsorption2`) do not use the sparse instrument.
So they should not be affected by the per-detector cost.

I found no existing issue on this. PR #29255 ("Add calculation to invert a symmetric tridiagonal
matrix and speed up MonteCarloAbsorption") worked on the same code, but at v6.13.1 the matrix is
still dense and is still built for every spectrum.

Attached files: `reproduce_cspline_slow.py`, `DirectILLSelfShielding.patch`.
