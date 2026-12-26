# Validation

Checks made for version 1.0.0, on 26 December 2026, with MATLAB R2026a
(64-bit Windows) and Python 3.12 (NumPy 2.4, Numba 0.65), and version 2.0.0 of
the msentropy toolbox. Differences are the largest absolute difference over all
values.

The real data were one preprocessed, band-pass filtered (0.01–0.08 Hz)
resting-state recording of the laboratory: 61 × 73 × 61 voxels of 3 mm, 195
volumes, TR 2.5 s; and the laboratory's grey-matter mask on the same grid,
stored in the opposite left-right direction.

## 1. Against the laboratory's earlier code

3,131 series of 195 points were analysed one by one with the functions that the
earlier scripts called, and all at once with the functions of this toolbox, in
the same MATLAB session: 3,000 voxels drawn at random from the recording, and
131 synthetic series (white noise, autoregressive noise, random walks, a sine,
and noise rounded to whole numbers).

| Measure | Earlier function | Largest difference |
|---|---|---|
| Multiscale entropy, scales 1–5 (m = 1, r = 0.35) | `msentropy.m` (unversioned release) | 0 |
| Mean over scales | `mean` of the above | 0 |
| Slope over scales | `polyfit` on the above | 3 × 10⁻¹⁶ |
| Lempel-Ziv complexity | `signal_kolmogorov.m` with `kolmogorov.m` (S. Faul) | 0 |
| Generalised Hurst exponent | `genhurst.m` (T. Aste) on the normalised series | 0 |
| Slope of the power spectrum | `powerlawslope.m` (`pwelch` and `polyfit`) | 1 × 10⁻⁹ |

The spectral slopes ranged from −9.8 to 0.9. Their difference comes from the
logarithm of the very small power outside the pass band of the filtered data.

Time for the 3,131 series: 10.3 s with the earlier functions, 1.0 s with the
toolbox.

No earlier function for surrogates was available for comparison (the scripts
called `phaseran`, which was not found in the laboratory's code folder). `cx_surrogate`
was checked against its definition: the amplitude spectrum, mean and standard
deviation of each surrogate equal those of the series to rounding error.

## 2. MATLAB against Python

| Input | Quantity | Largest difference |
|---|---|---|
| The 3,131 series | Multiscale entropy, mean, slope, Lempel-Ziv complexity | 0 |
| | Hurst exponent | 1 × 10⁻¹⁵ |
| | Slope of the power spectrum | 2 × 10⁻¹⁰ |
| The whole recording through `cx_nifti` (55,749 mask voxels, spectrum fitted in 0.01–0.08 Hz) | Each of the 11 images, as written in single precision | 0 |

In both languages 18 voxels of the mask were NaN (constant series), in the same
places, and the images carry the transform of the data.

The z maps with surrogates cannot be compared value by value, because the two
languages draw different random numbers.

## 3. Tests shipped with the toolbox

`matlab/tests/run_tests.m` and `python/tests/test_fmricomplexity.py` check the
same reference values, written by `testdata/make_reference.py` with the Python
functions. Tolerance 10⁻⁹ relative to the largest value, unless stated.

| Group | What is checked |
|---|---|
| lzc | Reference values for both ways of forming the symbols; the example of Kaspar and Schuster (0001101001000101 has 6 words); NaN input |
| hurst | Reference values (default; q = 2 with 10 lags; integrated); no change under offset, scale and drift; white noise gives 0 as it is and 0.5 integrated; constant series |
| powerlaw | Reference values (all frequencies; a band); no change under offset, scale and drift; white noise gives 0 and the slow part of a random walk −2; empty band |
| surrogate | Reference values for given phases, odd and even length; spectrum and mean kept; the seed repeats the result |
| mse | Reference values; mean and slope against their definitions; a series too short for the wider scales (Inf and NaN) |
| maps | Reference values of four maps; zero outside the mask; NaN for a constant voxel; agreement with the single functions; z maps repeat with the seed, and a noisy sine is more regular than its surrogates; invalid input |
| mse_maps | Reference values of the seven MSE maps; a list of scale factors |
| nifti | Files written and read back; a mask stored in the opposite direction gives the same maps; a mask on another grid is refused; the spectral band needs a sampling frequency |

Results on the release:

- MATLAB R2026a: 8 groups passed with the msentropy toolbox on the path; 6
  passed and 2 skipped without it.
- Python 3.12: 8 groups passed with msentropy; 6 passed and 2 skipped without.

## 4. Speed

One desktop computer, the whole recording (55,749 voxels, 195 volumes), all
five measures.

| | MATLAB | Python with Numba |
|---|---|---|
| `cx_nifti` | 15 s | 12 s |
| With 100 surrogates for each voxel (estimated from 40 voxels) | 26 min | 20 min |

Without Numba, the Lempel-Ziv complexity of the 55,749 voxels takes about 45 s
in Python instead of under a second.

## 5. What the surrogates showed in this recording

With 100 surrogates for each of 720 voxels spread over the brain, and the
spectrum fitted in the pass band:

| Map | Mean z | SD of z | Share beyond ±2 |
|---|---|---|---|
| mse_mean | 0.06 | 1.02 | 4.4% |
| mse_slope | 0.01 | 0.99 | 4.0% |
| mse_scale01 … mse_scale05 | 0.01 to 0.08 | 1.00 to 1.03 | 4.4 to 5.8% |
| lzc | −0.26 | 0.98 | 5.8% |
| hurst | 0.13 | 1.00 | 4.6% |
| powerlaw | 0.04 | 1.02 | 5.0% |

These are the values expected when a measure is determined by the power
spectrum of the series. It is one recording and no conclusion about the method
is drawn here; the table shows what the z maps look like on typical data.

## Not checked

- Versions of MATLAB before R2026a, Python other than 3.12, macOS and Linux.
- Group analyses, and any comparison with published maps.
- Data that are not band-pass filtered.
