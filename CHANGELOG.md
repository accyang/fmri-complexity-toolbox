# Changes

## 1.0.0 — 26 December 2026

First public release. It replaces the laboratory's voxel-wise scripts
`fmri_nonlinear_nifti*.m`, `fmri_mse_*.m`, `fmri_mse_slope.m`,
`fmri_powerlaw_par.m` and their surrogate versions (2011 onwards), and the
functions they called. The Python package is new.

### Unchanged

For the same series, the values of multiscale entropy, its mean, Lempel-Ziv
complexity, the generalised Hurst exponent and the slope of the power spectrum
are those of the earlier code (see docs/VALIDATION.md).

### Changed

- **One function with options instead of one script for each analysis.** The
  earlier scripts had the mask file name, the parameters and the range of
  files written into them. `cx_nifti` takes the files and the settings as
  arguments and analyses one recording.
- **Names of the output files.** `<prefix>_mse_mean.nii`, `_mse_scale01.nii` …,
  `_mse_slope.nii`, `_lzc.nii`, `_hurst.nii`, `_powerlaw.nii`, `_sd.nii`
  (before: `CSAL_MSE_`, `CS01_MSE_` …, `SLOPE_`, `CLPZ_`, `CHURST_`, `CSD_`
  before the file name).
- **The mask is matched to the data through the two headers.** The earlier
  scripts applied the mask array as it was read, which mirrors the mask when
  the two files are stored in opposite left-right directions (see
  docs/METHODS.md, section 7).
- **Values that cannot be estimated are NaN**, not 0. The mean and the slope of
  the entropy use the finite values only; before, the slope was fitted through
  the zeros.
- **Surrogates give z, not t.** The earlier scripts stored the t statistic of
  the surrogate values against the value, which is z times the square root of
  the number of surrogates. No z map is made for the standard deviation.
- **Phase-randomised surrogates are made by the toolbox** (`cx_surrogate`); the
  earlier scripts called `phaseran`.
- **The slope of the power spectrum can be limited to a band** (`frange`).
- **The Hurst exponent can be computed on the running sum** (`integrate`).
- **Lempel-Ziv complexity can use the median** to form the symbols.
- **No toolbox is needed for the measures**, and no parallel pool: the
  functions work on all voxels at once. The earlier scripts used the NIfTI
  tools of J. Shen, `pwelch`, `regression` and `parfor`.
- **`kolmogorov.m` (S. Faul) and `genhurst.m` (T. Aste) are not included.**
  `cx_lzc` and `cx_hurst` were written anew and give the same values.
- Multiscale entropy is taken from the msentropy toolbox, version 2.0.0.

### Not carried over

Detrended fluctuation analysis and the dispersional Hurst exponent (functions
by other authors), time irreversibility, phase-coupling connectivity, the mean
frequency of empirical mode decomposition components, and the scripts for
regions of an atlas.
