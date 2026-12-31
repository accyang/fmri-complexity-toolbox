# fMRI complexity toolbox — voxel-wise complexity maps for MATLAB and Python

| | |
|---|---|
| Version | 1.0.0 |
| Released | 26 December 2026 |
| From | Laboratory of Precision Psychiatry, National Yang Ming Chiao Tung University and Taipei Veterans General Hospital — <https://precisionpsychiatry.org/> |
| Source | <https://github.com/accyang/fmri-complexity-toolbox> |
| Web page | <https://precisionpsychiatry.org/tools/fmri-complexity/> |
| Licence | BSD 3-Clause ([LICENSE](LICENSE)) |
| Cite as | See [How to cite](#how-to-cite) |

The toolbox turns a preprocessed resting-state fMRI recording into maps of the
complexity of the BOLD signal in every voxel. It is a revision of the
laboratory's scripts for its studies of brain signal complexity (for example
Yang et al., 2015), and returns the same values (see
[docs/VALIDATION.md](docs/VALIDATION.md)).

Five measures are computed, in MATLAB and in Python, with the same function
names and the same results in both:

| Measure | Function | What a high value means |
|---|---|---|
| Multiscale entropy: mean over scales, slope over scales, and each scale | `cx_mse` | Irregular at several time scales |
| Lempel-Ziv complexity | `cx_lzc` | Many different patterns of rises and falls |
| Generalised Hurst exponent | `cx_hurst` | Persistent, slowly wandering fluctuations |
| Slope of the power spectrum | `cx_powerlaw` | Near 0: flat spectrum; negative: slow fluctuations dominate |
| Standard deviation | — | Large fluctuations |

In addition, `cx_surrogate` makes phase-randomised surrogate series, with which
each value can be compared against series that have the same power spectrum.

The toolbox starts from preprocessed data. It does no preprocessing, smoothing
or group statistics.

## Functions

| Function | What it does |
|---|---|
| `cx_nifti(boldfile, maskfile, outprefix)` | Maps of a 4-D NIfTI file, written as NIfTI images |
| `cx_maps(data, mask)` | The same from arrays: 4-D data (x, y, z, time) and a 3-D mask |
| `cx_mse(x)`, `cx_lzc(x)`, `cx_hurst(x)`, `cx_powerlaw(x, fs)` | One measure of one series, or of each column of a matrix |
| `cx_surrogate(x, n)` | `n` surrogates of one series |

Time runs down the rows in both languages: a matrix or array (T, K) holds K
series of T points in its columns.

## Install

**MATLAB.** Add the `matlab` folder to the path. The measures need no MathWorks
toolbox; `cx_nifti` reads and writes NIfTI files with the Image Processing
Toolbox. The code is written for R2017b or later and was tested on R2026a.

```matlab
addpath('path/to/fmri-complexity-toolbox/matlab');
addpath('path/to/msentropy/matlab');      % for the measure 'mse'
```

**Python.** Python 3.9 or later and NumPy. Install from the toolbox folder:

```bash
pip install .              # NumPy only
pip install ".[nifti]"     # also nibabel, for cx_nifti
pip install ".[fast]"      # also Numba, which makes cx_lzc much faster
```

**Multiscale entropy** is computed by the laboratory's msentropy toolbox
(<https://github.com/accyang/msentropy>, version 2.0.0 or later). Install it as
well, or leave `'mse'` out of the measures.

## Quick start

MATLAB:

```matlab
% every map, written as sub01_mse_mean.nii, sub01_lzc.nii, ...
cx_nifti('sub01_rest.nii', 'grey_mask.nii', 'sub01');

% chosen measures; TR 2.5 s; spectrum fitted between 0.01 and 0.08 Hz
cx_nifti('sub01_rest.nii', 'grey_mask.nii', 'sub01', ...
    'measures', {'mse', 'powerlaw'}, 'fs', 1/2.5, 'frange', [0.01 0.08]);

% one series
[e, cmean, slope] = cx_mse(x);        % entropy at scales 1..5, mean, slope
c = cx_lzc(x);
```

Python:

```python
from fmricomplexity import cx_nifti, cx_mse, cx_lzc

cx_nifti("sub01_rest.nii", "grey_mask.nii", "sub01")
cx_nifti("sub01_rest.nii", "grey_mask.nii", "sub01",
         ("mse", "powerlaw"), fs=1/2.5, frange=(0.01, 0.08))

result = cx_mse(x)                    # result.entropy, result.mean, result.slope
c = cx_lzc(x)
```

`matlab/examples/demo_complexity.m` and `python/examples/demo_complexity.py`
compute the measures for white noise, 1/f-like noise and a sine, without any
image file.

## The maps

| File or field | Content |
|---|---|
| `mse_mean` | Mean sample entropy over the scale factors (the complexity index) |
| `mse_slope` | Slope of entropy against scale factor. Clearly negative: entropy falls with scale, as for uncorrelated noise |
| `mse_scale01`, `mse_scale02`, … | Sample entropy at each scale factor |
| `lzc` | Lempel-Ziv complexity |
| `hurst` | Generalised Hurst exponent |
| `powerlaw` | Slope of the power spectrum |
| `sd` | Standard deviation |
| `<name>_z` | With `surrogates`: the value compared with its surrogates |

Voxels outside the mask are 0. Voxels inside the mask whose value cannot be
estimated are NaN; that includes voxels whose series is constant.

The mask and the data must be on the same voxel grid, but they may be stored in
a different orientation (for example left-to-right against right-to-left):
`cx_nifti` matches them through the two headers. The earlier scripts did not;
see [docs/METHODS.md](docs/METHODS.md), section 7.

## Settings, and four points to decide before use

The defaults reproduce the laboratory's scripts. Report the settings you use.

| Setting | Default | Meaning |
|---|---|---|
| `m`, `r`, `scales` | 1, 0.35, 5 | Multiscale entropy: template length, tolerance, scale factors |
| `binarize` | `'diff'` | Lempel-Ziv: 1 where the signal does not fall, 0 where it falls; or `'median'` |
| `q`, `maxlag`, `integrate` | 1, 19, false | Hurst exponent: moment, largest lag, analyse the running sum |
| `fs`, `frange` | 1, all frequencies | Power spectrum: sampling frequency (1/TR) and the band that is fitted |
| `surrogates`, `seed` | 0, 0 | Number of surrogates for each voxel, and the seed of the random numbers |

1. **Band-pass filtered data and the spectral slope.** With the default, the
   line is fitted over all frequencies. If the data were band-pass filtered,
   the fit then follows the edge of the filter, not the brain signal. Set
   `frange` to the pass band (and `fs`).
2. **The Hurst exponent of a stationary signal.** With the default the series
   is analysed as it is, as the laboratory's scripts did; white noise then gives
   a value near 0, not 0.5. `integrate` analyses the running sum, which is the
   more usual convention.
3. **Lempel-Ziv complexity of short series.** The normalisation is exact only
   for long sequences. With about 200 points, random series give values a
   little above 1. Compare only series of equal length.
4. **Surrogates take time, and need care with filtered data.** Every measure
   is computed again for each surrogate of each voxel: about half an hour for
   a whole brain and 100 surrogates. See [docs/METHODS.md](docs/METHODS.md),
   section 5, before interpreting the z maps.

The definitions are in [docs/METHODS.md](docs/METHODS.md).

## Tests

```matlab
cd path/to/fmri-complexity-toolbox/matlab/tests
run_tests
```

```bash
python python/tests/test_fmricomplexity.py
```

Both check the same reference values (`testdata/reference.json`). The groups
that need msentropy, nibabel or the Image Processing Toolbox are skipped where
those are absent.

## How to cite

The laboratory's study that used these maps:

1. Yang AC, Hong CJ, Liou YJ, Huang KL, Huang CC, Liu ME, Lo MT, Huang NE, Peng
   CK, Lin CP, Tsai SJ. Decreased resting-state brain activity complexity in
   schizophrenia characterized by both increased regularity and randomness. *Hum
   Brain Mapp*. 2015;36(6):2174-2186.
   [doi:10.1002/hbm.22763](https://doi.org/10.1002/hbm.22763)

The measure you use:

2. Multiscale entropy: Costa M, Goldberger AL, Peng CK. Multiscale entropy
   analysis of complex physiologic time series. *Phys Rev Lett*.
   2002;89(6):068102.
   [doi:10.1103/PhysRevLett.89.068102](https://doi.org/10.1103/PhysRevLett.89.068102)
3. Lempel-Ziv complexity: Kaspar F, Schuster HG. Easily calculable measure for
   the complexity of spatiotemporal patterns. *Phys Rev A*. 1987;36(2):842-848.
   [doi:10.1103/PhysRevA.36.842](https://doi.org/10.1103/PhysRevA.36.842)
4. Generalised Hurst exponent: Di Matteo T, Aste T, Dacorogna MM. Long-term
   memories of developed and emerging markets: using the scaling analysis to
   characterize their stage of development. *J Bank Finance*.
   2005;29(4):827-851.
   [doi:10.1016/j.jbankfin.2004.08.004](https://doi.org/10.1016/j.jbankfin.2004.08.004)
5. Surrogate series: Theiler J, Eubank S, Longtin A, Galdrikian B, Farmer JD.
   Testing for nonlinearity in time series: the method of surrogate data.
   *Physica D*. 1992;58:77-94.
   [doi:10.1016/0167-2789(92)90102-S](https://doi.org/10.1016/0167-2789(92)90102-S)

And the toolbox, with its version, so that others can reproduce your analysis:

> Yang AC. fMRI complexity toolbox: voxel-wise complexity maps for MATLAB and
> Python, version 1.0.0. Laboratory of Precision Psychiatry, National Yang Ming
> Chiao Tung University and Taipei Veterans General Hospital; 2026.
> https://precisionpsychiatry.org/tools/

A machine-readable citation is in [CITATION.cff](CITATION.cff).

## Licence and credit

The toolbox is under the BSD 3-Clause licence (see [LICENSE](LICENSE)). All of
its code was written for this release. The earlier scripts called two functions
by other authors, which are not included: `kolmogorov.m` by Stephen Faul and
`genhurst.m` by Tomaso Aste. `cx_lzc` and `cx_hurst` compute the same values.

The software is provided as it is, without warranty. It is not a medical device
and is not intended for diagnosis or treatment.

## Contact

Questions and bug reports: <https://precisionpsychiatry.org/contact/>

## Contents

```
README.md  LICENSE  CITATION.cff  CHANGELOG.md  VERSION  pyproject.toml
docs/      METHODS.md (definitions), VALIDATION.md (checks that were made)
matlab/    the MATLAB functions, with examples/ and tests/
python/    the Python package fmricomplexity (src/), with examples/ and tests/
testdata/  reference values shared by the two sets of tests, and the script that wrote them
```
