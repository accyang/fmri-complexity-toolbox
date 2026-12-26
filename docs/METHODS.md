# Methods

What each function computes, the choices built into it, and where it differs
from the laboratory's earlier scripts. Report these choices with your results.

Notation: a series x of T points; for resting-state fMRI, one voxel's BOLD
signal after preprocessing.

## 1. Multiscale entropy (`cx_mse`)

Computed by the msentropy toolbox, following Costa, Goldberger and Peng (2002,
2005):

1. The series is normalised to zero mean and unit standard deviation.
2. For each scale factor τ, the series is coarse-grained by averaging
   consecutive windows of τ points that do not overlap.
3. Sample entropy (Richman and Moorman, 2000) with template length m and
   tolerance r is computed for each coarse-grained series. The tolerance is not
   rescaled: it stays r times the standard deviation of the original series.

Defaults m = 1, r = 0.35 and scale factors 1 to 5 are those of the laboratory's
studies of recordings of about 200 volumes (Yang et al., 2015; Hager et al.,
2017). Yang et al. (2018) examined how m and r affect the estimate in such
short series.

Two summaries are returned:

- **Mean**: the mean of the entropy over the scale factors.
- **Slope**: the slope of the least-squares line of entropy against scale
  factor. A profile that starts high and falls (negative slope) is that of
  uncorrelated randomness; a profile that is low at every scale is that of
  regularity (Yang et al., 2015).

Entropy is Inf where no pair of templates of length m+1 matched, and NaN where
nothing can be estimated. Both summaries use the finite values only.

Difference from the earlier scripts: they stored such values as 0 in the maps,
and the slope was then fitted through those zeros. With 195 points, m = 1 and
r = 0.35 the case did not occur in the recording used for validation.

## 2. Lempel-Ziv complexity (`cx_lzc`)

1. The series is turned into a sequence of n symbols 0 and 1.
   - `'diff'` (default, as in the earlier scripts): symbol i is 1 if
     x(i+1) − x(i) ≥ 0 and 0 otherwise, so n = T − 1. It encodes rises and
     falls and ignores their size.
   - `'median'`: symbol i is 1 if x(i) is above the median, so n = T.
2. The sequence is parsed from left to right into words, each the shortest
   that has not occurred before (Lempel and Ziv, 1976); their number c is
   counted with the algorithm of Kaspar and Schuster (1987).
3. The result is c / (n / log2 n).

For a long random sequence the result tends to 1. For short sequences the
normalisation falls short: random series of 195 points give about 1.0 to 1.2.
Values are comparable only between series of the same length.

## 3. Generalised Hurst exponent (`cx_hurst`)

The method of Di Matteo, Aste and Dacorogna (2005) measures how the q-th moment
of the increments grows with the lag τ:

    K_q(τ) = <|x(t+τ) − x(t)|^q> / <|x(t)|^q>  ~  τ^(q·H(q))

The computation follows `genhurst.m` of T. Aste, which the earlier scripts
called:

1. The series is normalised (optionally followed by a running sum; see below).
2. For each lag τ = 1 … `maxlag`, the series is taken at every τ-th point,
   v = x(1), x(1+τ), x(1+2τ), … The increments are the differences of
   consecutive points of v. A straight line fitted to v is removed from v, and
   its slope from the increments. K_q(τ) is the mean of |increment|^q divided
   by the mean of |v|^q.
3. A line is fitted to log10 K_q against log10 τ over the lags 1 … L, for each
   L from 5 to `maxlag`. H is the mean of these slopes, divided by q.

Because of the line removed in step 2, the result does not change when a
constant or a linear drift is added to the series, or when it is rescaled.

**What is analysed.** The method was designed for series that wander, such as
prices: a random walk gives H near 0.5. A stationary signal, such as white
noise or a band-pass filtered BOLD series, is the increment of such a walk, and
analysed as it is gives values near 0. The earlier scripts analysed the BOLD
series as it is, and that is the default. With `integrate`, the running sum of
the normalised series is analysed; white noise then gives 0.5, and the values
can be compared with Hurst exponents from other methods. The two versions are
related but are different quantities (rank correlation 0.76 over the grey
matter of the recording used for validation; medians 0.19 and 0.51). Say which
one you used.

With 195 points and `maxlag` 19, the largest lag leaves only eleven points.
The estimate is correspondingly noisy.

## 4. Slope of the power spectrum (`cx_powerlaw`)

1. The series is normalised and a straight line is removed.
2. It is multiplied by a Hann window, w(k) = 0.5·(1 − cos(2πk/(T+1))),
   k = 1 … T, and the periodogram is computed (one-sided).
3. A line is fitted by least squares to the natural logarithm of power against
   the natural logarithm of frequency, over the frequencies above zero, or over
   `frange` if that is given. Its slope is returned.

White noise gives 0, 1/f noise −1, and the slow part of a random walk −2.

**Band-pass filtered data.** A filter removes almost all power outside its
pass band, so a line fitted across all frequencies describes the filter. In
the band-pass filtered recording (0.01–0.08 Hz) used for validation, the median
slope over grey matter was −7.5 with the default and −0.2 with
`frange` = 0.01–0.08 Hz. Set `frange` to the pass band, and note that few
frequencies then remain: 35 for 195 volumes at TR 2.5 s.

## 5. Surrogate series (`cx_surrogate`, option `surrogates`)

A surrogate keeps the amplitude of every Fourier component of the series and
replaces its phase by a random one, uniform between 0 and 2π (Theiler et al.,
1992). The mean and, for an even number of points, the component at the
highest frequency are kept. The surrogate has the same power spectrum, and
hence the same autocorrelation, as the series, but no other structure.

With `surrogates` = N, each measure is also computed for N surrogates of each
voxel, and a map of

    z = (value − mean of the surrogate values) / (their standard deviation)

is added. A z far from 0 says that the value is not explained by the power
spectrum alone. z is not computed where fewer than two surrogate values are
finite or where they are all equal.

Points to keep in mind:

- The standard deviation of each surrogate equals that of the series. No z
  map is made for it.
- The power spectrum is the same too; `powerlaw_z` differs from 0 only through
  the window and the detrending.
- Phase randomisation assumes that the series can be continued periodically. A
  mismatch between its two ends adds spurious high frequencies to the
  surrogates. In band-pass filtered data this shows where a measure looks at
  the filtered-out frequencies: in the recording used for validation, the z of
  the spectral slope fitted over all frequencies averaged −35 in a block of 50
  voxels, and 0.0 when the fit was limited to the pass band.
- In that recording, with 100 surrogates for each of 720 voxels spread over
  the brain, the z values of every measure had a mean between −0.3 and 0.1 and
  a standard deviation of 1.0, and 4 to 6% lay beyond ±2: what is expected if
  the measures reflect the power spectrum alone. This is one recording; it is
  reported so that users know what size of z to expect.
- The random numbers of MATLAB and of NumPy differ, so the z maps of the two
  languages agree statistically, not value by value. Within one language, a
  seed repeats the result.

Difference from the earlier scripts: they stored the t statistic of a
one-sample t test of the surrogate values against the value, with its sign
reversed. That statistic equals z·√N: it grows with the number of surrogates.
Multiply the z map by √N if you need the earlier quantity.

## 6. Maps (`cx_maps`)

Every voxel of the mask is analysed on its own. A voxel whose series is
constant, or contains NaN or Inf, is NaN in every map. The standard deviation
uses T − 1 in the denominator.

## 7. NIfTI files (`cx_nifti`)

The maps are written on the grid of the data, in single precision.

**Orientation of the mask.** Two images of the same brain can be stored with
their axes in a different order or direction; each header says which. In the
recordings used for validation the data are stored right-to-left and the
grey-matter mask left-to-right. `cx_nifti` compares the two headers and
reorders the mask. If the grids differ in voxel size, rotation or by part of a
voxel, it stops with an error: resample the mask first.

The earlier scripts applied the mask array as it was read. With files stored in
opposite directions, that analyses the mirror image of the mask. A grey-matter
mask is nearly symmetric, so most voxels are still inside it, and the values of
those voxels are unaffected; but voxels near the edge of the mask are lost on
one side and added on the other. For the mask and recording used for
validation, 94.7% of the 55,749 mask voxels are in both versions and 2,927 are
exchanged.

**Sampling frequency.** Without `fs`, the repetition time is read from the
header if it is given in seconds or milliseconds. Many preprocessed files do
not carry it. Then pass `fs` yourself; `cx_nifti` refuses `frange` without a
sampling frequency.

## Not included

These were among the laboratory's voxel-wise scripts and are not part of this
toolbox: detrended fluctuation analysis and the dispersional Hurst exponent
(both by other authors), time irreversibility, phase-coupling connectivity, and
the mean frequency of empirical mode decomposition components.

## References

- Costa M, Goldberger AL, Peng CK. Multiscale entropy analysis of complex
  physiologic time series. *Phys Rev Lett*. 2002;89(6):068102.
  [doi:10.1103/PhysRevLett.89.068102](https://doi.org/10.1103/PhysRevLett.89.068102)
- Costa M, Goldberger AL, Peng CK. Multiscale entropy analysis of biological
  signals. *Phys Rev E*. 2005;71(2):021906.
  [doi:10.1103/PhysRevE.71.021906](https://doi.org/10.1103/PhysRevE.71.021906)
- Di Matteo T, Aste T, Dacorogna MM. Long-term memories of developed and
  emerging markets: using the scaling analysis to characterize their stage of
  development. *J Bank Finance*. 2005;29(4):827-851.
  [doi:10.1016/j.jbankfin.2004.08.004](https://doi.org/10.1016/j.jbankfin.2004.08.004)
- Hager B, Yang AC, Brady R, et al. Neural complexity as a potential
  translational biomarker for psychosis. *J Affect Disord*. 2017;216:89-99.
  [doi:10.1016/j.jad.2016.10.016](https://doi.org/10.1016/j.jad.2016.10.016)
- Kaspar F, Schuster HG. Easily calculable measure for the complexity of
  spatiotemporal patterns. *Phys Rev A*. 1987;36(2):842-848.
  [doi:10.1103/PhysRevA.36.842](https://doi.org/10.1103/PhysRevA.36.842)
- Lempel A, Ziv J. On the complexity of finite sequences. *IEEE Trans Inf
  Theory*. 1976;22(1):75-81.
  [doi:10.1109/TIT.1976.1055501](https://doi.org/10.1109/TIT.1976.1055501)
- Richman JS, Moorman JR. Physiological time-series analysis using approximate
  entropy and sample entropy. *Am J Physiol Heart Circ Physiol*.
  2000;278(6):H2039-H2049.
  [doi:10.1152/ajpheart.2000.278.6.H2039](https://doi.org/10.1152/ajpheart.2000.278.6.H2039)
- Theiler J, Eubank S, Longtin A, Galdrikian B, Farmer JD. Testing for
  nonlinearity in time series: the method of surrogate data. *Physica D*.
  1992;58:77-94.
  [doi:10.1016/0167-2789(92)90102-S](https://doi.org/10.1016/0167-2789(92)90102-S)
- Yang AC, Hong CJ, Liou YJ, et al. Decreased resting-state brain activity
  complexity in schizophrenia characterized by both increased regularity and
  randomness. *Hum Brain Mapp*. 2015;36(6):2174-2186.
  [doi:10.1002/hbm.22763](https://doi.org/10.1002/hbm.22763)
- Yang AC, Tsai SJ, Lin CP, Peng CK. A strategy to reduce bias of entropy
  estimates in resting-state fMRI signals. *Front Neurosci*. 2018;12:398.
  [doi:10.3389/fnins.2018.00398](https://doi.org/10.3389/fnins.2018.00398)
