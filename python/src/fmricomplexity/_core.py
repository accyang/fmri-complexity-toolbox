"""Complexity measures of BOLD time series, and voxel-wise maps of them.

Time runs along the first axis: a series is a vector of T points, and several
series are the columns of an array (T, K), as in the MATLAB functions.

Licence: see the LICENSE file.
"""
from collections import namedtuple

import numpy as np

from ._version import __version__

__all__ = ["cx_mse", "cx_lzc", "cx_hurst", "cx_powerlaw", "cx_surrogate", "cx_maps", "cx_nifti", "MSE"]

MSE = namedtuple("MSE", "entropy mean slope")

MEASURES = ("mse", "lzc", "hurst", "powerlaw", "sd")

_MSE_HELP = ("the measure 'mse' needs the msentropy toolbox (https://github.com/accyang/msentropy): "
             "install it, or choose other measures")


# ---------------------------------------------------------------------------
# Input handling
# ---------------------------------------------------------------------------

def _columns(x, name="x", least=4):
    """Return (array (T, K), was_vector)."""
    x = np.asarray(x, dtype=float)
    vector = x.ndim == 1
    if vector:
        x = x[:, None]
    if x.ndim != 2:
        raise ValueError(f"{name} must be a vector or an array (time, series)")
    if x.shape[0] < least:
        raise ValueError(f"{name} must have at least {least} time points")
    return x, vector


def _out(values, vector):
    return float(values[0]) if vector else values


def _zscore(x):
    """Zero mean and unit standard deviation for each column; constant or
    non-finite columns become NaN."""
    with np.errstate(invalid="ignore", divide="ignore"):
        y = x - x.mean(axis=0)
        y = y / y.std(axis=0, ddof=1)
    y[:, ~np.isfinite(y).all(axis=0)] = np.nan
    return y


def _whole(value, name, least=1):
    if isinstance(value, bool) or value != int(value) or value < least:
        raise ValueError(f"{name} must be a whole number of at least {least}")
    return int(value)


# ---------------------------------------------------------------------------
# Multiscale entropy
# ---------------------------------------------------------------------------

def _summary(entropy, scales):
    """Mean and slope over scales, from the values that could be estimated."""
    k = entropy.shape[1]
    mean = np.full(k, np.nan)
    slope = np.full(k, np.nan)
    ok = np.isfinite(entropy)
    for j in range(k):
        v = ok[:, j]
        if v.any():
            mean[j] = entropy[v, j].mean()
        if v.sum() >= 2:
            s = scales[v] - scales[v].mean()
            slope[j] = (s * entropy[v, j]).sum() / (s * s).sum()
    return mean, slope


def cx_mse(x, m=1, r=0.35, scales=5):
    """Multiscale entropy of BOLD series, with its mean and slope over scales.

    Needs the msentropy toolbox. The defaults are those of the laboratory's
    resting-state fMRI studies of about 200 volumes.

    Parameters
    ----------
    x : vector of T points, or array (T, K) with one series in each column.
    m : template length.
    r : tolerance, as a fraction of the standard deviation of the series.
    scales : a number S for scale factors 1..S, or a list of scale factors.

    Returns
    -------
    A named tuple (entropy, mean, slope).
    entropy : array (number of scales, K), or a vector for one series. Inf where
        no template of length m+1 matched, NaN where nothing can be estimated.
    mean : mean of the finite entropy values over scales (the complexity index).
    slope : slope of the least-squares line of entropy against scale factor,
        through the finite values; NaN with fewer than two of them.
    """
    try:
        from msentropy import msentropy
    except ImportError as err:
        raise ImportError(_MSE_HELP) from err
    x, vector = _columns(x)
    sc = np.arange(1, scales + 1) if np.isscalar(scales) else np.asarray(scales)
    entropy = np.asarray(msentropy(x, m, r, sc, axis=0), dtype=float).reshape(sc.size, x.shape[1])
    mean, slope = _summary(entropy, sc.astype(float))
    if vector:
        return MSE(entropy[:, 0], float(mean[0]), float(slope[0]))
    return MSE(entropy, mean, slope)


# ---------------------------------------------------------------------------
# Lempel-Ziv complexity
# ---------------------------------------------------------------------------

def _lz_words(s):
    """Number of new words that the Lempel-Ziv parsing of the symbol sequence s
    produces, by the algorithm of Kaspar and Schuster (1987)."""
    n = s.shape[0]
    c = 1
    l = 1
    i = 0
    k = 1
    kmax = 1
    while True:
        if s[i + k - 1] == s[l + k - 1]:
            k += 1
            if l + k > n:
                c += 1
                break
        else:
            if k > kmax:
                kmax = k
            i += 1
            if i == l:
                c += 1
                l += kmax
                if l + 1 > n:
                    break
                i = 0
                k = 1
                kmax = 1
            else:
                k = 1
    return c


def _lz_columns(b):
    out = np.empty(b.shape[1])
    for j in range(b.shape[1]):
        out[j] = _lz_words(b[:, j])
    return out


_LZ_FAST = None


def _lz_kernel():
    """The column loop, compiled with Numba where that is installed."""
    global _LZ_FAST
    if _LZ_FAST is None:
        try:
            from numba import njit
            words = njit(cache=True)(_lz_words)

            @njit(cache=True)
            def fast(b):
                out = np.empty(b.shape[1])
                for j in range(b.shape[1]):
                    out[j] = words(b[:, j])
                return out

            fast(np.zeros((4, 1), dtype=np.uint8))
            _LZ_FAST = fast
        except Exception:                 # Numba absent or unusable: plain Python
            _LZ_FAST = _lz_columns
    return _LZ_FAST


def cx_lzc(x, binarize="diff"):
    """Lempel-Ziv complexity of each series.

    The series is turned into a sequence of 0 and 1, the number c of new words
    in its Lempel-Ziv parsing is counted, and c is divided by n / log2(n), n
    being the length of the sequence. Values near 1 are those of a random
    sequence; lower values mean more regularity.

    Parameters
    ----------
    x : vector of T points, or array (T, K) with one series in each column.
    binarize : 'diff' (default) gives 1 where the series does not fall from one
        point to the next and 0 where it falls (T-1 symbols). 'median' gives 1
        where the series is above its median (T symbols).

    Returns
    -------
    One value for each series; NaN for a series that contains NaN or Inf.
    """
    x, vector = _columns(x)
    if binarize == "diff":
        b = np.diff(x, axis=0) >= 0
    elif binarize == "median":
        b = x > np.median(x, axis=0)
    else:
        raise ValueError("binarize must be 'diff' or 'median'")
    n = b.shape[0]
    out = _lz_kernel()(np.ascontiguousarray(b, dtype=np.uint8)) / (n / np.log2(n))
    out[~np.isfinite(x).all(axis=0)] = np.nan
    return _out(out, vector)


# ---------------------------------------------------------------------------
# Generalised Hurst exponent
# ---------------------------------------------------------------------------

def cx_hurst(x, q=1.0, maxlag=19, integrate=False):
    """Generalised Hurst exponent H(q) of each series.

    For lags tau = 1 .. maxlag the ratio K_q(tau) = <|x(t+tau) - x(t)|^q> /
    <|x(t)|^q> is formed, and H is the slope of log K_q against log tau, divided
    by q (Di Matteo, Aste and Dacorogna, 2005). The computation follows
    genhurst.m of T. Aste: increments that do not overlap, a straight line
    removed from the series taken at every tau-th point, and the average of the
    slopes fitted over lags 1..5, 1..6, ... 1..maxlag.

    Parameters
    ----------
    x : vector of T points, or array (T, K) with one series in each column.
    q : order of the moment; 1 by default.
    maxlag : largest lag, at least 5. The series needs 3 * maxlag + 1 points.
    integrate : False analyses the series as it is, as the laboratory's scripts
        did. True analyses its running sum, the usual choice for a stationary
        signal: white noise then gives a value near 0.5.

    Returns
    -------
    One value for each series; NaN for a constant series or one with NaN or Inf.
    """
    x, vector = _columns(x)
    q = float(q)
    if not q > 0:
        raise ValueError("q must be positive")
    maxlag = _whole(maxlag, "maxlag", 5)
    t, k = x.shape
    if t < 3 * maxlag + 1:
        raise ValueError(f"with maxlag {maxlag} the series must have at least {3 * maxlag + 1} points")
    z = _zscore(x)
    if integrate:
        z = np.cumsum(z, axis=0)

    logk = np.empty((maxlag, k))
    with np.errstate(invalid="ignore", divide="ignore"):
        for tau in range(1, maxlag + 1):
            v = z[::tau]                                  # the series at every tau-th point
            dv = v[1:] - v[:-1]
            n = v.shape[0]
            pos = np.arange(1.0, n + 1)[:, None]
            mx = pos.sum() / n
            sxx = (pos ** 2).sum() - n * mx ** 2
            my = v.sum(axis=0) / n
            sxy = (pos * v).sum(axis=0) - n * mx * my
            c1 = sxy / sxx
            c0 = my - c1 * mx
            num = (np.abs(dv - c1) ** q).mean(axis=0)
            den = (np.abs(v - c1 * pos - c0) ** q).mean(axis=0)
            logk[tau - 1] = np.log10(num / den)
        slopes = np.empty((maxlag - 4, k))
        for last in range(5, maxlag + 1):
            lx = np.log10(np.arange(1.0, last + 1))[:, None]
            mx = lx.mean()
            sxx = (lx ** 2).sum() - last * mx ** 2
            my = logk[:last].mean(axis=0)
            sxy = (lx * logk[:last]).sum(axis=0) - last * mx * my
            slopes[last - 5] = sxy / sxx
        out = slopes.mean(axis=0) / q
    out[~np.isfinite(out)] = np.nan
    return _out(out, vector)


# ---------------------------------------------------------------------------
# Slope of the power spectrum
# ---------------------------------------------------------------------------

def cx_powerlaw(x, fs=1.0, frange=None):
    """Slope of the power spectrum of each series in log-log coordinates.

    The series is normalised, a straight line is removed, and the periodogram
    is computed with a Hann window. A line is fitted to log power against log
    frequency; its slope is returned (negative when slow fluctuations carry
    more power; -1 for 1/f noise).

    Parameters
    ----------
    x : vector of T points, or array (T, K) with one series in each column.
    fs : sampling frequency in Hz (1 / TR). It matters only for frange.
    frange : (lowest, highest) frequency in Hz to fit, limits included. By
        default every frequency above zero is used.

    Returns
    -------
    One value for each series; NaN where fewer than two frequencies can be
    used, or for a constant series or one with NaN or Inf.
    """
    x, vector = _columns(x)
    fs = float(fs)
    if not fs > 0:
        raise ValueError("fs must be positive")
    t, k = x.shape
    z = _zscore(x)
    pos = np.arange(t, dtype=float)[:, None]
    pc = pos - pos.mean()
    z = z - z.mean(axis=0) - pc * ((pc * z).sum(axis=0) / (pc * pc).sum())      # linear detrend
    w = 0.5 * (1 - np.cos(2 * np.pi * np.arange(1, t + 1) / (t + 1)))[:, None]
    p = np.abs(np.fft.rfft(z * w, axis=0)) ** 2 / (fs * (w * w).sum())
    p[1:] *= 2
    if t % 2 == 0:
        p[-1] /= 2
    f = np.arange(t // 2 + 1) * fs / t
    use = f > 0
    if frange is not None:
        lo, hi = float(frange[0]), float(frange[1])
        if not hi > lo:
            raise ValueError("frange must be (lowest, highest) with highest > lowest")
        use &= (f >= lo) & (f <= hi)
    out = np.full(k, np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        lf = np.log(f)
        lp = np.log(p)
    for j in range(k):
        ok = use & np.isfinite(lp[:, j])
        if ok.sum() >= 2:
            a = lf[ok] - lf[ok].mean()
            out[j] = (a * lp[ok, j]).sum() / (a * a).sum()
    return _out(out, vector)


# ---------------------------------------------------------------------------
# Surrogate series
# ---------------------------------------------------------------------------

def cx_surrogate(x, n=1, seed=None, phases=None):
    """Phase-randomised surrogates of one series (Theiler et al., 1992).

    Each surrogate has the amplitude spectrum of x, and therefore its mean,
    variance and autocorrelation, with the phases of its Fourier components
    drawn at random. Structure beyond the linear correlations is destroyed.

    Parameters
    ----------
    x : vector of T points.
    n : number of surrogates.
    seed : seed of the random numbers, or a numpy.random.Generator.
    phases : array (floor((T-1)/2), n) of phases in radians to use instead of
        random ones (for repeating a result elsewhere).

    Returns
    -------
    Array (T, n), one surrogate in each column.
    """
    x = np.asarray(x, dtype=float)
    if x.ndim != 1 or x.size < 4:
        raise ValueError("x must be one series of at least 4 points")
    if not np.isfinite(x).all():
        raise ValueError("x contains NaN or Inf")
    t = x.size
    h = (t - 1) // 2
    if phases is None:
        n = _whole(n, "n")
        rng = seed if isinstance(seed, np.random.Generator) else np.random.default_rng(seed)
        phases = rng.uniform(0.0, 2 * np.pi, size=(h, n))
    else:
        phases = np.asarray(phases, dtype=float)
        if phases.ndim == 1:
            phases = phases[:, None]
        if phases.ndim != 2 or phases.shape[0] != h:
            raise ValueError(f"phases must have {h} rows for a series of {t} points")
    f = np.fft.fft(x)
    s = np.repeat(f[:, None], phases.shape[1], axis=1)
    s[1:h + 1] = np.abs(f[1:h + 1])[:, None] * np.exp(1j * phases)
    s[t - h:] = np.conj(s[1:h + 1][::-1])
    return np.real(np.fft.ifft(s, axis=0))


# ---------------------------------------------------------------------------
# Voxel-wise maps
# ---------------------------------------------------------------------------

def _table(x, measures, opt):
    """Every requested value for the columns of x: dict name -> array (K,)."""
    out = {}
    for name in measures:
        if name == "mse":
            res = cx_mse(x, opt["m"], opt["r"], opt["scales"])
            out["mse_mean"] = res.mean
            out["mse_slope"] = res.slope
            for i, s in enumerate(opt["scale_list"]):
                out["mse_scale%02d" % s] = res.entropy[i]
        elif name == "lzc":
            out["lzc"] = cx_lzc(x, opt["binarize"])
        elif name == "hurst":
            out["hurst"] = cx_hurst(x, opt["q"], opt["maxlag"], opt["integrate"])
        elif name == "powerlaw":
            out["powerlaw"] = cx_powerlaw(x, opt["fs"], opt["frange"])
        elif name == "sd":
            out["sd"] = x.std(axis=0, ddof=1)
    return out


def _names(measures, opt):
    names = []
    for name in measures:
        if name == "mse":
            names += ["mse_mean", "mse_slope"] + ["mse_scale%02d" % s for s in opt["scale_list"]]
        else:
            names.append(name)
    return names


def _options(measures, m, r, scales, fs, frange, binarize, q, maxlag, integrate, surrogates):
    if isinstance(measures, str):
        measures = (measures,)
    measures = tuple(measures)
    for name in measures:
        if name not in MEASURES:
            raise ValueError(f"unknown measure '{name}'; choose from {', '.join(MEASURES)}")
    if not measures:
        raise ValueError("no measure was requested")
    if "mse" in measures:
        try:
            import msentropy  # noqa: F401
        except ImportError as err:
            raise ImportError(_MSE_HELP) from err
    scale_list = list(range(1, scales + 1)) if np.isscalar(scales) else [int(s) for s in scales]
    if isinstance(surrogates, bool) or surrogates != int(surrogates) or surrogates < 0 or surrogates == 1:
        raise ValueError("surrogates must be 0 or a whole number of at least 2")
    return measures, dict(m=m, r=r, scales=scales, scale_list=scale_list, fs=fs, frange=frange,
                          binarize=binarize, q=q, maxlag=maxlag, integrate=integrate)


def cx_maps(data, mask, measures=MEASURES, *, m=1, r=0.35, scales=5, fs=1.0, frange=None,
            binarize="diff", q=1.0, maxlag=19, integrate=False, surrogates=0, seed=0):
    """Voxel-wise maps of complexity measures of a 4-D recording.

    Parameters
    ----------
    data : array (x, y, z, time), preprocessed.
    mask : array (x, y, z); voxels that are not zero are analysed.
    measures : any of 'mse', 'lzc', 'hurst', 'powerlaw', 'sd'. All by default.
    m, r, scales : settings of cx_mse.
    fs, frange : settings of cx_powerlaw (fs = 1 / TR).
    binarize : setting of cx_lzc.
    q, maxlag, integrate : settings of cx_hurst.
    surrogates : number of phase-randomised surrogates for each voxel, or 0 for
        none. With surrogates, a map '<name>_z' is added for every map but
        'sd': the value of the voxel minus the mean of its surrogates, divided
        by their standard deviation.
    seed : seed of the random numbers for the surrogates.

    Returns
    -------
    A dict of 3-D arrays: 'mse_mean', 'mse_slope', 'mse_scale01' ..., 'lzc',
    'hurst', 'powerlaw', 'sd', and the '_z' maps. Voxels outside the mask are
    0. Voxels inside the mask whose value cannot be estimated are NaN; that
    includes every voxel whose series is constant or holds NaN or Inf.
    """
    data = np.asarray(data)
    mask = np.asarray(mask)
    if data.ndim != 4 or mask.shape != data.shape[:3]:
        raise ValueError("data must be (x, y, z, time) and mask (x, y, z) of the same grid")
    mask = mask != 0
    if not mask.any():
        raise ValueError("the mask is empty")
    measures, opt = _options(measures, m, r, scales, fs, frange, binarize, q, maxlag, integrate, surrogates)
    x = np.asarray(data[mask], dtype=float).T                    # (time, voxels)
    if x.shape[0] < 4:
        raise ValueError("the recording must have at least 4 volumes")
    usable = np.isfinite(x).all(axis=0) & (x.std(axis=0) > 0)

    values = {name: np.full(x.shape[1], np.nan) for name in _names(measures, opt)}
    if usable.any():
        for name, v in _table(x[:, usable], measures, opt).items():
            values[name][usable] = v

    if surrogates:
        rng = np.random.default_rng(seed)
        z = {name: np.full(x.shape[1], np.nan) for name in values if name != "sd"}
        for j in np.flatnonzero(usable):
            sur = _table(cx_surrogate(x[:, j], surrogates, rng), measures, opt)
            for name, v in sur.items():
                if name == "sd":                 # the same in every surrogate
                    continue
                v = v[np.isfinite(v)]
                if v.size >= 2 and np.isfinite(values[name][j]):
                    sd = v.std(ddof=1)
                    if sd > 0:
                        z[name][j] = (values[name][j] - v.mean()) / sd
        for name, v in z.items():
            values[name + "_z"] = v

    maps = {}
    for name, v in values.items():
        vol = np.zeros(mask.shape)
        vol[mask] = v
        maps[name] = vol
    return maps


def _mask_on_grid(mask, mask_affine, data_shape, data_affine):
    """Put a mask on the voxel grid of the data.

    Two images of the same brain are often stored with a different order or
    direction of the axes, for example left-to-right against right-to-left.
    The mask is reordered when the two grids differ only by the order and
    direction of the axes and by a shift of whole voxels; for any other
    difference a ValueError is raised. Data voxels outside the mask image are
    false.
    """
    mat = np.linalg.solve(np.asarray(mask_affine, dtype=float), np.asarray(data_affine, dtype=float))
    rot, shift = mat[:3, :3], mat[:3, 3]
    rr, tr = np.rint(rot), np.rint(shift)
    if (np.abs(rot - rr) > 1e-3).any() or (np.abs(shift - tr) > 0.05).any() \
            or not (np.abs(rr).sum(axis=0) == 1).all() or not (np.abs(rr).sum(axis=1) == 1).all():
        raise ValueError("the mask is not on the voxel grid of the data (different voxel size, "
                         "rotation or position); resample the mask to the data first")
    index, inside, source = [], [], []
    for a in range(3):
        d = int(np.flatnonzero(rr[a])[0])                 # data axis that mask axis a follows
        i = (rr[a, d] * np.arange(data_shape[d]) + tr[a]).astype(np.int64)
        ok = (i >= 0) & (i <= mask.shape[a] - 1)
        i[~ok] = 0
        index.append(i)
        inside.append(ok)
        source.append(d)
    out = (mask[np.ix_(*index)] != 0) & inside[0][:, None, None] & inside[1][None, :, None] \
        & inside[2][None, None, :]
    return np.transpose(out, np.argsort(source))


def cx_nifti(boldfile, maskfile, outprefix, measures=MEASURES, **options):
    """Complexity maps of a 4-D NIfTI file, written as NIfTI images.

    One image is written for each map of cx_maps, named
    '<outprefix>_<name>.nii' (for example sub01_mse_mean.nii, sub01_lzc.nii),
    on the grid of boldfile, in single precision.

    The two files must describe the same voxel grid, but they may store its
    axes in a different order or direction (for example left-to-right against
    right-to-left): the mask is matched to the data through the orientation in
    the two headers. If the grids differ in any other way, resample the mask
    first.

    Parameters
    ----------
    boldfile : preprocessed 4-D image (x, y, z, time).
    maskfile : 3-D image of the same brain space; voxels above zero are analysed.
    outprefix : start of the names of the files that are written.
    measures, options : as in cx_maps. Without fs, the sampling frequency is
        taken from the repetition time in the header of boldfile when that is
        given in seconds or milliseconds.

    Returns
    -------
    The dict of maps, as written. Needs the nibabel package.
    """
    try:
        import nibabel as nib
    except ImportError:
        raise ImportError("cx_nifti needs nibabel: pip install nibabel") from None
    maskimg = nib.load(maskfile)
    mask = np.asarray(maskimg.dataobj).copy()
    if mask.ndim == 4 and mask.shape[3] == 1:
        mask = mask[..., 0]
    boldimg = nib.load(boldfile)
    data = np.asarray(boldimg.dataobj).copy()              # read into memory: the file is not kept open
    if data.ndim != 4 or mask.ndim != 3:
        raise ValueError("boldfile must be a 4-D image and maskfile a 3-D image")
    mask = _mask_on_grid(mask > 0, maskimg.affine, data.shape[:3], boldimg.affine)
    if not mask.any():
        raise ValueError("no voxel of maskfile lies inside boldfile")
    if "fs" not in options:
        tr = float(boldimg.header.get_zooms()[3]) if len(boldimg.header.get_zooms()) > 3 else 0.0
        unit = boldimg.header.get_xyzt_units()[1]
        if unit == "msec":
            tr /= 1000.0
        if tr > 0 and unit in ("sec", "msec"):
            options["fs"] = 1.0 / tr
        elif options.get("frange") is not None:
            raise ValueError("the header of boldfile gives no repetition time: pass fs (1 / TR in "
                             "seconds) together with frange")
    maps = cx_maps(data, mask, measures, **options)
    written = {}
    for name, vol in maps.items():
        vol = vol.astype(np.float32)
        header = boldimg.header.copy()
        header.set_data_dtype(np.float32)
        header.set_slope_inter(1, 0)
        header["descrip"] = ("%s, fMRI complexity toolbox %s" % (name, __version__)).encode("ascii")[:79]
        nib.save(nib.Nifti1Image(vol, boldimg.affine, header), "%s_%s.nii" % (outprefix, name))
        written[name] = vol
    return written
