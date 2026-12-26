"""Write reference.json, the values that the MATLAB and the Python tests check.

    python testdata/make_reference.py

The values are computed with the Python functions of this toolbox. The block
"mse" needs the msentropy toolbox; without it, that block keeps its previous
values.

Licence: see the LICENSE file.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "python", "src"))
import fmricomplexity as F  # noqa: E402


def lists(a):
    a = np.asarray(a, dtype=float)
    assert np.isfinite(a).all()
    return a.tolist()


def coded(a):
    """Values that may be NaN or Inf: v holds the finite values (0 elsewhere), and
    c is 0 for a finite value, 1 for NaN, 2 for Inf."""
    a = np.asarray(a, dtype=float).ravel()
    return {"v": np.where(np.isfinite(a), a, 0.0).tolist(), "c": (np.isnan(a) + 2 * np.isinf(a)).astype(int).tolist()}


def main():
    rng = np.random.default_rng(20261226)
    t = 150
    white = rng.standard_normal(t)
    ar = np.zeros(t)
    e = rng.standard_normal(t)
    for i in range(1, t):
        ar[i] = 0.8 * ar[i - 1] + e[i]
    series = np.column_stack([
        white,                                               # white noise
        ar,                                                  # autoregressive noise
        np.cumsum(rng.standard_normal(t)),                   # random walk
        np.sin(2 * np.pi * np.arange(t) / 20) + 0.05 * rng.standard_normal(t),
        np.round(2 * rng.standard_normal(t)),                # few distinct values
        100 + 3 * ar + 0.02 * np.arange(t),                  # offset, scale and drift
    ])
    ref = {"note": "Reference values of the fMRI complexity toolbox %s; see make_reference.py" % F.__version__,
           "series": lists(series.T)}
    ref["lzc"] = {"diff": lists(F.cx_lzc(series)), "median": lists(F.cx_lzc(series, "median"))}
    ref["hurst"] = {"default": lists(F.cx_hurst(series)), "q2_lag10": lists(F.cx_hurst(series, 2, 10)),
                    "integrate": lists(F.cx_hurst(series, integrate=True))}
    ref["powerlaw"] = {"default": lists(F.cx_powerlaw(series)),
                       "band": lists(F.cx_powerlaw(series, 0.5, (0.02, 0.15)))}
    phases = rng.uniform(0, 2 * np.pi, size=((t - 1) // 2, 2))
    ref["surrogate"] = {"phases": lists(phases.T), "odd": lists(F.cx_surrogate(series[:, 1], phases=phases).T),
                        "even": lists(F.cx_surrogate(series[:-1, 1], phases=phases[:(t - 2) // 2]).T)}

    # a small recording: 3 x 2 x 2 voxels, the six series and six mixtures of them
    data = np.zeros((3, 2, 2, t))
    mix = rng.standard_normal((6, 6))
    for i, idx in enumerate(np.ndindex(3, 2, 2)):
        data[idx] = series[:, i] if i < 6 else series @ mix[i - 6]
    data[2, 1, 1] = 5.0                                      # a constant voxel
    mask = np.ones((3, 2, 2))
    mask[0, 0, 1] = 0
    ref["volume"] = {"data": lists(data.reshape(-1, t)), "shape": [3, 2, 2, t], "mask": lists(mask.reshape(-1))}
    maps = F.cx_maps(data, mask, ("lzc", "hurst", "powerlaw", "sd"), fs=0.5, frange=(0.02, 0.15))
    ref["maps"] = {k: coded(v) for k, v in maps.items()}

    try:
        res = F.cx_mse(series)
    except ImportError:
        print("msentropy not found: block mse keeps its previous values")
        ref["mse"] = json.load(open(os.path.join(HERE, "reference.json"), encoding="utf-8"))["mse"]
    else:
        short = F.cx_mse(series[:40], 2, 0.15, [1, 3, 6])
        m2 = F.cx_maps(data, mask, ("mse",))
        ref["mse"] = {"entropy": lists(res.entropy), "mean": lists(res.mean), "slope": lists(res.slope),
                      "short_entropy": coded(short.entropy), "short_mean": coded(short.mean),
                      "short_slope": coded(short.slope), "maps": {k: coded(v) for k, v in m2.items()}}

    out = os.path.join(HERE, "reference.json")
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(ref, fh, separators=(",", ":"))
        fh.write("\n")
    print("wrote", out, os.path.getsize(out), "bytes")


if __name__ == "__main__":
    main()
