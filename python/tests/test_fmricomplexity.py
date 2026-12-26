"""Tests of the fMRI complexity toolbox.

    python python/tests/test_fmricomplexity.py     (or: python -m pytest python/tests)

The values in testdata/reference.json are also checked by the MATLAB tests.
Groups that need msentropy or nibabel are skipped where those are absent.

Licence: see the LICENSE file.
"""
import json
import os
import shutil
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
try:
    import fmricomplexity as F
except ImportError:                      # not installed: use the source folder
    sys.path.insert(0, os.path.join(HERE, "..", "src"))
    import fmricomplexity as F

with open(os.path.join(HERE, "..", "..", "testdata", "reference.json"), encoding="utf-8") as fh:
    REF = json.load(fh)
S = np.array(REF["series"]).T                                 # (time, series)
T = S.shape[0]
SHAPE = REF["volume"]["shape"]
DATA = np.array(REF["volume"]["data"]).reshape(SHAPE)
MASK = np.array(REF["volume"]["mask"]).reshape(SHAPE[:3])


def close(a, b, tol=1e-9):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    assert a.shape == b.shape, (a.shape, b.shape)
    assert np.array_equal(np.isnan(a), np.isnan(b)), "NaN in different places"
    assert np.array_equal(np.isinf(a), np.isinf(b)), "Inf in different places"
    ok = np.isfinite(b)
    if ok.any():
        worst = float(np.max(np.abs(a[ok] - b[ok])))
        scale = max(1.0, float(np.max(np.abs(b[ok]))))
        assert worst <= tol * scale, f"difference {worst:.3g}, allowed {tol * scale:.3g}"


def decode(d):
    v = np.array(d["v"], dtype=float)
    c = np.array(d["c"])
    v[c == 1] = np.nan
    v[c == 2] = np.inf
    return v


def raises(kind, call, *args, **kwargs):
    try:
        call(*args, **kwargs)
    except kind:
        return
    raise AssertionError(f"{call.__name__} did not raise {kind.__name__}")


def have(module):
    try:
        __import__(module)
        return True
    except ImportError:
        return False


def test_lzc():
    close(F.cx_lzc(S), REF["lzc"]["diff"])
    close(F.cx_lzc(S, "median"), REF["lzc"]["median"])
    assert isinstance(F.cx_lzc(S[:, 0]), float)
    close(F.cx_lzc(S[:, 0]), REF["lzc"]["diff"][0])
    # the example of Kaspar and Schuster (1987): 0001101001000101 has 6 words
    seq = np.array([int(ch) for ch in "0001101001000101"], dtype=float)
    close(F.cx_lzc(seq, "median"), 6 / (16 / np.log2(16)), 1e-12)
    close(F.cx_lzc(np.tile([0.0, 1.0], 8), "median"), 3 / 4, 1e-12)          # 0.1.0101...: 3 words
    bad = S.copy()
    bad[3, 1] = np.nan
    out = F.cx_lzc(bad)
    assert np.isnan(out[1]) and np.isfinite(np.delete(out, 1)).all()
    raises(ValueError, F.cx_lzc, S, "mean")
    raises(ValueError, F.cx_lzc, S[:3])


def test_hurst():
    close(F.cx_hurst(S), REF["hurst"]["default"])
    close(F.cx_hurst(S, 2, 10), REF["hurst"]["q2_lag10"])
    close(F.cx_hurst(S, integrate=True), REF["hurst"]["integrate"])
    close(F.cx_hurst(S[:, 5]), F.cx_hurst(S[:, 1]), 1e-9)       # offset, scale and drift do not matter
    const = S.copy()
    const[:, 2] = 4.0
    out = F.cx_hurst(const)
    assert np.isnan(out[2]) and np.isfinite(np.delete(out, 2)).all()
    rng = np.random.default_rng(5)
    w = rng.standard_normal((2000, 20))
    assert abs(np.mean(F.cx_hurst(w, integrate=True)) - 0.5) < 0.05     # white noise, integrated
    assert abs(np.mean(F.cx_hurst(w))) < 0.05                           # white noise as it is
    raises(ValueError, F.cx_hurst, S, 1, 4)
    raises(ValueError, F.cx_hurst, S[:40])
    raises(ValueError, F.cx_hurst, S, 0)


def test_powerlaw():
    close(F.cx_powerlaw(S), REF["powerlaw"]["default"])
    close(F.cx_powerlaw(S, 0.5, (0.02, 0.15)), REF["powerlaw"]["band"])
    close(F.cx_powerlaw(S[:, 5]), F.cx_powerlaw(S[:, 1]), 1e-9)
    close(F.cx_powerlaw(S, 3.0), F.cx_powerlaw(S, 1.0), 1e-9)   # fs alone does not change the slope
    rng = np.random.default_rng(6)
    w = rng.standard_normal((4096, 20))
    assert abs(np.mean(F.cx_powerlaw(w))) < 0.1                         # white noise: flat
    walk = F.cx_powerlaw(np.cumsum(w, axis=0), 1.0, (0.001, 0.1))
    assert abs(np.mean(walk) + 2) < 0.15                                # random walk, slow part: -2
    assert np.isnan(F.cx_powerlaw(S[:, 0], 0.5, (0.2, 0.2001)))         # no frequency in the range
    raises(ValueError, F.cx_powerlaw, S, 0.5, (0.2, 0.1))
    raises(ValueError, F.cx_powerlaw, S, 0)


def test_surrogate():
    ph = np.array(REF["surrogate"]["phases"]).T
    x = S[:, 1]
    s = F.cx_surrogate(x, phases=ph)
    close(s, np.array(REF["surrogate"]["odd"]).T)
    close(F.cx_surrogate(x[:-1], phases=ph[:(T - 2) // 2]), np.array(REF["surrogate"]["even"]).T)
    for series in (x, x[:-1]):
        r = F.cx_surrogate(series, 7, seed=4)
        assert r.shape == (series.size, 7)
        close(np.abs(np.fft.fft(r, axis=0)), np.repeat(np.abs(np.fft.fft(series))[:, None], 7, axis=1), 1e-10)
        close(r.mean(axis=0), np.full(7, series.mean()), 1e-10)
    close(F.cx_surrogate(x, 3, seed=11), F.cx_surrogate(x, 3, seed=11), 0)
    assert np.abs(F.cx_surrogate(x, 1, seed=11) - F.cx_surrogate(x, 1, seed=12)).max() > 0.1
    assert np.abs(s[:, 0] - x).max() > 0.1
    bad = x.copy()
    bad[0] = np.inf
    raises(ValueError, F.cx_surrogate, bad)
    raises(ValueError, F.cx_surrogate, x, phases=ph[:-1])
    raises(ValueError, F.cx_surrogate, S)


def test_mse():
    if not have("msentropy"):
        return "skipped: msentropy is not installed"
    r = F.cx_mse(S)
    close(r.entropy, REF["mse"]["entropy"])
    close(r.mean, REF["mse"]["mean"])
    close(r.slope, REF["mse"]["slope"])
    close(r.mean, r.entropy.mean(axis=0), 1e-12)
    line = np.polyfit(np.arange(1.0, 6), r.entropy, 1)[0]
    close(r.slope, line, 1e-10)
    one = F.cx_mse(S[:, 2])
    assert one.entropy.shape == (5,) and isinstance(one.mean, float)
    close(one.entropy, r.entropy[:, 2], 0)
    short = F.cx_mse(S[:40], 2, 0.15, [1, 3, 6])                 # too short for the wider scales
    close(short.entropy.ravel(), decode(REF["mse"]["short_entropy"]))
    close(short.mean, decode(REF["mse"]["short_mean"]))
    close(short.slope, decode(REF["mse"]["short_slope"]))
    assert not np.isfinite(short.entropy[1:]).any() and np.isnan(short.slope).all()


def test_maps():
    maps = F.cx_maps(DATA, MASK, ("lzc", "hurst", "powerlaw", "sd"), fs=0.5, frange=(0.02, 0.15))
    assert sorted(maps) == ["hurst", "lzc", "powerlaw", "sd"]
    for name, vol in maps.items():
        assert vol.shape == tuple(SHAPE[:3])
        close(vol.ravel(), decode(REF["maps"][name]))
        assert vol[0, 0, 1] == 0                                  # outside the mask
        assert np.isnan(vol[2, 1, 1])                             # the constant voxel
    close(maps["lzc"][1, 0, 0], F.cx_lzc(DATA[1, 0, 0]), 0)
    close(maps["sd"][0, 1, 0], np.std(DATA[0, 1, 0], ddof=1), 1e-12)
    close(maps["powerlaw"][0, 0, 0], F.cx_powerlaw(DATA[0, 0, 0], 0.5, (0.02, 0.15)), 0)
    one = F.cx_maps(DATA, MASK, "lzc")
    close(one["lzc"], maps["lzc"], 0)
    z = F.cx_maps(DATA, MASK, ("lzc", "hurst", "sd"), surrogates=30, seed=2)
    assert sorted(z) == ["hurst", "hurst_z", "lzc", "lzc_z", "sd"]      # no z map for sd
    close(z["lzc"], maps["lzc"], 0)
    inside = (MASK != 0) & ~np.isnan(maps["lzc"])
    assert np.isfinite(z["lzc_z"][inside]).all() and np.abs(z["lzc_z"][inside]).max() < 20
    assert z["hurst_z"][0, 0, 1] == 0 and np.isnan(z["hurst_z"][2, 1, 1])
    close(F.cx_maps(DATA, MASK, ("lzc", "hurst", "sd"), surrogates=30, seed=2)["hurst_z"], z["hurst_z"], 0)
    # the sine with little noise is more regular than its surrogates, which share its spectrum
    assert z["lzc_z"][0, 1, 1] < 0
    raises(ValueError, F.cx_maps, DATA, MASK[:2], "lzc")
    raises(ValueError, F.cx_maps, DATA, np.zeros(SHAPE[:3]), "lzc")
    raises(ValueError, F.cx_maps, DATA, MASK, ("lzc", "entropy"))
    raises(ValueError, F.cx_maps, DATA, MASK, "lzc", surrogates=1)
    raises(ValueError, F.cx_maps, DATA[..., 0], MASK, "lzc")


def test_mse_maps():
    if not have("msentropy"):
        return "skipped: msentropy is not installed"
    maps = F.cx_maps(DATA, MASK, "mse")
    assert sorted(maps) == ["mse_mean", "mse_scale01", "mse_scale02", "mse_scale03", "mse_scale04",
                            "mse_scale05", "mse_slope"]
    for name, vol in maps.items():
        close(vol.ravel(), decode(REF["mse"]["maps"][name]))
    allm = F.cx_maps(DATA, MASK)
    assert len(allm) == 11
    close(allm["mse_mean"], maps["mse_mean"], 0)
    close(F.cx_maps(DATA, MASK, "mse", scales=[2, 4])["mse_scale04"], maps["mse_scale04"], 0)


def test_nifti():
    if not have("nibabel"):
        return "skipped: nibabel is not installed"
    import nibabel as nib
    aff = np.array([[3.0, 0, 0, -90], [0, 3, 0, -126], [0, 0, 3, -72], [0, 0, 0, 1]])
    flip = aff.copy()                                            # the same grid, stored right to left
    flip[0, 0] = -3.0
    flip[0, 3] = -90 + 3.0 * (SHAPE[0] - 1)
    want = F.cx_maps(DATA, MASK, ("lzc", "hurst", "sd"))
    tmp = tempfile.mkdtemp()
    try:
        bold = os.path.join(tmp, "bold.nii")
        nib.save(nib.Nifti1Image(DATA.astype(np.float32), aff), bold)
        same = os.path.join(tmp, "mask_same.nii")
        nib.save(nib.Nifti1Image(MASK.astype(np.uint8), aff), same)
        flipped = os.path.join(tmp, "mask_flipped.nii")
        nib.save(nib.Nifti1Image(MASK[::-1].astype(np.uint8), flip), flipped)
        other = os.path.join(tmp, "mask_other.nii")
        nib.save(nib.Nifti1Image(MASK.astype(np.uint8), np.diag([2.0, 2, 2, 1])), other)
        data32 = np.asarray(nib.load(bold).dataobj).copy()           # a copy: the file is not kept open
        want = F.cx_maps(data32, MASK, ("lzc", "hurst", "sd"))
        for maskfile, tag in ((same, "a"), (flipped, "b")):
            got = F.cx_nifti(bold, maskfile, os.path.join(tmp, tag), ("lzc", "hurst", "sd"))
            assert sorted(got) == ["hurst", "lzc", "sd"]
            for name in got:
                img = nib.load(os.path.join(tmp, "%s_%s.nii" % (tag, name)))
                vol = np.asarray(img.dataobj).copy()
                assert img.get_data_dtype() == np.float32 and np.allclose(img.affine, aff)
                close(vol, want[name].astype(np.float32), 0)
                close(got[name], vol, 0)
                del img
        raises(ValueError, F.cx_nifti, bold, other, os.path.join(tmp, "c"), "lzc")
        raises(ValueError, F.cx_nifti, bold, same, os.path.join(tmp, "d"), "powerlaw", frange=(0.01, 0.1))
        ok = F.cx_nifti(bold, same, os.path.join(tmp, "e"), "powerlaw", fs=0.5, frange=(0.02, 0.15))
        close(ok["powerlaw"], F.cx_maps(data32, MASK, "powerlaw", fs=0.5, frange=(0.02, 0.15))["powerlaw"].astype(np.float32), 0)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


TESTS = [test_lzc, test_hurst, test_powerlaw, test_surrogate, test_mse, test_maps, test_mse_maps, test_nifti]


def main():
    passed = failed = skipped = 0
    for test in TESTS:
        try:
            note = test()
        except Exception as err:      # noqa: BLE001
            failed += 1
            print(f"FAIL  {test.__name__}: {type(err).__name__}: {err}")
            continue
        if note:
            skipped += 1
            print(f"skip  {test.__name__} ({note})")
        else:
            passed += 1
            print(f"pass  {test.__name__}")
    print(f"{passed} passed, {failed} failed, {skipped} skipped (fmricomplexity {F.__version__})")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
