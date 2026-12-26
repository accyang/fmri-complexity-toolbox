"""The measures on three kinds of signal, without any image file.

    python python/examples/demo_complexity.py

The multiscale entropy columns need the msentropy toolbox and are left out
without it.

Licence: see the LICENSE file.
"""
import numpy as np

from fmricomplexity import cx_hurst, cx_lzc, cx_mse, cx_powerlaw, cx_surrogate

T = 195                                           # volumes, as in a short resting-state run
rng = np.random.default_rng(1)
white = rng.standard_normal(T)                    # uncorrelated noise
slow = np.zeros(T)                                # correlated noise: slow fluctuations dominate
e = rng.standard_normal(T)
for i in range(1, T):
    slow[i] = 0.8 * slow[i - 1] + e[i]
wave = np.sin(2 * np.pi * np.arange(1, T + 1) / 20) + 0.05 * rng.standard_normal(T)   # a regular oscillation
x = np.column_stack([white, slow, wave])
names = ["white noise", "correlated noise", "sine wave"]

lzc, hurst, slope = cx_lzc(x), cx_hurst(x), cx_powerlaw(x)
try:
    mse = cx_mse(x)
except ImportError:
    mse = None
for j in range(3):
    line = "%-17s LZC %.2f   Hurst %.2f   spectral slope %5.2f" % (names[j], lzc[j], hurst[j], slope[j])
    if mse is not None:
        line += "   MSE mean %.2f, slope %5.2f" % (mse.mean[j], mse.slope[j])
    print(line)

# Is the regularity of the sine explained by its power spectrum alone?
v = cx_lzc(cx_surrogate(wave, 100, seed=2))
print("sine wave: LZC %.2f, its 100 surrogates %.2f (SD %.2f), z = %.1f"
      % (lzc[2], v.mean(), v.std(ddof=1), (lzc[2] - v.mean()) / v.std(ddof=1)))
