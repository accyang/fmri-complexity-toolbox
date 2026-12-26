"""fMRI complexity toolbox: complexity measures of BOLD time series and
voxel-wise maps of them.

    from fmricomplexity import cx_nifti
    cx_nifti("sub01_rest.nii", "grey_mask.nii", "sub01")

Licence: see the LICENSE file.
"""
from ._core import MSE, cx_hurst, cx_lzc, cx_maps, cx_mse, cx_nifti, cx_powerlaw, cx_surrogate
from ._version import __version__

__all__ = ["cx_mse", "cx_lzc", "cx_hurst", "cx_powerlaw", "cx_surrogate", "cx_maps", "cx_nifti",
           "MSE", "__version__"]
