function [e, cmean, slope] = cx_mse(x, m, r, scales)
%CX_MSE  Multiscale entropy of BOLD series, with its mean and slope over scales.
%
%   [e, cmean, slope] = cx_mse(x)
%   [e, cmean, slope] = cx_mse(x, m, r, scales)
%
%   Needs the msentropy toolbox on the path
%   (https://github.com/accyang/msentropy).
%
%   x       vector of T points, or T-by-K matrix with one series in each
%           column
%   m       template length (default 1)
%   r       tolerance, as a fraction of the standard deviation of the series
%           (default 0.35)
%   scales  a number S for scale factors 1..S, or a list of scale factors
%           (default 5)
%
%   The defaults are those of the laboratory's resting-state fMRI studies of
%   about 200 volumes.
%
%   e       entropy, one row for each scale factor and one column for each
%           series. Inf where no template of length m+1 matched, NaN where
%           nothing can be estimated.
%   cmean   1-by-K, mean of the finite entropy values over scales (the
%           complexity index)
%   slope   1-by-K, slope of the least-squares line of entropy against scale
%           factor through the finite values; NaN with fewer than two
%
%   See also CX_MAPS, CX_LZC, CX_HURST, CX_POWERLAW.

%   Licence: see the LICENSE file.

if nargin < 2 || isempty(m), m = 1; end
if nargin < 3 || isempty(r), r = 0.35; end
if nargin < 4 || isempty(scales), scales = 5; end
if exist('msentropy', 'file') ~= 2
    error('cx:noMsentropy', ['cx_mse needs the msentropy toolbox ', ...
        '(https://github.com/accyang/msentropy) on the MATLAB path.']);
end
x = cx_columns_(x, 'x');
if isscalar(scales)
    sc = (1:scales)';
else
    sc = scales(:);
end
e = msentropy(x, m, r, sc);
e = reshape(e, numel(sc), size(x, 2));
k = size(e, 2);
cmean = nan(1, k);
slope = nan(1, k);
ok = isfinite(e);
for j = 1:k
    v = ok(:, j);
    if any(v)
        cmean(j) = mean(e(v, j));
    end
    if nnz(v) >= 2
        s = sc(v) - mean(sc(v));
        slope(j) = sum(s .* e(v, j)) / sum(s .* s);
    end
end
end
