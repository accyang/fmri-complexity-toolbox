function slope = cx_powerlaw(x, fs, varargin)
%CX_POWERLAW  Slope of the power spectrum of each series, in log-log coordinates.
%
%   slope = cx_powerlaw(x)
%   slope = cx_powerlaw(x, fs, 'frange', [f1 f2])
%
%   The series is normalised, a straight line is removed, and the
%   periodogram is computed with a Hann window. A line is fitted to log
%   power against log frequency; its slope is returned (negative when slow
%   fluctuations carry more power; -1 for 1/f noise).
%
%   x    vector of T points, or T-by-K matrix with one series in each column
%   fs   sampling frequency in Hz, 1/TR (default 1). It matters only for
%        'frange'.
%
%   Option 'frange': [lowest highest] frequency in Hz to fit, limits
%   included. By default every frequency above zero is used.
%
%   slope   1-by-K; NaN where fewer than two frequencies can be used, or for
%           a constant series or one with NaN or Inf
%
%   See also CX_MAPS, CX_MSE, CX_LZC, CX_HURST.

%   Licence: see the LICENSE file.

if nargin < 2 || isempty(fs)
    fs = 1;
end
opt = cx_options_(struct('frange', []), varargin, 'cx_powerlaw');
x = cx_columns_(x, 'x');
if ~isscalar(fs) || ~(fs > 0)
    error('cx:input', 'fs must be a positive number.');
end
[t, k] = size(x);
z = cx_zscore_(x);
pc = (0:t-1)' - (t - 1)/2;
z = z - mean(z, 1) - pc .* (sum(pc .* z, 1) / sum(pc .* pc));      % linear detrend
w = 0.5 * (1 - cos(2*pi*(1:t)'/(t + 1)));
f2 = fft(z .* w, [], 1);
nh = floor(t/2) + 1;
p = abs(f2(1:nh, :)).^2 / (fs * sum(w .* w));
p(2:end, :) = 2 * p(2:end, :);
if mod(t, 2) == 0
    p(end, :) = p(end, :) / 2;
end
f = (0:nh-1)' * fs / t;
use = f > 0;
if ~isempty(opt.frange)
    if numel(opt.frange) ~= 2 || ~(opt.frange(2) > opt.frange(1))
        error('cx:input', 'frange must be [lowest highest] with highest > lowest.');
    end
    use = use & f >= opt.frange(1) & f <= opt.frange(2);
end
lf = log(f);
lp = log(p);
slope = nan(1, k);
for j = 1:k
    ok = use & isfinite(lp(:, j));
    if nnz(ok) >= 2
        a = lf(ok) - mean(lf(ok));
        slope(j) = sum(a .* lp(ok, j)) / sum(a .* a);
    end
end
end
