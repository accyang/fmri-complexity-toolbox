function h = cx_hurst(x, varargin)
%CX_HURST  Generalised Hurst exponent H(q) of each series.
%
%   h = cx_hurst(x)
%   h = cx_hurst(x, 'q', 1, 'maxlag', 19, 'integrate', false)
%
%   For lags tau = 1 .. maxlag the ratio
%       K_q(tau) = <|x(t+tau) - x(t)|^q> / <|x(t)|^q>
%   is formed, and H is the slope of log K_q against log tau, divided by q
%   (Di Matteo, Aste and Dacorogna, 2005). The computation follows genhurst.m
%   of T. Aste: increments that do not overlap, a straight line removed from
%   the series taken at every tau-th point, and the average of the slopes
%   fitted over lags 1..5, 1..6, ... 1..maxlag.
%
%   x   vector of T points, or T-by-K matrix with one series in each column
%
%   Options:
%   'q'          order of the moment (default 1)
%   'maxlag'     largest lag, at least 5 (default 19). The series needs
%                3*maxlag + 1 points.
%   'integrate'  false (default) analyses the series as it is, as the
%                laboratory's scripts did. true analyses its running sum,
%                the usual choice for a stationary signal: white noise then
%                gives a value near 0.5.
%
%   h   1-by-K; NaN for a constant series or one with NaN or Inf
%
%   See also CX_MAPS, CX_MSE, CX_LZC, CX_POWERLAW.

%   Licence: see the LICENSE file.

opt = cx_options_(struct('q', 1, 'maxlag', 19, 'integrate', false), varargin, 'cx_hurst');
x = cx_columns_(x, 'x');
q = opt.q;
maxlag = opt.maxlag;
if ~isscalar(q) || ~(q > 0)
    error('cx:input', 'q must be a positive number.');
end
if ~isscalar(maxlag) || maxlag ~= fix(maxlag) || maxlag < 5
    error('cx:input', 'maxlag must be a whole number of at least 5.');
end
[t, k] = size(x);
if t < 3*maxlag + 1
    error('cx:input', 'With maxlag %d the series must have at least %d points.', maxlag, 3*maxlag + 1);
end
z = cx_zscore_(x);
if opt.integrate
    z = cumsum(z, 1);
end

logk = zeros(maxlag, k);
for tau = 1:maxlag
    v = z(1:tau:t, :);                   % the series at every tau-th point
    dv = v(2:end, :) - v(1:end-1, :);
    n = size(v, 1);
    pos = (1:n)';
    mx = sum(pos) / n;
    sxx = sum(pos.^2) - n*mx^2;
    my = sum(v, 1) / n;
    sxy = sum(pos .* v, 1) - n*mx*my;
    c1 = sxy / sxx;
    c0 = my - c1*mx;
    num = mean(abs(dv - c1).^q, 1);
    den = mean(abs(v - pos*c1 - c0).^q, 1);
    logk(tau, :) = log10(num ./ den);
end
slopes = zeros(maxlag - 4, k);
for last = 5:maxlag
    lx = log10((1:last)');
    mx = mean(lx);
    sxx = sum(lx.^2) - last*mx^2;
    my = mean(logk(1:last, :), 1);
    sxy = sum(lx .* logk(1:last, :), 1) - last*mx*my;
    slopes(last - 4, :) = sxy / sxx;
end
h = mean(slopes, 1) / q;
h(~isfinite(h)) = NaN;
end
