function s = cx_surrogate(x, n, varargin)
%CX_SURROGATE  Phase-randomised surrogates of one series (Theiler et al., 1992).
%
%   s = cx_surrogate(x, n)
%   s = cx_surrogate(x, n, 'seed', 1)
%   s = cx_surrogate(x, [], 'phases', ph)
%
%   Each surrogate has the amplitude spectrum of x, and therefore its mean,
%   variance and autocorrelation, with the phases of its Fourier components
%   drawn at random. Structure beyond the linear correlations is destroyed.
%
%   x   vector of T points
%   n   number of surrogates (default 1)
%
%   Options:
%   'seed'    seed of the random numbers (a whole number), or a RandStream.
%             Without it MATLAB's current random stream is used.
%   'phases'  floor((T-1)/2)-by-n matrix of phases in radians to use instead
%             of random ones (for repeating a result elsewhere)
%
%   s   T-by-n, one surrogate in each column
%
%   See also CX_MAPS.

%   Licence: see the LICENSE file.

if nargin < 2 || isempty(n)
    n = 1;
end
opt = cx_options_(struct('seed', [], 'phases', []), varargin, 'cx_surrogate');
if ~isnumeric(x) || ~isvector(x) || numel(x) < 4
    error('cx:input', 'x must be one series of at least 4 points.');
end
x = double(x(:));
if any(~isfinite(x))
    error('cx:input', 'x contains NaN or Inf.');
end
t = numel(x);
h = floor((t - 1)/2);
if isempty(opt.phases)
    if ~isscalar(n) || n ~= fix(n) || n < 1
        error('cx:input', 'n must be a positive whole number.');
    end
    if isempty(opt.seed)
        ph = 2*pi*rand(h, n);
    elseif isa(opt.seed, 'RandStream')
        ph = 2*pi*rand(opt.seed, h, n);
    else
        ph = 2*pi*rand(RandStream('mt19937ar', 'Seed', opt.seed), h, n);
    end
else
    ph = opt.phases;
    if isvector(ph)
        ph = ph(:);
    end
    if size(ph, 1) ~= h
        error('cx:input', 'phases must have %d rows for a series of %d points.', h, t);
    end
end
f = fft(x);
s = repmat(f, 1, size(ph, 2));
s(2:h+1, :) = abs(f(2:h+1)) .* exp(1i*ph);
s(t-h+1:t, :) = conj(s(h+1:-1:2, :));
s = real(ifft(s, [], 1));
end
