function c = cx_lzc(x, varargin)
%CX_LZC  Lempel-Ziv complexity of each series.
%
%   c = cx_lzc(x)
%   c = cx_lzc(x, 'binarize', 'median')
%
%   The series is turned into a sequence of 0 and 1, the number of new words
%   in its Lempel-Ziv parsing is counted (algorithm of Kaspar and Schuster,
%   1987), and the count is divided by n / log2(n), n being the length of
%   the sequence. Values near 1 are those of a random sequence; lower values
%   mean more regularity.
%
%   x   vector of T points, or T-by-K matrix with one series in each column
%
%   Option 'binarize':
%   'diff'    (default) 1 where the series does not fall from one point to
%             the next, 0 where it falls (T-1 symbols)
%   'median'  1 where the series is above its median (T symbols)
%
%   c   1-by-K; NaN for a series that contains NaN or Inf
%
%   See also CX_MAPS, CX_MSE, CX_HURST, CX_POWERLAW.

%   Licence: see the LICENSE file.

opt = cx_options_(struct('binarize', 'diff'), varargin, 'cx_lzc');
x = cx_columns_(x, 'x');
if strcmp(opt.binarize, 'diff')
    b = diff(x, 1, 1) >= 0;
elseif strcmp(opt.binarize, 'median')
    b = x > median(x, 1);
else
    error('cx:input', 'binarize must be ''diff'' or ''median''.');
end
n = size(b, 1);
k = size(b, 2);
c = zeros(1, k);
for j = 1:k
    c(j) = words_(b(:, j), n);
end
c = c / (n / log2(n));
c(~all(isfinite(x), 1)) = NaN;
end

function c = words_(s, n)
% Number of new words in the Lempel-Ziv parsing of the symbols s(1..n).
c = 1;
l = 1;
i = 0;
k = 1;
kmax = 1;
while true
    if s(i + k) == s(l + k)
        k = k + 1;
        if l + k > n
            c = c + 1;
            break
        end
    else
        if k > kmax
            kmax = k;
        end
        i = i + 1;
        if i == l
            c = c + 1;
            l = l + kmax;
            if l + 1 > n
                break
            end
            i = 0;
            k = 1;
            kmax = 1;
        else
            k = 1;
        end
    end
end
end
