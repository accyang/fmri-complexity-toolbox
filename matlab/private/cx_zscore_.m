function y = cx_zscore_(x)
%CX_ZSCORE_  Zero mean and unit standard deviation for each column.
%   Constant columns and columns with NaN or Inf become NaN.

%   Licence: see the LICENSE file.

y = x - mean(x, 1);
y = y ./ std(y, 0, 1);
y(:, ~all(isfinite(y), 1)) = NaN;
end
