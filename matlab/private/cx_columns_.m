function [x, isvec] = cx_columns_(x, name)
%CX_COLUMNS_  Check the input and return it with one series in each column.

%   Licence: see the LICENSE file.

if ~isnumeric(x) || ~ismatrix(x) || isempty(x)
    error('cx:input', '%s must be a vector or a matrix with one series in each column.', name);
end
x = double(x);
isvec = isvector(x);
if isvec
    x = x(:);
end
if size(x, 1) < 4
    error('cx:input', '%s must have at least 4 time points.', name);
end
end
