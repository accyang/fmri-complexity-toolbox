function out = cx_maskongrid_(mask, Amask, datasize, Adata)
%CX_MASKONGRID_  Put a mask on the voxel grid of the data.
%
%   OUT = CX_MASKONGRID_(MASK, AMASK, DATASIZE, ADATA) returns the mask as
%   a logical array of size DATASIZE (three numbers) whose voxels coincide
%   with those of the data.  AMASK and ADATA are the 4-by-4 matrices that
%   take voxel indices (starting at 0) to millimetres, as stored in the
%   two NIfTI headers.
%
%   Two images of the same brain are often stored with a different order
%   or direction of the axes, for example left-to-right against
%   right-to-left.  Their arrays then do not correspond voxel for voxel
%   although both headers are correct.  This function reorders the mask
%   when the two grids differ only by the order and direction of the axes
%   and by a shift of whole voxels.  For any other difference (voxel size,
%   rotation, a shift of part of a voxel) it raises an error: the mask
%   must be resampled first.  Data voxels that lie outside the mask image
%   are false.

%   Licence: see the LICENSE file.

M = Amask \ Adata;                      % data voxel index -> mask voxel index
R = M(1:3, 1:3);
t = M(1:3, 4);
Rr = round(R);
tr = round(t);
if any(abs(R(:) - Rr(:)) > 1e-3) || any(abs(t - tr) > 0.05) || ...
        ~isequal(sort(abs(Rr), 2), repmat([0 0 1], 3, 1)) || ~isequal(sum(abs(Rr), 1), [1 1 1])
    error('cx:grid', ['The mask is not on the voxel grid of the data (different voxel size, ' ...
        'rotation or position). Resample the mask to the data first.']);
end

msize = [size(mask, 1), size(mask, 2), size(mask, 3)];
idx = cell(1, 3);                       % for each mask axis: index for every data voxel along its axis
inside = cell(1, 3);
from = zeros(1, 3);                     % data axis that each mask axis follows
for a = 1:3
    from(a) = find(Rr(a, :) ~= 0);
    i = Rr(a, from(a)) * (0:datasize(from(a)) - 1) + tr(a);     % mask index, starting at 0
    inside{a} = i >= 0 & i <= msize(a) - 1;
    i(~inside{a}) = 0;
    idx{a} = i + 1;
end
out = mask(idx{1}, idx{2}, idx{3}) ~= 0;
out(~inside{1}, :, :) = false;
out(:, ~inside{2}, :) = false;
out(:, :, ~inside{3}) = false;
order(from) = 1:3;                      % dimension of OUT that holds each data axis
out = permute(out, order);
end
