function maps = cx_nifti(boldfile, maskfile, outprefix, varargin)
%CX_NIFTI  Complexity maps of a 4-D NIfTI file, written as NIfTI images.
%
%   cx_nifti(boldfile, maskfile, outprefix)
%   cx_nifti(boldfile, maskfile, outprefix, 'name', value, ...)
%   maps = cx_nifti(...)
%
%   One image is written for each map of CX_MAPS, named
%   <outprefix>_<name>.nii (for example sub01_mse_mean.nii, sub01_lzc.nii),
%   on the grid of boldfile, in single precision.
%
%   boldfile   preprocessed 4-D image (x, y, z, time)
%   maskfile   3-D image of the same brain space; voxels above zero are
%              analysed
%   outprefix  start of the names of the files that are written
%
%   The two files must describe the same voxel grid, but they may store its
%   axes in a different order or direction (for example left-to-right
%   against right-to-left): the mask is matched to the data through the
%   orientation in the two headers. If the grids differ in any other way,
%   resample the mask first.
%
%   The options are those of CX_MAPS. Without 'fs', the sampling frequency
%   is taken from the repetition time in the header of boldfile, when that
%   is given in seconds or milliseconds.
%
%   Requires the Image Processing Toolbox (niftiread, niftiinfo, niftiwrite).
%
%   Example:
%       addpath('path/to/fmri-complexity-toolbox/matlab');
%       addpath('path/to/msentropy/matlab');
%       cx_nifti('sub01_rest.nii', 'grey_mask.nii', 'sub01');
%
%   See also CX_MAPS.

%   Licence: see the LICENSE file.

for name = {boldfile, maskfile, outprefix}
    if ~(ischar(name{1}) || (isstring(name{1}) && isscalar(name{1})))
        error('cx:input', 'boldfile, maskfile and outprefix must be text.');
    end
end
outprefix = char(outprefix);

boldinfo = niftiinfo(boldfile);
data = niftiread(boldinfo);
maskinfo = niftiinfo(maskfile);
mask = niftiread(maskinfo) > 0;
if ndims(data) ~= 4 || ndims(mask) > 3
    error('cx:input', 'boldfile must be a 4-D image and maskfile a 3-D image.');
end
% The two files may store their axes in a different order or direction.
mask = cx_maskongrid_(mask, maskinfo.Transform.T.', ...
    [size(data, 1) size(data, 2) size(data, 3)], boldinfo.Transform.T.');
if ~any(mask(:))
    error('cx:input', 'No voxel of maskfile lies inside boldfile.');
end

args = varargin;
if ~any(strcmpi('fs', args(1:2:end))) && numel(boldinfo.PixelDimensions) >= 4
    tr = boldinfo.PixelDimensions(4);
    if strcmpi(boldinfo.TimeUnits, 'Millisecond')
        tr = tr / 1000;
    end
    if tr > 0 && any(strcmpi(boldinfo.TimeUnits, {'Second', 'Millisecond'}))
        args = [args, {'fs', 1/tr}];
    elseif any(strcmpi('frange', args(1:2:end)))
        k = 2 * find(strcmpi('frange', args(1:2:end)), 1, 'last');
        if ~isempty(args{k})
            error('cx:input', ['The header of boldfile gives no repetition time: pass ''fs'' ', ...
                '(1/TR in seconds) together with ''frange''.']);
        end
    end
end
maps = cx_maps(data, mask, args{:});

outinfo = boldinfo;
outinfo.ImageSize = size(mask);
outinfo.PixelDimensions = boldinfo.PixelDimensions(1:3);
outinfo.Datatype = 'single';
outinfo.BitsPerPixel = 32;
outinfo.MultiplicativeScaling = 1;
outinfo.AdditiveOffset = 0;
names = fieldnames(maps);
for i = 1:numel(names)
    maps.(names{i}) = single(maps.(names{i}));
    outinfo.Description = sprintf('%s, fMRI complexity toolbox %s', names{i}, cx_version_());
    niftiwrite(maps.(names{i}), [outprefix '_' names{i} '.nii'], outinfo);
end
if nargout == 0
    clear maps
end
end
