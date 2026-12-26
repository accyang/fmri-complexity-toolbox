function maps = cx_maps(data, mask, varargin)
%CX_MAPS  Voxel-wise maps of complexity measures of a 4-D recording.
%
%   maps = cx_maps(data, mask)
%   maps = cx_maps(data, mask, 'name', value, ...)
%
%   data   4-D array (x, y, z, time), preprocessed
%   mask   3-D array; voxels that are not zero are analysed
%
%   Options:
%   'measures'    cell array with any of 'mse', 'lzc', 'hurst', 'powerlaw',
%                 'sd' (default: all five). 'mse' needs the msentropy
%                 toolbox on the path.
%   'm', 'r', 'scales'            settings of CX_MSE (1, 0.35, 5)
%   'fs', 'frange'                settings of CX_POWERLAW (fs = 1/TR)
%   'binarize'                    setting of CX_LZC ('diff')
%   'q', 'maxlag', 'integrate'    settings of CX_HURST (1, 19, false)
%   'surrogates'  number of phase-randomised surrogates for each voxel, or 0
%                 (default) for none. With surrogates, a map '<name>_z' is
%                 added for every map but sd: the value of the voxel minus
%                 the mean of its surrogates, divided by their standard
%                 deviation.
%   'seed'        seed of the random numbers for the surrogates (default 0)
%
%   maps   structure of 3-D arrays: mse_mean, mse_slope, mse_scale01 ...,
%          lzc, hurst, powerlaw, sd, and the _z maps. Voxels outside the mask
%          are 0. Voxels inside the mask whose value cannot be estimated are
%          NaN; that includes every voxel whose series is constant or holds
%          NaN or Inf.
%
%   Example:
%       maps = cx_maps(bold, greymask, 'measures', {'mse', 'lzc'}, 'fs', 1/2.5);
%
%   See also CX_NIFTI, CX_MSE, CX_LZC, CX_HURST, CX_POWERLAW, CX_SURROGATE.

%   Licence: see the LICENSE file.

opt = struct('measures', {{'mse', 'lzc', 'hurst', 'powerlaw', 'sd'}}, 'm', 1, 'r', 0.35, 'scales', 5, ...
    'fs', 1, 'frange', [], 'binarize', 'diff', 'q', 1, 'maxlag', 19, 'integrate', false, ...
    'surrogates', 0, 'seed', 0);
opt = cx_options_(opt, varargin, 'cx_maps');
if ischar(opt.measures)
    opt.measures = {opt.measures};
end
known = {'mse', 'lzc', 'hurst', 'powerlaw', 'sd'};
if ~iscellstr(opt.measures) || isempty(opt.measures) || ~all(ismember(opt.measures, known)) %#ok<ISCLSTR>
    error('cx:input', 'measures must be a cell array with any of: %s.', strjoin(known, ', '));
end
if ismember('mse', opt.measures) && exist('msentropy', 'file') ~= 2
    error('cx:noMsentropy', ['The measure ''mse'' needs the msentropy toolbox ', ...
        '(https://github.com/accyang/msentropy) on the MATLAB path; add it, or choose other measures.']);
end
ns = opt.surrogates;
if ~isscalar(ns) || ns ~= fix(ns) || ns < 0 || ns == 1
    error('cx:input', 'surrogates must be 0 or a whole number of at least 2.');
end
if ~isnumeric(data) || ndims(data) ~= 4 || ~(isnumeric(mask) || islogical(mask)) || ...
        ~isequal(size(mask), [size(data, 1) size(data, 2) size(data, 3)])
    error('cx:input', 'data must be 4-D (x, y, z, time) and mask 3-D on the same grid.');
end
mask = mask ~= 0;
if ~any(mask(:))
    error('cx:input', 'The mask is empty.');
end
nt = size(data, 4);
if nt < 4
    error('cx:input', 'The recording must have at least 4 volumes.');
end
if isscalar(opt.scales)
    opt.scalelist = 1:opt.scales;
else
    opt.scalelist = opt.scales(:)';
end

x = reshape(data, [], nt);
x = double(x(mask(:), :)).';             % time by voxels
nv = size(x, 2);
usable = all(isfinite(x), 1) & std(x, 0, 1) > 0;

names = names_(opt);
values = struct();
for i = 1:numel(names)
    values.(names{i}) = nan(1, nv);
end
if any(usable)
    tab = table_(x(:, usable), opt);
    for i = 1:numel(names)
        values.(names{i})(usable) = tab.(names{i});
    end
end

if ns > 0
    stream = RandStream('mt19937ar', 'Seed', opt.seed);
    names = names(~strcmp(names, 'sd'));     % the same in every surrogate: no z map
    for i = 1:numel(names)
        values.([names{i} '_z']) = nan(1, nv);
    end
    for j = find(usable)
        tab = table_(cx_surrogate(x(:, j), ns, 'seed', stream), opt);
        for i = 1:numel(names)
            v = tab.(names{i});
            v = v(isfinite(v));
            if numel(v) >= 2 && isfinite(values.(names{i})(j))
                sd = std(v);
                if sd > 0
                    values.([names{i} '_z'])(j) = (values.(names{i})(j) - mean(v)) / sd;
                end
            end
        end
    end
end

maps = struct();
allnames = fieldnames(values);
for i = 1:numel(allnames)
    vol = zeros(size(mask));
    vol(mask) = values.(allnames{i});
    maps.(allnames{i}) = vol;
end
end

function names = names_(opt)
names = {};
for i = 1:numel(opt.measures)
    if strcmp(opt.measures{i}, 'mse')
        names = [names, {'mse_mean', 'mse_slope'}]; %#ok<AGROW>
        for s = opt.scalelist
            names{end + 1} = sprintf('mse_scale%02d', s); %#ok<AGROW>
        end
    else
        names{end + 1} = opt.measures{i}; %#ok<AGROW>
    end
end
end

function tab = table_(x, opt)
% Every requested value for the columns of x.
tab = struct();
for i = 1:numel(opt.measures)
    switch opt.measures{i}
        case 'mse'
            [e, tab.mse_mean, tab.mse_slope] = cx_mse(x, opt.m, opt.r, opt.scales);
            for s = 1:numel(opt.scalelist)
                tab.(sprintf('mse_scale%02d', opt.scalelist(s))) = e(s, :);
            end
        case 'lzc'
            tab.lzc = cx_lzc(x, 'binarize', opt.binarize);
        case 'hurst'
            tab.hurst = cx_hurst(x, 'q', opt.q, 'maxlag', opt.maxlag, 'integrate', opt.integrate);
        case 'powerlaw'
            tab.powerlaw = cx_powerlaw(x, opt.fs, 'frange', opt.frange);
        case 'sd'
            tab.sd = std(x, 0, 1);
    end
end
end
