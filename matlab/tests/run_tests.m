function ok = run_tests()
%RUN_TESTS  Tests of the fMRI complexity toolbox.
%
%   ok = run_tests()
%
%   Run it from anywhere; it adds the toolbox folder to the path. The values
%   in testdata/reference.json are also checked by the Python tests. Groups
%   that need the msentropy toolbox or the Image Processing Toolbox are
%   skipped where those are absent.

%   Licence: see the LICENSE file.

here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
ref = jsondecode(fileread(fullfile(here, '..', '..', 'testdata', 'reference.json')));
ref.S = ref.series.';                                   % time by series
sh = ref.volume.shape(:)';
ref.data = permute(reshape(ref.volume.data.', [sh(4) sh(3) sh(2) sh(1)]), [4 3 2 1]);
ref.mask = unflat_(ref.volume.mask, sh);
ref.sh = sh;

tests = {@test_lzc, @test_hurst, @test_powerlaw, @test_surrogate, @test_mse, @test_maps, ...
    @test_mse_maps, @test_nifti};
count = [0 0 0];
for i = 1:numel(tests)
    name = func2str(tests{i});
    try
        note = tests{i}(ref);
    catch err
        count(2) = count(2) + 1;
        fprintf('FAIL  %s: %s\n', name, err.message);
        continue
    end
    if isempty(note)
        count(1) = count(1) + 1;
        fprintf('pass  %s\n', name);
    else
        count(3) = count(3) + 1;
        fprintf('skip  %s (%s)\n', name, note);
    end
end
fprintf('%d passed, %d failed, %d skipped\n', count(1), count(2), count(3));
ok = count(2) == 0;
end

% ------------------------------------------------------------------ helpers

function vol = unflat_(v, sh)
% values listed with the last spatial index running fastest -> x by y by z
vol = permute(reshape(v, [sh(3) sh(2) sh(1)]), [3 2 1]);
end

function v = decode_(d)
v = d.v(:)';
v(d.c == 1) = NaN;
v(d.c == 2) = Inf;
end

function close_(a, b, tol)
if nargin < 3
    tol = 1e-9;
end
a = double(a);
b = double(b);
if ~isequal(size(a), size(b))
    error('sizes differ: %s and %s', mat2str(size(a)), mat2str(size(b)));
end
if ~isequal(isnan(a), isnan(b)) || ~isequal(isinf(a), isinf(b))
    error('NaN or Inf in different places');
end
fin = isfinite(b);
if any(fin(:))
    worst = max(abs(a(fin) - b(fin)));
    scale = max(1, max(abs(b(fin))));
    if ~(worst <= tol * scale)
        error('difference %.3g, allowed %.3g', worst, tol * scale);
    end
end
end

function raises_(f, id)
try
    f();
catch err
    if ~strncmp(err.identifier, id, numel(id))
        error('expected an error %s, got %s (%s)', id, err.identifier, err.message);
    end
    return
end
error('no error was raised (expected %s)', id);
end

function check_(condition, text)
if ~condition
    error('%s', text);
end
end

% -------------------------------------------------------------------- tests

function note = test_lzc(ref)
note = '';
S = ref.S;
close_(cx_lzc(S), ref.lzc.diff');
close_(cx_lzc(S, 'binarize', 'median'), ref.lzc.median');
close_(cx_lzc(S(:, 1)), ref.lzc.diff(1));
close_(cx_lzc(S(:, 1)'), ref.lzc.diff(1));                 % a row is one series
% the example of Kaspar and Schuster (1987): 0001101001000101 has 6 words
seq = double('0001101001000101' == '1')';
close_(cx_lzc(seq, 'binarize', 'median'), 6 / (16 / log2(16)), 1e-12);
close_(cx_lzc(repmat([0; 1], 8, 1), 'binarize', 'median'), 3/4, 1e-12);
bad = S;
bad(4, 2) = NaN;
out = cx_lzc(bad);
check_(isnan(out(2)) && all(isfinite(out([1 3:end]))), 'NaN only for the series with NaN');
raises_(@() cx_lzc(S, 'binarize', 'mean'), 'cx:input');
raises_(@() cx_lzc(S(1:3, :)), 'cx:input');
raises_(@() cx_lzc(S, 'binarise', 'diff'), 'cx:options');
end

function note = test_hurst(ref)
note = '';
S = ref.S;
close_(cx_hurst(S), ref.hurst.default');
close_(cx_hurst(S, 'q', 2, 'maxlag', 10), ref.hurst.q2_lag10');
close_(cx_hurst(S, 'integrate', true), ref.hurst.integrate');
close_(cx_hurst(S(:, 6)), cx_hurst(S(:, 2)), 1e-9);       % offset, scale and drift do not matter
const = S;
const(:, 3) = 4;
out = cx_hurst(const);
check_(isnan(out(3)) && all(isfinite(out([1 2 4:end]))), 'NaN only for the constant series');
stream = RandStream('mt19937ar', 'Seed', 5);
w = randn(stream, 2000, 20);
check_(abs(mean(cx_hurst(w, 'integrate', true)) - 0.5) < 0.05, 'white noise, integrated: 0.5');
check_(abs(mean(cx_hurst(w))) < 0.05, 'white noise as it is: 0');
raises_(@() cx_hurst(S, 'maxlag', 4), 'cx:input');
raises_(@() cx_hurst(S(1:40, :)), 'cx:input');
raises_(@() cx_hurst(S, 'q', 0), 'cx:input');
end

function note = test_powerlaw(ref)
note = '';
S = ref.S;
close_(cx_powerlaw(S), ref.powerlaw.default');
close_(cx_powerlaw(S, 0.5, 'frange', [0.02 0.15]), ref.powerlaw.band');
close_(cx_powerlaw(S(:, 6)), cx_powerlaw(S(:, 2)), 1e-9);
close_(cx_powerlaw(S, 3), cx_powerlaw(S, 1), 1e-9);       % fs alone does not change the slope
stream = RandStream('mt19937ar', 'Seed', 6);
w = randn(stream, 4096, 20);
check_(abs(mean(cx_powerlaw(w))) < 0.1, 'white noise: flat');
check_(abs(mean(cx_powerlaw(cumsum(w, 1), 1, 'frange', [0.001 0.1])) + 2) < 0.15, 'random walk, slow part: -2');
check_(isnan(cx_powerlaw(S(:, 1), 0.5, 'frange', [0.2 0.2001])), 'no frequency in the range');
raises_(@() cx_powerlaw(S, 0.5, 'frange', [0.2 0.1]), 'cx:input');
raises_(@() cx_powerlaw(S, 0), 'cx:input');
end

function note = test_surrogate(ref)
note = '';
S = ref.S;
t = size(S, 1);
ph = ref.surrogate.phases.';
x = S(:, 2);
s = cx_surrogate(x, [], 'phases', ph);
close_(s, ref.surrogate.odd.');
close_(cx_surrogate(x(1:end-1), [], 'phases', ph(1:floor((t - 2)/2), :)), ref.surrogate.even.');
series = {x, x(1:end-1)};
for i = 1:2
    r = cx_surrogate(series{i}, 7, 'seed', 4);
    check_(isequal(size(r), [numel(series{i}) 7]), 'size of the surrogates');
    close_(abs(fft(r)), repmat(abs(fft(series{i})), 1, 7), 1e-10);
    close_(mean(r, 1), repmat(mean(series{i}), 1, 7), 1e-10);
end
close_(cx_surrogate(x, 3, 'seed', 11), cx_surrogate(x, 3, 'seed', 11), 0);
check_(max(abs(cx_surrogate(x, 1, 'seed', 11) - cx_surrogate(x, 1, 'seed', 12))) > 0.1, 'seeds differ');
check_(max(abs(s(:, 1) - x)) > 0.1, 'a surrogate differs from the series');
check_(isequal(size(cx_surrogate(x)), [t 1]), 'one surrogate by default');
bad = x;
bad(1) = Inf;
raises_(@() cx_surrogate(bad), 'cx:input');
raises_(@() cx_surrogate(x, [], 'phases', ph(1:end-1, :)), 'cx:input');
raises_(@() cx_surrogate(S), 'cx:input');
end

function note = test_mse(ref)
note = '';
if exist('msentropy', 'file') ~= 2
    note = 'skipped: the msentropy toolbox is not on the path';
    return
end
S = ref.S;
[e, cmean, slope] = cx_mse(S);
close_(e, ref.mse.entropy);
close_(cmean, ref.mse.mean');
close_(slope, ref.mse.slope');
close_(cmean, mean(e, 1), 1e-12);
line = zeros(1, size(S, 2));
for j = 1:size(S, 2)
    c = polyfit((1:5)', e(:, j), 1);
    line(j) = c(1);
end
close_(slope, line, 1e-10);
[e1, m1] = cx_mse(S(:, 3));
check_(isequal(size(e1), [5 1]) && isscalar(m1), 'one series');
close_(e1, e(:, 3), 0);
[es, ms, ss] = cx_mse(S(1:40, :), 2, 0.15, [1 3 6]);        % too short for the wider scales
close_(reshape(es.', 1, []), decode_(ref.mse.short_entropy));
close_(ms, decode_(ref.mse.short_mean));
close_(ss, decode_(ref.mse.short_slope));
check_(~any(any(isfinite(es(2:3, :)))) && all(isnan(ss)), 'short series');
end

function note = test_maps(ref)
note = '';
data = ref.data;
mask = ref.mask;
sh = ref.sh;
maps = cx_maps(data, mask, 'measures', {'lzc', 'hurst', 'powerlaw', 'sd'}, 'fs', 0.5, 'frange', [0.02 0.15]);
names = fieldnames(maps);
check_(isequal(sort(names)', {'hurst', 'lzc', 'powerlaw', 'sd'}), 'names of the maps');
for i = 1:numel(names)
    vol = maps.(names{i});
    check_(isequal(size(vol), sh(1:3)), 'size of a map');
    close_(vol, unflat_(decode_(ref.maps.(names{i})), sh));
    check_(vol(1, 1, 2) == 0, 'outside the mask');
    check_(isnan(vol(3, 2, 2)), 'the constant voxel');
end
close_(maps.lzc(2, 1, 1), cx_lzc(squeeze(data(2, 1, 1, :))), 0);
close_(maps.sd(1, 2, 1), std(squeeze(data(1, 2, 1, :))), 1e-12);
close_(maps.powerlaw(1, 1, 1), cx_powerlaw(squeeze(data(1, 1, 1, :)), 0.5, 'frange', [0.02 0.15]), 0);
one = cx_maps(data, mask, 'measures', 'lzc');
close_(one.lzc, maps.lzc, 0);
z = cx_maps(data, mask, 'measures', {'lzc', 'hurst', 'sd'}, 'surrogates', 30, 'seed', 2);
check_(isequal(sort(fieldnames(z))', {'hurst', 'hurst_z', 'lzc', 'lzc_z', 'sd'}), 'names with surrogates (no z map for sd)');
close_(z.lzc, maps.lzc, 0);
inside = mask ~= 0 & ~isnan(maps.lzc);
check_(all(isfinite(z.lzc_z(inside))) && max(abs(z.lzc_z(inside))) < 20, 'z values');
check_(z.hurst_z(1, 1, 2) == 0 && isnan(z.hurst_z(3, 2, 2)), 'z outside the mask and at the constant voxel');
z2 = cx_maps(data, mask, 'measures', {'lzc', 'hurst', 'sd'}, 'surrogates', 30, 'seed', 2);
close_(z2.hurst_z, z.hurst_z, 0);
check_(z.lzc_z(1, 2, 2) < 0, 'the sine is more regular than its surrogates');
raises_(@() cx_maps(data, mask(1:2, :, :), 'measures', 'lzc'), 'cx:input');
raises_(@() cx_maps(data, zeros(sh(1:3)), 'measures', 'lzc'), 'cx:input');
raises_(@() cx_maps(data, mask, 'measures', {'lzc', 'entropy'}), 'cx:input');
raises_(@() cx_maps(data, mask, 'measures', 'lzc', 'surrogates', 1), 'cx:input');
raises_(@() cx_maps(data(:, :, :, 1), mask, 'measures', 'lzc'), 'cx:input');
if exist('msentropy', 'file') ~= 2
    raises_(@() cx_maps(data, mask), 'cx:noMsentropy');
end
end

function note = test_mse_maps(ref)
note = '';
if exist('msentropy', 'file') ~= 2
    note = 'skipped: the msentropy toolbox is not on the path';
    return
end
maps = cx_maps(ref.data, ref.mask, 'measures', 'mse');
names = fieldnames(maps);
check_(isequal(sort(names)', {'mse_mean', 'mse_scale01', 'mse_scale02', 'mse_scale03', 'mse_scale04', ...
    'mse_scale05', 'mse_slope'}), 'names of the MSE maps');
for i = 1:numel(names)
    close_(maps.(names{i}), unflat_(decode_(ref.mse.maps.(names{i})), ref.sh));
end
allm = cx_maps(ref.data, ref.mask);
check_(numel(fieldnames(allm)) == 11, 'eleven maps by default');
close_(allm.mse_mean, maps.mse_mean, 0);
two = cx_maps(ref.data, ref.mask, 'measures', 'mse', 'scales', [2 4]);
close_(two.mse_scale04, maps.mse_scale04, 0);
end

function note = test_nifti(ref)
note = '';
if exist('niftiwrite', 'file') ~= 2
    note = 'skipped: the Image Processing Toolbox is not installed';
    return
end
data = single(ref.data);
mask = ref.mask;
sh = ref.sh;
tmp = tempname;
mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
bold = fullfile(tmp, 'bold.nii');
niftiwrite(data, bold);
info = niftiinfo(bold);
info.Transform = affine3d([3 0 0 0; 0 3 0 0; 0 0 3 0; -90 -126 -72 1]);
info.TransformName = 'Sform';             % without a name, niftiwrite stores no transform
info.PixelDimensions = [3 3 3 1];
niftiwrite(data, bold, info);
info = niftiinfo(bold);
same = fullfile(tmp, 'mask_same.nii');
niftiwrite(uint8(mask), same);
mi = niftiinfo(same);
mi.Transform = info.Transform;
mi.TransformName = 'Sform';
mi.PixelDimensions = [3 3 3];
niftiwrite(uint8(mask), same, mi);
flipped = fullfile(tmp, 'mask_flipped.nii');                 % the same grid, stored right to left
fi = mi;
fi.Transform = affine3d([-3 0 0 0; 0 3 0 0; 0 0 3 0; -90 + 3*(sh(1) - 1), -126, -72, 1]);
niftiwrite(uint8(flip(mask, 1)), flipped, fi);
other = fullfile(tmp, 'mask_other.nii');
oi = mi;
oi.Transform = affine3d(diag([2 2 2 1]));
oi.PixelDimensions = [2 2 2];
niftiwrite(uint8(mask), other, oi);

want = cx_maps(data, mask, 'measures', {'lzc', 'hurst', 'sd'});
files = {same, flipped};
for k = 1:2
    prefix = fullfile(tmp, char('a' + k - 1));
    got = cx_nifti(bold, files{k}, prefix, 'measures', {'lzc', 'hurst', 'sd'});
    names = fieldnames(got);
    check_(isequal(sort(names)', {'hurst', 'lzc', 'sd'}), 'names of the maps');
    for i = 1:numel(names)
        file = [prefix '_' names{i} '.nii'];
        vi = niftiinfo(file);
        vol = niftiread(vi);
        check_(strcmp(vi.Datatype, 'single') && isequal(vi.Transform.T, info.Transform.T), 'header of a map');
        close_(vol, single(want.(names{i})), 0);
        close_(got.(names{i}), vol, 0);
    end
end
raises_(@() cx_nifti(bold, other, fullfile(tmp, 'c'), 'measures', 'lzc'), 'cx:grid');
ok = cx_nifti(bold, same, fullfile(tmp, 'e'), 'measures', 'powerlaw', 'fs', 0.5, 'frange', [0.02 0.15]);
w2 = cx_maps(data, mask, 'measures', 'powerlaw', 'fs', 0.5, 'frange', [0.02 0.15]);
close_(ok.powerlaw, single(w2.powerlaw), 0);
end
