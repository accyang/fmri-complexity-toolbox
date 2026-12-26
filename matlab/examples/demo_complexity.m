%DEMO_COMPLEXITY  The measures on three kinds of signal, without any image file.
%
%   Run it from this folder, or from anywhere after adding the matlab folder
%   of the toolbox to the path. The multiscale entropy lines need the
%   msentropy toolbox on the path and are left out without it.

%   Licence: see the LICENSE file.

addpath(fullfile(fileparts(mfilename('fullpath')), '..'));

T = 195;                                         % volumes, as in a short resting-state run
stream = RandStream('mt19937ar', 'Seed', 1);
white = randn(stream, T, 1);                     % uncorrelated noise
slow = filter(1, [1 -0.8], randn(stream, T, 1)); % correlated noise: slow fluctuations dominate
wave = sin(2*pi*(1:T)'/20) + 0.05*randn(stream, T, 1);   % a regular oscillation
x = [white, slow, wave];
names = {'white noise', 'correlated noise', 'sine wave'};

lzc = cx_lzc(x);
hurst = cx_hurst(x);
slope = cx_powerlaw(x);
have_mse = exist('msentropy', 'file') == 2;
if have_mse
    [~, cmean, mslope] = cx_mse(x);
end
for j = 1:3
    fprintf('%-17s LZC %.2f   Hurst %.2f   spectral slope %5.2f', names{j}, lzc(j), hurst(j), slope(j));
    if have_mse
        fprintf('   MSE mean %.2f, slope %5.2f', cmean(j), mslope(j));
    end
    fprintf('\n');
end

% Is the regularity of the sine explained by its power spectrum alone?
s = cx_surrogate(wave, 100, 'seed', 2);
v = cx_lzc(s);
fprintf('sine wave: LZC %.2f, its 100 surrogates %.2f (SD %.2f), z = %.1f\n', lzc(3), mean(v), std(v), (lzc(3) - mean(v))/std(v));
