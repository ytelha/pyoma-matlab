%% Example 2 -- Comparing the identification methods on one dataset
% Runs SSI-cov, SSI-data and pLSCF on the same synthetic record and compares
% each against the ground truth. Useful both as a smoke test of the toolbox
% and as a feel for how the methods differ in practice.
%
% Expected outcome: all three recover the frequencies to well under 1 %.
% Damping is the discriminator -- SSI-cov and SSI-data agree closely, pLSCF
% tends to run slightly high unless the exponential-window correction is
% doing its job.
%
% SPDX-License-Identifier: GPL-3.0-or-later

clear; close all; clc;
addpath(genpath(fullfile(fileparts(fileparts(mfilename('fullpath'))))));

%% Data
sys = oma.sim.shearFrame('nDof', 4, 'dampingRatios', [0.012 0.02]);
fs  = 100;
[y, ~] = oma.sim.simulateAmbient(sys, 'samplingRate', fs, ...
    'duration', 900, 'noiseLevel', 0.02, 'seed', 7);

fprintf('Ground truth: %s Hz\n', strjoin(compose('%.4f', sys.freqs.'), '  '));
fprintf('              %s %%\n\n', strjoin(compose('%.3f', sys.dampingRatios.'), '  '));

results = struct('name', {}, 'f', {}, 'd', {}, 'phi', {}, 'time', {});

%% Method 1 -- SSI-cov
prep1 = oma.PreProcessSignals(y, fs, 'refChannels', [1 3], 'setupName', 'ssi-cov');
prep1.correctOffset();
prep1.corrBlackmanTukey(200, 'verbose', false);

tic;
ssiCov = oma.BRSSICovRef(prep1);
ssiCov.buildToeplitzCov('numBlockColumns', 95, 'numBlockRows', 95, 'verbose', false);
ssiCov.computeModalParams(40, 'modalContrib', false, 'verbose', false);
scCov = oma.StabilCluster(ssiCov);
[f1, d1, p1] = scCov.runAutomatic();
t1 = toc;

results(end+1) = struct('name', 'SSI-cov', 'f', f1, 'd', d1, 'phi', p1, 'time', t1);

%% Method 2 -- SSI-data
% Note the much smaller number of block rows: the Hankel matrix has one
% column per time step, so memory grows linearly with the record length.
prep2 = oma.PreProcessSignals(y, fs, 'refChannels', [1 3], 'setupName', 'ssi-data');
prep2.correctOffset();

tic;
ssiDat = oma.SSIData(prep2);              % classic variant: no Kalman filter
ssiDat.buildBlockHankel(40, 'verbose', false);
ssiDat.computeModalParams(40, 'verbose', false);
scDat = oma.StabilCluster(ssiDat);
[f2, d2, p2] = scDat.runAutomatic();
t2 = toc;

results(end+1) = struct('name', 'SSI-data', 'f', f2, 'd', d2, 'phi', p2, 'time', t2);

%% Method 3 -- pLSCF
% pLSCF fits a polynomial, so order n gives up to n*nRef poles. Keep the
% maximum order small and restrict the analysis band tightly.
prep3 = oma.PreProcessSignals(y, fs, 'refChannels', [1 3], 'setupName', 'plscf');
prep3.correctOffset();
prep3.corrBlackmanTukey(512, 'verbose', false);

tic;
plscf = oma.PLSCF(prep3);
plscf.buildHalfSpectra('nperseg', 512, ...
    'beginFrequency', 0.3, 'endFrequency', 0.45*fs, 'verbose', false);
plscf.computeModalParams(24, 'verbose', false);
scP = oma.StabilCluster(plscf);
[f3, d3, p3] = scP.runAutomatic();
t3 = toc;

results(end+1) = struct('name', 'pLSCF', 'f', f3, 'd', d3, 'phi', p3, 'time', t3);

%% Compare each against the ground truth
fprintf('\n%s\n', repmat('=', 1, 72));
for k = 1:numel(results)
    r = results(k);
    fprintf('\n--- %s  (%.1f s) ---\n', r.name, r.time);
    oma.util.compareModes(sys.freqs, sys.dampingRatios, sys.modeShapes, ...
        r.f, r.d, r.phi, 'plot', false, ...
        'freqThresh', 0.15, 'macThresh', 0.6);
end

%% Side-by-side plot
figure('Name', 'Method comparison', 'Color', 'w', 'Position', [100 100 1000 420]);

subplot(1, 2, 1); hold on;
plot(1:sys.nDof, sys.freqs, 'ks-', 'LineWidth', 2, 'DisplayName', 'ground truth');
marks = {'o', 'd', '^'};
for k = 1:numel(results)
    n = min(numel(results(k).f), sys.nDof);
    plot(1:n, results(k).f(1:n), marks{k}, 'MarkerSize', 9, ...
        'LineWidth', 1.5, 'DisplayName', results(k).name);
end
xlabel('Mode'); ylabel('Frequency [Hz]'); grid on;
legend('Location', 'northwest'); title('Natural frequencies');

subplot(1, 2, 2); hold on;
plot(1:sys.nDof, sys.dampingRatios, 'ks-', 'LineWidth', 2, 'DisplayName', 'ground truth');
for k = 1:numel(results)
    n = min(numel(results(k).d), sys.nDof);
    plot(1:n, results(k).d(1:n), marks{k}, 'MarkerSize', 9, ...
        'LineWidth', 1.5, 'DisplayName', results(k).name);
end
xlabel('Mode'); ylabel('Damping ratio [%]'); grid on;
legend('Location', 'northwest'); title('Damping ratios');

sgtitle('Identification methods vs. ground truth');
