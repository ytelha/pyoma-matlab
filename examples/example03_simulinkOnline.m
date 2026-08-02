%% Example 3 -- Online OMA in Simulink
% Builds the streaming-identification model, runs it, and plots the tracked
% natural frequencies against the ground truth.
%
% What this demonstrates: OMA does not have to be an offline post-processing
% step. With a sliding window and an incremental re-identification, modal
% parameters can be produced continuously -- which is exactly what a
% structural health monitoring installation does.
%
% Requires Simulink.
%
% SPDX-License-Identifier: GPL-3.0-or-later

clear; close all; clc;
addpath(genpath(fullfile(fileparts(fileparts(mfilename('fullpath'))))));

if ~license('test', 'Simulink') || isempty(ver('simulink'))
    error('Example 3 needs Simulink. Run example01 or example02 instead.');
end

%% 1. Build the model
% window 120 s / update 15 s means each identification uses 12000 samples
% and a new result appears eight times per window -- fast enough to see
% convergence, slow enough that consecutive results are nearly independent.
[mdlPath, cfg] = omaBuildOnlineModel( ...
    'nDof',          6, ...
    'samplingRate',  100, ...
    'stopTime',      900, ...
    'windowSeconds', 120, ...
    'updateSeconds', 15, ...
    'order',         24, ...
    'mLags',         60, ...
    'maxModes',      12, ...
    'open',          true);

fprintf('Model at %s\n\n', mdlPath);

%% 2. Simulate
fprintf('Running the simulation (this takes a minute)...\n');
tSim = tic;
simOut = sim(cfg.name);
fprintf('Done in %.1f s.\n', toc(tSim));

trackFreq = simOut.get('trackFreq');
trackZeta = simOut.get('trackZeta');

tv = trackFreq.time;
F  = trackFreq.signals.values;    % (nTime x nTracks)
Z  = trackZeta.signals.values;

%% 3. Tracked frequencies vs. ground truth
figure('Name', 'Online OMA -- tracked frequencies', 'Color', 'w', ...
    'Position', [100 100 1000 480]);

subplot(2, 1, 1); hold on;
for k = 1:size(F, 2)
    if all(isnan(F(:, k))); continue; end
    plot(tv, F(:, k), '.', 'MarkerSize', 6);
end
for k = 1:numel(cfg.trueFreqs)
    yline(cfg.trueFreqs(k), 'k--', 'LineWidth', 1);
end
xlabel('Time [s]'); ylabel('Frequency [Hz]');
title('Tracked natural frequencies (dashed = ground truth)');
grid on; ylim([0, 0.45 * cfg.fs]);

subplot(2, 1, 2); hold on;
for k = 1:size(Z, 2)
    if all(isnan(Z(:, k))); continue; end
    plot(tv, Z(:, k), '.', 'MarkerSize', 6);
end
for k = 1:numel(cfg.trueDamping)
    yline(cfg.trueDamping(k), 'k--', 'LineWidth', 1);
end
xlabel('Time [s]'); ylabel('Damping ratio [%]');
title('Tracked damping ratios (dashed = ground truth)');
grid on; ylim([0 6]);

%% 4. Converged accuracy
% Use only the second half of the run, after the buffer has filled and the
% estimates have settled.
settled = tv > tv(end) / 2;
Fs = F(settled, :);

fprintf('\nConverged estimates (last half of the run)\n');
fprintf('%-8s %-14s %-16s %-12s\n', 'Track', 'mean f [Hz]', 'std f [Hz]', 'nearest true');
for k = 1:size(Fs, 2)
    col = Fs(:, k);
    col = col(~isnan(col));
    if isempty(col); continue; end
    mf = mean(col);
    [~, nearest] = min(abs(cfg.trueFreqs - mf));
    fprintf('%-8d %-14.4f %-16.5f %-12.4f (%.2f %% error)\n', ...
        k, mf, std(col), cfg.trueFreqs(nearest), ...
        100 * abs(mf - cfg.trueFreqs(nearest)) / cfg.trueFreqs(nearest));
end

%% 5. Cross-check: batch identification on the same logged data
% The online and batch paths share OMA.ONLINE.SSISTEP's formulation, so the
% batch result on the full record should sit right on top of the converged
% online estimates -- a good consistency check that the streaming buffer
% and the offline pipeline are doing the same thing.
resp = simOut.get('response');
y = resp.signals.values;

prep = oma.PreProcessSignals(y, cfg.fs, 'refChannels', cfg.refChannels);
prep.correctOffset();
prep.corrBlackmanTukey(200, 'verbose', false);

ssi = oma.BRSSICovRef(prep);
ssi.buildToeplitzCov('numBlockColumns', 95, 'verbose', false);
ssi.computeModalParams(40, 'modalContrib', false, 'verbose', false);

sc = oma.StabilCluster(ssi);
[fBatch, dBatch] = sc.runAutomatic();

fprintf('\nBatch identification on the full record:\n');
for k = 1:numel(fBatch)
    fprintf('  f = %7.4f Hz,  zeta = %6.3f %%\n', fBatch(k), dBatch(k));
end
