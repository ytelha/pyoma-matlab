%% Example 1 -- Single-setup OMA with SSI-cov
% Generates an ambient-vibration record from a 6-storey shear frame with
% known modal properties, identifies it with covariance-driven SSI, reads
% the modes off the stabilization diagram automatically, and compares the
% result against the ground truth.
%
% This is the canonical end-to-end workflow. Run it top to bottom.
%
% SPDX-License-Identifier: GPL-3.0-or-later

clear; close all; clc;
addpath(genpath(fullfile(fileparts(fileparts(mfilename('fullpath'))))));

%% 1. Build the structure and generate synthetic ambient data
% A 6-DOF shear frame: 1000 kg per storey, 4 MN/m shear stiffness, Rayleigh
% damping fitted to 1 % on the first mode and 2 % on the last.
sys = oma.sim.shearFrame('nDof', 6, 'mass', 1000, 'stiffness', 4e6, ...
    'dampingRatios', [0.01 0.02]);

fprintf('Ground truth\n------------\n');
for k = 1:sys.nDof
    fprintf('  mode %d:  f = %7.4f Hz,  zeta = %6.3f %%\n', ...
        k, sys.freqs(k), sys.dampingRatios(k));
end

fs = 100;                       % Hz
[y, t] = oma.sim.simulateAmbient(sys, ...
    'samplingRate', fs, ...
    'duration',     900, ...    % 15 minutes
    'forceStd',     100, ...
    'noiseLevel',   0.02, ...   % 2 % measurement noise
    'seed',         42);

fprintf('\nGenerated %d samples x %d channels (%.0f s at %g Hz)\n', ...
    size(y,1), size(y,2), t(end), fs);

%% 2. Pre-processing
% Reference channels drive the projection in SSI. Two well-separated
% channels that participate in every mode are usually enough; using ALL
% channels as references is more accurate but much slower.
prep = oma.PreProcessSignals(y, fs, ...
    'refChannels',   [1 4], ...
    'accelChannels', 1:6, ...
    'setupName',     'shear frame');

prep.correctOffset();
prep.summary();

% Quick look before identifying: each peak in the first singular value is
% a mode. If you cannot see six peaks here, no amount of SSI tuning will
% recover six modes.
sp = oma.SignalPlot(prep);
sp.plotOverview(2048);

%% 3. Correlation functions
% Blackman-Tukey (direct, unbiased) rather than Welch: no window means no
% artificial damping. 250 lags at 100 Hz is 2.5 s, comfortably longer than
% the decay of the lowest mode's correlation function.
mLags = 250;
prep.corrBlackmanTukey(mLags);

%% 4. SSI-cov identification
ssi = oma.BRSSICovRef(prep);

% numBlockColumns sets the size of the Toeplitz matrix. It must satisfy
% numBlockRows + numBlockColumns <= mLags. More block rows means a larger
% maximum model order but a more expensive SVD.
ssi.buildToeplitzCov('numBlockColumns', 120, 'numBlockRows', 120);

fprintf('\nToeplitz matrix: %d x %d, %d singular values\n', ...
    size(ssi.toeplitzMatrix, 1), size(ssi.toeplitzMatrix, 2), numel(ssi.S));

% 6 modes -> 12 states. Run to order 60 so the diagram has plenty of
% redundancy for the stabilization criteria to work with.
ssi.computeModalParams(60, 'modalContrib', true);

%% 5. Stabilization diagram
sd = oma.StabilCalc(ssi);
sd.calculateSoftCriteriaMatrices();
sd.calculateStabilizationMasks(oma.StabCriteria( ...
    'dfMax',   0.01, ...    % 1 % frequency change between orders
    'ddMax',   0.05, ...    % 5 % damping change
    'dmacMax', 0.02, ...    % MAC > 0.98 between orders
    'dRange',  [0.1 5], ... % physically plausible damping band
    'mpcMin',  0.85, ...    % nearly monophase shapes only
    'mpdMax',  15));
sd.plot();

fprintf('\nStable poles: %d of %d\n', ...
    nnz(sd.masks.maskStable), nnz(sd.masks.maskPre));

%% 6. Automatic mode selection
% Three-stage clustering: clear spurious poles, group the rest into modes,
% pick one representative per mode. No thresholds to tune.
sc = oma.StabilCluster(ssi);
[fId, dId, phiId] = sc.runAutomatic();

fprintf('\nIdentified %d modes automatically.\n', numel(fId));
disp(sc.resultsTable());

sc.plotClusters();

%% 7. Compare against the ground truth
% Pairing is by frequency proximity AND mode-shape similarity, so a missed
% or extra mode cannot silently shift the whole comparison.
stats = oma.util.compareModes( ...
    sys.freqs, sys.dampingRatios, sys.modeShapes, ...
    fId,       dId,               phiId, ...
    'freqThresh', 0.1, 'macThresh', 0.7);

fprintf(['\nSummary: %d of %d modes recovered, ', ...
    'mean |df| = %.4f Hz, mean MAC = %.4f\n'], ...
    numel(stats.indsA), sys.nDof, mean(abs(stats.freqDiffs)), stats.meanMAC);

%% 8. Mode shape animation (optional)
% Build a stick geometry: one node per storey, one channel per node,
% all measuring horizontally (azimuth 0, elevation 0).
g = oma.GeometryProcessor();
for k = 0:sys.nDof
    g.addNode(num2str(k), [0, 0, k * 3.0]);   % 3 m storey height
    if k > 0; g.addLine(num2str(k-1), num2str(k)); end
end
prep.addChanDofs([(1:6).', (1:6).', zeros(6,1), zeros(6,1)]);

mp = oma.ModeShapePlot(g, prep, fId, dId, phiId);
mp.draw(1);
mp.macMatrix();

% mp.animate(1);                        % live animation
% mp.saveAnimation(1, 'mode01.gif');    % write a GIF
