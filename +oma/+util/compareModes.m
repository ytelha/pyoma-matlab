function stats = compareModes(fA, dA, phiA, fB, dB, phiB, opts)
%COMPAREMODES Pair, compare and plot two sets of identified modes.
%
%   STATS = oma.util.compareModes(FA, DA, PHIA, FB, DB, PHIB) pairs set A with
%   set B (see OMA.UTIL.PAIRMODES), prints summary statistics, and draws the
%   full MAC matrix with the accepted pairs marked. Damping values DA, DB are
%   expected in PERCENT.
%
%   STATS = oma.util.compareModes(..., 'plot', false) suppresses the figure.
%   STATS = oma.util.compareModes(..., 'freqThresh', 0.2, 'macThresh', 0.8)
%   forwards the pairing thresholds.
%
%   STATS is a struct with fields
%     indsA, indsB   indices of paired modes
%     unpA,  unpB    indices of unpaired modes
%     freqDiffs      fA(paired) - fB(paired)                 [Hz]
%     dampDiffs      dA(paired) - dB(paired)                 [%]
%     macs           MAC of each paired mode
%     macMatrix      full MAC matrix (numel(fA) x numel(fB))
%     meanFreqDiff, stdFreqDiff, meanDampDiff, stdDampDiff, meanMAC
%
%   Typical uses: comparing an OMA identification against an FE model, against
%   a second measurement campaign, or comparing two identification methods run
%   on the same data.
%
%   Port of pyOMA.core.PostProcessingTools.compare_modes.
%
%   See also OMA.UTIL.PAIRMODES, OMA.UTIL.CALCULATEMAC.

%   SPDX-License-Identifier: GPL-3.0-or-later

arguments
    fA   (:,1) double
    dA   (:,1) double
    phiA double
    fB   (:,1) double
    dB   (:,1) double
    phiB double
    opts.freqThresh (1,1) double  = 0.2
    opts.macThresh  (1,1) double  = 0.8
    opts.plot       (1,1) logical = true
    opts.verbose    (1,1) logical = true
end

[indsA, indsB, unpA, unpB] = oma.util.pairModes(fA, fB, phiA, phiB, ...
    'freqThresh', opts.freqThresh, 'macThresh', opts.macThresh);

macMatrix = oma.util.calculateMAC(phiA, phiB);

stats = struct('indsA', indsA, 'indsB', indsB, 'unpA', unpA, 'unpB', unpB, ...
    'macMatrix', macMatrix);

if isempty(indsA)
    warning('oma:util:compareModes:noPairs', ...
        ['Could not match any modes. Consider raising freqThresh (%g) ', ...
         'or lowering macThresh (%g).'], opts.freqThresh, opts.macThresh);
    [stats.freqDiffs, stats.dampDiffs, stats.macs] = deal([]);
    return
end

if max(dA) <= 1
    warning('oma:util:compareModes:dampUnits', ...
        'First set damping values do not seem to be given in percent.');
end
if max(dB) <= 1
    warning('oma:util:compareModes:dampUnits', ...
        'Second set damping values do not seem to be given in percent.');
end

freqDiffs = fA(indsA) - fB(indsB);
dampDiffs = dA(indsA) - dB(indsB);
macs      = macMatrix(sub2ind(size(macMatrix), indsA, indsB));

stats.freqDiffs    = freqDiffs;
stats.dampDiffs    = dampDiffs;
stats.macs         = macs;
stats.meanFreqDiff = mean(freqDiffs, 'omitnan');
stats.stdFreqDiff  = std(freqDiffs, 0, 'omitnan');
stats.meanDampDiff = mean(dampDiffs, 'omitnan');
stats.stdDampDiff  = std(dampDiffs, 0, 'omitnan');
stats.meanMAC      = mean(macs, 'omitnan');
stats.stdMAC       = std(macs, 0, 'omitnan');

if opts.verbose
    fprintf('\nStatistics on identification (%d paired modes):\n', numel(indsA));
    fprintf('  df   = %8.4f +/- %.4f Hz\n', stats.meanFreqDiff, stats.stdFreqDiff);
    fprintf('  dd   = %8.4f +/- %.4f %%\n', stats.meanDampDiff, stats.stdDampDiff);
    fprintf('  MAC  = %8.4f +/- %.4f\n',    stats.meanMAC,      stats.stdMAC);
    fprintf('  unpaired: %d in set A, %d in set B\n\n', numel(unpA), numel(unpB));

    fprintf('  %-4s %-10s %-10s %-9s %-9s %-7s\n', ...
        '#', 'fA [Hz]', 'fB [Hz]', 'dA [%]', 'dB [%]', 'MAC');
    for k = 1:numel(indsA)
        fprintf('  %-4d %-10.4f %-10.4f %-9.3f %-9.3f %-7.4f\n', k, ...
            fA(indsA(k)), fB(indsB(k)), dA(indsA(k)), dB(indsB(k)), macs(k));
    end
    fprintf('\n');
end

if opts.plot
    figure('Name', 'compareModes: MAC matrix', 'Color', 'w');
    imagesc(macMatrix, [0 1]);
    colormap(flipud(parula)); colorbar;
    axis image;
    set(gca, 'XAxisLocation', 'top');
    xticks(1:numel(fB)); yticks(1:numel(fA));
    xticklabels(compose('%.2f Hz', fB)); xtickangle(90);
    yticklabels(compose('%.2f Hz', fA));
    xlabel('set B'); ylabel('set A');
    hold on;
    plot(indsB, indsA, 'r+', 'MarkerSize', 12, 'LineWidth', 1.5);
    title(sprintf('MAC matrix -- %d pairs marked', numel(indsA)));
    hold off;
end
end
