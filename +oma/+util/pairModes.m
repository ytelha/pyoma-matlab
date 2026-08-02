function [indsA, indsB, unpA, unpB] = pairModes(freqA, freqB, shapesA, shapesB, opts)
%PAIRMODES Pair two sets of modes by frequency proximity and shape similarity.
%
%   [IA, IB, UA, UB] = oma.util.pairModes(FA, FB, PHIA, PHIB) greedily pairs the
%   modes of set A with those of set B. The two sets may have different sizes and
%   both may contain modes with no counterpart.
%
%   [...] = oma.util.pairModes(..., 'freqThresh', 0.2, 'macThresh', 0.8) sets the
%   acceptance thresholds: a candidate pair is accepted only if the relative
%   frequency difference is below freqThresh AND the MAC exceeds macThresh.
%
%   Algorithm (identical to pyOMA.core.PostProcessingTools.pair_modes):
%     1. Build the relative-frequency-difference matrix
%            delta(i,j) = |fB_j - fA_i| / (0.5*(fB_j + fA_i))
%        and the MAC matrix.
%     2. Repeatedly take the global minimum of delta. If that row is also the
%        best match for another column (or vice versa), the ambiguity is
%        resolved in favour of the highest MAC.
%     3. Accept or reject against the thresholds, then mask out the whole row
%        and column and continue until every entry is masked.
%
%   Outputs
%     IA, IB   1-based indices of paired modes, sorted by ascending fA
%     UA, UB   1-based indices of modes that could not be paired
%
%   See also OMA.UTIL.COMPAREMODES, OMA.UTIL.CALCULATEMAC.

%   SPDX-License-Identifier: GPL-3.0-or-later

arguments
    freqA   (:,1) double
    freqB   (:,1) double
    shapesA double
    shapesB double
    opts.freqThresh (1,1) double = 0.2
    opts.macThresh  (1,1) double = 0.8
end

nA = numel(freqA);
nB = numel(freqB);

% ---- relative frequency difference and MAC matrices ---------------------
deltaMatrix = abs((freqB.' - freqA) ./ (0.5 * (freqB.' + freqA)));   % nA x nB
macMatrix   = oma.util.calculateMAC(shapesA, shapesB);               % nA x nB

% masked entries are represented by NaN
deltaMatrix(isnan(deltaMatrix)) = NaN;

indicesA = zeros(0, 1);
indicesB = zeros(0, 1);

while ~all(isnan(deltaMatrix(:)))
    [~, linIdx] = min(deltaMatrix(:), [], 'omitnan');
    [row, col]  = ind2sub([nA, nB], linIdx);

    [colInd, keepCol] = findColAmbiguity(deltaMatrix, row, col);
    [rowInd, keepRow] = findRowAmbiguity(deltaMatrix, row, col);

    [row, col] = resolveCandidate(row, col, rowInd, colInd, keepRow, keepCol, macMatrix);

    if deltaMatrix(row, col) < opts.freqThresh && macMatrix(row, col) > opts.macThresh
        indicesA(end+1, 1) = row;   %#ok<AGROW>
        indicesB(end+1, 1) = col;   %#ok<AGROW>
    end

    deltaMatrix(row, :) = NaN;
    deltaMatrix(:, col) = NaN;
end

[~, sortInds] = sort(freqA(indicesA));
indsA = indicesA(sortInds);
indsB = indicesB(sortInds);

unpA = setdiff((1:nA).', indsA);
unpB = setdiff((1:nB).', indsB);
end

% ---------------------------------------------------------------------------
function [colInd, unambiguous] = findColAmbiguity(deltaMatrix, row, col)
% Is ROW also the best match for some OTHER column?
for c = 1:size(deltaMatrix, 2)
    if c == col;                        continue; end
    if all(isnan(deltaMatrix(:, c)));   continue; end
    [~, r] = min(deltaMatrix(:, c), [], 'omitnan');
    if r == row
        colInd = c; unambiguous = false; return
    end
end
colInd = col; unambiguous = true;
end

% ---------------------------------------------------------------------------
function [rowInd, unambiguous] = findRowAmbiguity(deltaMatrix, row, col)
% Is COL also the best match for some OTHER row?
for r = 1:size(deltaMatrix, 1)
    if r == row;                        continue; end
    if all(isnan(deltaMatrix(r, :)));   continue; end
    [~, c] = min(deltaMatrix(r, :), [], 'omitnan');
    if c == col
        rowInd = r; unambiguous = false; return
    end
end
rowInd = row; unambiguous = true;
end

% ---------------------------------------------------------------------------
function [row, col] = resolveCandidate(row, col, rowInd, colInd, keepRow, keepCol, macMatrix)
% Break an ambiguous match in favour of the highest MAC.
if keepRow && keepCol
    return
end
candidates = [macMatrix(rowInd, col), macMatrix(row, colInd), macMatrix(row, col)];
[~, best] = max(candidates, [], 'omitnan');
switch best
    case 1
        row = rowInd;
    case 2
        col = colInd;
    otherwise
        % keep (row, col)
end
end
