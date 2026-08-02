classdef StabilCluster < oma.StabilCalc
%STABILCLUSTER Automatic, threshold-free mode selection by multi-stage clustering.
%
%   Replaces the manual reading of a stabilization diagram with a three-stage
%   unsupervised procedure. Nothing has to be tuned: every threshold is
%   derived from the data itself.
%
%   WORKFLOW
%   --------
%       sc = oma.StabilCluster(ssi);
%       sc.automaticClearing();        % stage 1: drop spurious poles
%       sc.automaticClassification();  % stage 2: group into physical modes
%       sc.automaticSelection();       % stage 3: one representative per mode
%       [f, d, phi] = sc.getSelectedModalValues();
%
%   Or simply
%       [f, d, phi] = sc.runAutomatic();
%
%   THE THREE STAGES
%   ----------------
%   1. CLEARING. Every pole is described by the vector of its smallest
%      differences to the previous order: [d_lambda, d_f, d_zeta, d_MAC, d_MP].
%      Those are log-transformed and whitened, then split by 2-means into a
%      "possibly physical" and a "certainly spurious" group. Because physical
%      poles have systematically smaller differences, the split needs no
%      threshold.
%
%   2. CLASSIFICATION. The surviving poles are clustered hierarchically
%      (average linkage) using the proximity measure
%
%          d_ij = w_lambda * |lambda_i - lambda_j| / max(|lambda_i|,|lambda_j|)
%                 + w_MAC  * (1 - MAC(phi_i, phi_j))
%
%      cut at the 95th percentile of the intra-cluster distances found in
%      stage 1. Each resulting cluster is one candidate physical mode.
%
%   3. SELECTION. Clusters are split by 2-means on their population: real
%      modes appear at nearly every order and so form large clusters. From
%      each retained cluster the multivariate median pole (in frequency and
%      damping) is returned as the representative.
%
%   Port of pyOMA.core.StabilDiagram.StabilCluster. The k-means and
%   average-linkage routines are implemented inline, so no Statistics and
%   Machine Learning Toolbox is required.
%
%   Reference
%     Reynders, Houbrechts & De Roeck (2012), "Fully automated (operational)
%     modal analysis", MSSP 29.
%
%   See also OMA.STABILCALC, OMA.STABCRITERIA.

%   SPDX-License-Identifier: GPL-3.0-or-later
%   Copyright (C) 2015-2025  Simon Marwitz, Volkmar Zabel et al. (original Python)

    properties
        numIter      (1,1) double = 30    % k-means iterations
        weightLambda (1,1) double = 1     % weight of the pole distance
        weightMAC    (1,1) double = 1     % weight of the shape distance
    end

    properties (SetAccess = protected)
        maskAutoclear      logical = []
        threshold          double  = []
        clusterAssignments double  = []
        poleIndexMap       double  = []   % (nPoles x 2) [row, pole] of cleared poles
        nrPoles            double  = []
        selectClusters     logical = []
        selectionCutOff    double  = []
        useStabil          (1,1) logical = false
        proximityMatrix    double  = []
    end

    methods
        function obj = StabilCluster(modalData, prepSignals)
            if nargin < 2; prepSignals = []; end
            obj@oma.StabilCalc(modalData, prepSignals);
        end

        % =================================================================
        function [f, d, phi] = runAutomatic(obj, numModes)
            %RUNAUTOMATIC Run all three stages and return the physical modes.
            %
            %   [F, D, PHI] = OBJ.runAutomatic() picks the number of modes
            %   automatically. OBJ.runAutomatic(N) forces the N most populated
            %   clusters instead.
            if nargin < 2; numModes = 0; end
            obj.automaticClearing();
            obj.automaticClassification();
            obj.automaticSelection(numModes);
            [f, d, phi] = obj.getSelectedModalValues();
        end

        % =================================================================
        function automaticClearing(obj, numIter)
            %AUTOMATICCLEARING Stage 1 -- separate possibly-physical from spurious poles.
            %
            %   Builds the soft-criteria feature vector for every pole, whitens
            %   it, and splits the population with 2-means initialised at
            %   -/+ one standard deviation.
            if nargin >= 2 && ~isempty(numIter)
                if numIter <= 0
                    error('oma:StabilCluster:badNumIter', 'numIter must be positive.');
                end
                obj.numIter = numIter;
            end

            if obj.calcState < 1
                obj.calculateSoftCriteriaMatrices();
            end
            if ~isfield(obj.masks, 'maskPre') || isempty(obj.masks.maskPre)
                obj.calculateStabilizationMasks(oma.StabCriteria());
            end

            fprintf('Clearing physical modes automatically...\n');

            maskPre = obj.masks.maskPre;

            soft = obj.buildSoftCriteriaMatrices();

            % Rows 1-2 (orders 0 and 1) have no meaningful history.
            valid = maskPre;
            valid(1:min(2, size(valid,1)), :) = false;

            idxLin = find(valid);
            nP = numel(idxLin);
            if nP < 4
                error('oma:StabilCluster:tooFewPoles', ...
                    'Only %d usable poles -- increase the maximum model order.', nP);
            end

            features = zeros(nP, numel(soft));
            for k = 1:numel(soft)
                m = soft{k};
                features(:, k) = m(idxLin);
            end

            % log-transform (the differences are strictly positive and span
            % several decades), then whiten
            features(features <= 0) = realmin;
            X = log(features);
            X = X - mean(X, 1);
            sd = std(X, 0, 1); sd(sd == 0) = 1;
            X = X ./ sd;

            % 2-means initialised at -/+ one std dev in every feature
            stdDev = std(X, 0, 1);
            ctrInit = [-stdDev; stdDev];
            assign = oma.StabilCluster.kmeans2(X, ctrInit, obj.numIter);

            nPhysical = sum(assign == 1);
            fprintf('  possibly physical: %d, spurious: %d\n', nPhysical, nP - nPhysical);

            % mask: TRUE means "masked out" (spurious), as in pyOMA
            mask = true(size(maskPre));
            mask(idxLin(assign == 1)) = false;
            obj.maskAutoclear = mask;
            obj.masks.maskAutoclear = ~mask;

            % clearing threshold = 95th percentile of (d_lambda + d_MAC)
            dist = soft{1} + soft{4};
            keptDist = dist(idxLin(assign == 1));
            obj.threshold = oma.util.percentile(keptDist(:), 95);

            obj.calcState = 3;
        end

        % =================================================================
        function automaticClassification(obj, threshold, useStabil)
            %AUTOMATICCLASSIFICATION Stage 2 -- hierarchical clustering into modes.
            %
            %   OBJ.automaticClassification() clusters the cleared poles with
            %   average linkage on the combined pole/shape proximity, cut at
            %   the threshold found in stage 1.
            %
            %   OBJ.automaticClassification(T) forces the cut distance T.
            %   OBJ.automaticClassification([], true) uses the poles that
            %   passed the conventional stabilization criteria instead of the
            %   k-means clearing.
            if nargin < 2; threshold = []; end
            if nargin < 3 || isempty(useStabil); useStabil = false; end

            if obj.calcState < 3 && ~useStabil
                obj.automaticClearing();
            end
            fprintf('Classifying physical modes automatically...\n');

            obj.useStabil = useStabil;
            if useStabil
                maskOut = ~obj.masks.maskStable;
            else
                maskOut = obj.maskAutoclear;
            end

            if ~isempty(threshold); obj.threshold = threshold; end
            if isempty(obj.threshold)
                obj.threshold = obj.autoThreshold(maskOut);
            end

            [lambdaC, mshC, idxMap] = obj.compressModalData(maskOut);
            obj.poleIndexMap = idxMap;

            n = numel(lambdaC);
            if n < 2
                error('oma:StabilCluster:tooFewCleared', ...
                    'Only %d poles survived clearing.', n);
            end

            % proximity = weighted pole distance + shape dissimilarity
            absL = abs(lambdaC(:));
            divL = max(absL, absL.');
            lambdaProx = abs(lambdaC(:) - lambdaC(:).') ./ divL;
            macProx = 1 - oma.util.calculateMAC(mshC, mshC);

            P = obj.weightLambda * lambdaProx + obj.weightMAC * macProx;
            P(P < eps) = 0;
            P = (P + P.') / 2;          % enforce exact symmetry
            P(1:n+1:end) = 0;

            obj.proximityMatrix = P;

            Z = oma.StabilCluster.averageLinkage(P);
            obj.clusterAssignments = oma.StabilCluster.flatClusterByDistance(Z, obj.threshold, n);

            fprintf('  number of classified clusters: %d\n', max(obj.clusterAssignments));
            obj.calcState = 4;
        end

        % =================================================================
        function automaticSelection(obj, number)
            %AUTOMATICSELECTION Stage 3 -- keep the populated clusters, pick a representative.
            %
            %   OBJ.automaticSelection() splits the clusters by population with
            %   2-means and keeps the large ones.
            %   OBJ.automaticSelection(N) keeps the N most populated clusters.
            if nargin < 2 || isempty(number); number = 0; end
            if obj.calcState < 4
                obj.automaticClassification();
            end

            [nrPoles, selectClusters] = obj.determineClusterSelection(number);
            obj.nrPoles        = nrPoles;
            obj.selectClusters = selectClusters;

            fprintf('Number of physical modes: %d\n', sum(selectClusters));

            obj.selectionCutOff = inf;
            for k = 1:numel(nrPoles)
                if ~selectClusters(k)
                    obj.selectionCutOff = min(nrPoles(k), obj.selectionCutOff);
                end
            end

            obj.clearModes();
            for c = 1:numel(selectClusters)
                if ~selectClusters(c); continue; end
                obj.selectClusterRepresentative(c);
            end

            obj.calcState = 5;
        end

        % =================================================================
        function ax = plotClusters(obj, opts)
            %PLOTCLUSTERS Stabilization diagram coloured by cluster assignment.
            arguments
                obj
                opts.axes = []
                opts.freqLim double = []
            end
            if obj.calcState < 4
                obj.automaticClassification();
            end

            if isempty(opts.axes)
                figure('Name', 'Automatic classification', 'Color', 'w');
                ax = axes();
            else
                ax = opts.axes;
            end
            hold(ax, 'on');

            idxMap = obj.poleIndexMap;
            asg = obj.clusterAssignments;
            nC = max(asg);
            cmap = lines(max(nC, 1));

            for c = 1:nC
                sel = asg == c;
                rows = idxMap(sel, 1);
                poles = idxMap(sel, 2);
                fv = arrayfun(@(r, p) obj.maskedFrequencies(r, p), rows, poles);
                plot(ax, fv, rows - 1, '.', 'Color', cmap(c, :), 'MarkerSize', 8);
            end

            if ~isempty(obj.selectModes)
                [f, ~] = obj.getSelectedModalValues();
                for k = 1:numel(f)
                    xline(ax, f(k), 'k--', 'LineWidth', 1);
                end
            end

            xlabel(ax, 'Frequency [Hz]'); ylabel(ax, 'Model order');
            title(ax, sprintf('Automatic classification -- %d clusters', nC));
            grid(ax, 'on');
            if ~isempty(opts.freqLim); xlim(ax, opts.freqLim); end
            hold(ax, 'off');
        end
    end

    % =====================================================================
    methods (Access = protected)
        function soft = buildSoftCriteriaMatrices(obj)
            % Min over the partner axis of each 3-D difference matrix,
            % ignoring the structural zeros (no partner at that slot).
            mats = {obj.lambdaDiffs, obj.freqDiffs, obj.dampDiffs};
            if obj.capabilities.msh
                mats{end+1} = obj.MACDiffs;
                mats{end+1} = obj.MPDiffs;
            end

            zeroMask = obj.freqDiffs == 0;
            soft = cell(1, numel(mats));
            for k = 1:numel(mats)
                m = mats{k};
                m(zeroMask) = inf;              % exclude non-partners from the min
                mn = min(m, [], 3);
                mn(~isfinite(mn)) = 0;
                soft{k} = mn;
            end
        end

        function t = autoThreshold(obj, maskOut)
            zeroMask = obj.freqDiffs == 0;
            lam = obj.lambdaDiffs; lam(zeroMask) = inf;
            mac = obj.MACDiffs;    mac(zeroMask) = inf;
            dist = min(lam, [], 3) + min(mac, [], 3);
            dist(~isfinite(dist)) = 0;
            vals = dist(~maskOut);
            t = oma.util.percentile(vals(:), 95);
        end

        function [lambdaC, mshC, idxMap] = compressModalData(obj, maskOut)
            keep = ~maskOut;
            [rows, poles] = find(keep);
            idxMap = [rows, poles];

            n = numel(rows);
            lambdaC = complex(zeros(n, 1));
            mshC = complex(zeros(size(obj.modalData.modeShapes, 1), n));
            for k = 1:n
                lambdaC(k) = obj.maskedLambda(rows(k), poles(k));
                mshC(:, k) = obj.modalData.modeShapes(:, poles(k), rows(k));
            end
        end

        function [nrPoles, selectClusters] = determineClusterSelection(obj, number)
            asg = obj.clusterAssignments;
            nC = max(asg);
            nrPoles = zeros(nC, 1);
            for c = 1:nC
                nrPoles(c) = sum(asg == c);
            end

            if number == 0
                maxNr = max(nrPoles);
                assign = oma.StabilCluster.kmeans2(nrPoles, [maxNr; 1e-12], obj.numIter);
                selectClusters = assign == 1;      % the "large" group
            else
                [~, order] = sort(nrPoles, 'descend');
                selectClusters = false(nC, 1);
                selectClusters(order(1:min(number, nC))) = true;
            end
        end

        function selectClusterRepresentative(obj, clusterNr)
            % Multivariate median pole of one cluster: repeatedly discard
            % whichever of frequency/damping is furthest from its median until
            % a single pole is left.
            sel = find(obj.clusterAssignments == clusterNr);
            idxMap = obj.poleIndexMap(sel, :);

            fv = arrayfun(@(k) obj.maskedFrequencies(idxMap(k,1), idxMap(k,2)), (1:size(idxMap,1)).');
            dv = arrayfun(@(k) obj.maskedDamping(idxMap(k,1), idxMap(k,2)),     (1:size(idxMap,1)).');

            alive = true(numel(fv), 1);
            while sum(alive) > 1
                dropped = false;
                for v = {fv, dv}
                    vals = v{1}(alive);
                    if numel(vals) <= 1; break; end
                    med = median(vals);
                    lo = min(vals); hi = max(vals);
                    if med - lo <= hi - med
                        target = hi;
                    else
                        target = lo;
                    end
                    aliveIdx = find(alive);
                    hit = aliveIdx(find(v{1}(alive) == target, 1));
                    if ~isempty(hit) && sum(alive) > 1
                        alive(hit) = false;
                        dropped = true;
                    end
                end
                if ~dropped; break; end
            end

            pick = find(alive, 1);
            obj.addMode(idxMap(pick, 1), idxMap(pick, 2));
        end
    end

    % =====================================================================
    methods (Static)
        function assign = kmeans2(X, centroidsInit, numIter)
            %KMEANS2 Lloyd's k-means with fixed initial centroids.
            %
            %   ASSIGN = oma.StabilCluster.kmeans2(X, C0, NITER) assigns each
            %   ROW of X to the nearest of the rows of C0, then iterates.
            %   Equivalent of scipy.cluster.vq.kmeans2 with explicit centroids.
            %   Returns 1-based cluster labels. Empty clusters keep their
            %   previous centroid rather than being re-seeded.
            if isvector(X); X = X(:); end
            C = centroidsInit;
            if isvector(C) && size(X, 2) == 1; C = C(:); end

            k = size(C, 1);
            assign = ones(size(X, 1), 1);

            for it = 1:numIter %#ok<FXUP>
                d2 = zeros(size(X, 1), k);
                for c = 1:k
                    diffs = X - C(c, :);
                    d2(:, c) = sum(diffs.^2, 2);
                end
                [~, newAssign] = min(d2, [], 2);
                if it > 1 && isequal(newAssign, assign); break; end
                assign = newAssign;

                for c = 1:k
                    m = assign == c;
                    if any(m); C(c, :) = mean(X(m, :), 1); end
                end
            end
        end

        function Z = averageLinkage(D)
            %AVERAGELINKAGE UPGMA hierarchical clustering from a distance matrix.
            %
            %   Z = oma.StabilCluster.averageLinkage(D) returns an
            %   ((n-1) x 3) linkage matrix [clusterA, clusterB, distance] in
            %   SciPy/MATLAB convention: singleton observations are numbered
            %   1..n and the cluster formed at step k is numbered n+k.
            %
            %   Implemented directly so that no Statistics and Machine
            %   Learning Toolbox is required.
            n = size(D, 1);
            Z = zeros(n-1, 3);

            active = true(2*n - 1, 1);
            active(n+1:end) = false;
            sizes = ones(2*n - 1, 1);

            % distance table grown to hold the merged clusters
            Dx = inf(2*n - 1);
            Dx(1:n, 1:n) = D;
            Dx(1:(2*n):end) = inf;    % no self-distance

            for step = 1:n-1
                act = find(active);
                sub = Dx(act, act);
                [minVal, lin] = min(sub(:));
                [ii, jj] = ind2sub(size(sub), lin);
                a = act(min(ii, jj));
                b = act(max(ii, jj));

                newIdx = n + step;
                Z(step, :) = [a, b, minVal];

                sizes(newIdx) = sizes(a) + sizes(b);
                active(a) = false; active(b) = false;
                active(newIdx) = true;

                rest = find(active);
                rest(rest == newIdx) = [];
                for r = rest.'
                    dNew = (sizes(a)*Dx(a, r) + sizes(b)*Dx(b, r)) / (sizes(a) + sizes(b));
                    Dx(newIdx, r) = dNew;
                    Dx(r, newIdx) = dNew;
                end
                Dx(newIdx, newIdx) = inf;
            end
        end

        function labels = flatClusterByDistance(Z, threshold, n)
            %FLATCLUSTERBYDISTANCE Cut a linkage tree at a cophenetic distance.
            %
            %   LABELS = oma.StabilCluster.flatClusterByDistance(Z, T, N)
            %   merges only those nodes joined at a distance <= T, and labels
            %   the resulting connected components 1..K.
            %   Equivalent of scipy.cluster.hierarchy.fcluster(..., 'distance').
            parent = (1:(2*n - 1)).';

            for step = 1:size(Z, 1)
                if Z(step, 3) > threshold; continue; end
                a = Z(step, 1); b = Z(step, 2);
                newIdx = n + step;
                ra = oma.StabilCluster.findRoot(parent, a);
                rb = oma.StabilCluster.findRoot(parent, b);
                parent(ra) = newIdx;
                parent(rb) = newIdx;
            end

            roots = zeros(n, 1);
            for i = 1:n
                roots(i) = oma.StabilCluster.findRoot(parent, i);
            end
            [~, ~, labels] = unique(roots);
        end

        function r = findRoot(parent, i)
            r = i;
            while parent(r) ~= r
                r = parent(r);
            end
        end
    end
end
