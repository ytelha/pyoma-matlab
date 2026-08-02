classdef StabilCalc < handle
%STABILCALC Stabilization-diagram criteria, masking and mode selection.
%
%   SD = oma.StabilCalc(MODALDATA) wraps the multi-order result of any
%   identification method (OMA.BRSSICOVREF, OMA.SSIDATAMC, OMA.PLSCF, ...)
%   and turns it into a stabilization diagram.
%
%   WORKFLOW
%   --------
%       sd = oma.StabilCalc(ssi);
%       sd.calculateSoftCriteriaMatrices();          % pole-to-pole differences
%       sd.calculateStabilizationMasks(oma.StabCriteria.recommended());
%       sd.plot();                                    % interactive-ish figure
%       sd.addMode(orderIdx, poleIdx);                % pick a physical mode
%       [f, d, phi] = sd.getSelectedModalValues();
%
%   WHAT A STABILIZATION DIAGRAM IS FOR
%   -----------------------------------
%   Identification is run at many model orders. Physical modes reappear at
%   essentially the same frequency, damping and shape at every order;
%   spurious "noise" modes jump around. Plotting all poles against model
%   order and marking those that repeat lets you read the physical modes off
%   as vertical columns of stable points.
%
%   The criteria are split into
%     * DIFFERENCE criteria, comparing each pole with every pole at the
%       previous order (frequency, damping, MAC), and
%     * ABSOLUTE criteria on a single pole (damping band, MPC, MPD, modal
%       contribution, standard deviations from a variance-estimating method).
%
%   A pole is stable when at least one partner at the previous order passes
%   all active difference criteria AND the pole itself passes all active
%   absolute criteria.
%
%   Port of pyOMA.core.StabilDiagram.StabilCalc.
%
%   See also OMA.STABILCLUSTER, OMA.STABCRITERIA, OMA.MODALBASE.

%   SPDX-License-Identifier: GPL-3.0-or-later
%   Copyright (C) 2015-2025  Simon Marwitz, Volkmar Zabel et al. (original Python)

    properties (SetAccess = protected)
        modalData                     % oma.ModalBase subclass
        prepSignals            = []

        capabilities struct = struct('f', true, 'd', true, 'ev', false, ...
                                     'msh', false, 'std', false, 'MC', false, ...
                                     'MTN', false, 'auto', false)

        % masked/derived arrays, all (maxModelOrder x numSolutions)
        maskedFrequencies double = []
        maskedDamping     double = []
        maskedLambda      double = []
        orderDummy        double = []

        % 3-D difference matrices (order x currentPole x previousPole)
        lambdaDiffs double = []
        freqDiffs   double = []
        dampDiffs   double = []
        MACDiffs    double = []
        MPDDiffs    double = []
        MPDiffs     double = []

        % 2-D absolute matrices (order x pole)
        MPCMatrix double = []
        MPDMatrix double = []
        MPMatrix  double = []

        masks  struct = struct()
        nmasks struct = struct()

        criteria                      % oma.StabCriteria currently applied
        selectModes double = zeros(0, 2)   % [rowIndex, poleIndex]

        calcState (1,1) double = 0    % 0 raw, 1 soft criteria, 2 masks
    end

    properties (Dependent, SetAccess = private)
        numSolutions
        maxModelOrder
        maxFrequency
    end

    methods
        % =================================================================
        function obj = StabilCalc(modalData, prepSignals)
            %STABILCALC Construct from an identification result.
            if ~isa(modalData, 'oma.ModalBase')
                error('oma:StabilCalc:badInput', ...
                    'modalData must be an oma.ModalBase subclass, got %s.', class(modalData));
            end
            if isempty(modalData.modalFrequencies)
                error('oma:StabilCalc:noResults', ...
                    'modalData has no results -- call computeModalParams() first.');
            end
            obj.modalData = modalData;

            if nargin >= 2 && ~isempty(prepSignals)
                obj.prepSignals = prepSignals;
            elseif isprop(modalData, 'prepSignals')
                obj.prepSignals = modalData.prepSignals;
            end

            obj.buildCapabilities();
            obj.initArrays();
        end

        function v = get.numSolutions(obj);  v = size(obj.modalData.modalFrequencies, 2); end
        function v = get.maxModelOrder(obj); v = size(obj.modalData.modalFrequencies, 1); end
        function v = get.maxFrequency(obj)
            if ~isempty(obj.prepSignals)
                v = obj.prepSignals.samplingRate / 2;
            else
                v = max(obj.maskedFrequencies(:), [], 'omitnan');
            end
        end

        % =================================================================
        function calculateSoftCriteriaMatrices(obj, verbose)
            %CALCULATESOFTCRITERIAMATRICES Pole-to-pole differences across orders.
            %
            %   Fills the 3-D arrays freqDiffs, dampDiffs, lambdaDiffs, MACDiffs,
            %   MPDDiffs, MPDiffs. Element (o, i, j) compares pole i at order o
            %   with pole j at order o-1. Relative differences are normalised by
            %   the LARGER of the two magnitudes, which keeps the measure
            %   symmetric and bounded.
            %
            %   Also fills the 2-D absolute matrices MPCMatrix, MPDMatrix,
            %   MPMatrix.
            %
            %   This is the expensive step (O(nOrders * nPoles^2 * nChannels)
            %   for the MAC part); it is done once and reused by every
            %   subsequent masking call.
            if nargin < 2; verbose = true; end

            maxOrder = obj.maxModelOrder;
            nSol     = obj.numSolutions;
            cap      = obj.capabilities;

            shape3d = [maxOrder, nSol, nSol];
            shape2d = [maxOrder, nSol];

            obj.lambdaDiffs = zeros(shape3d);
            obj.freqDiffs   = zeros(shape3d);
            obj.dampDiffs   = zeros(shape3d);

            if cap.msh
                obj.MACDiffs  = zeros(shape3d);
                obj.MPDDiffs  = zeros(shape3d);
                obj.MPDiffs   = zeros(shape3d);
                obj.MPCMatrix = zeros(shape2d);
                obj.MPDMatrix = zeros(shape2d);
                obj.MPMatrix  = zeros(shape2d);
            end

            prev = obj.orderState(1);

            pb = oma.util.progressBar(maxOrder-1, 'Checking stabilisation criteria', verbose);
            for o = 2:maxOrder
                pb.step();
                curr = obj.orderState(o);
                if curr.length == 0
                    continue
                end

                if prev.length > 0
                    if cap.ev
                        obj.lambdaDiffs(o, curr.nze, 1:prev.length) = ...
                            obj.relDiffMatrix(prev.lambda, curr.lambda);
                    end
                    obj.freqDiffs(o, curr.nze, 1:prev.length) = ...
                        obj.relDiffMatrix(prev.freq, curr.freq);
                    obj.dampDiffs(o, curr.nze, 1:prev.length) = ...
                        obj.relDiffMatrix(prev.damp, curr.damp);

                    if cap.msh
                        macDiffs = 1 - oma.util.calculateMAC(prev.msh, curr.msh);   % prev x curr
                        obj.MACDiffs(o, curr.nze, 1:prev.length) = macDiffs.';
                        obj.MPDDiffs(o, curr.nze, 1:prev.length) = ...
                            obj.relDiffMatrix(prev.MPD, curr.MPD);
                        obj.MPDiffs(o, curr.nze, 1:prev.length) = ...
                            obj.relDiffMatrix(prev.MPnew, curr.MPnew);
                    end
                end

                if cap.msh
                    obj.MPCMatrix(o, curr.nze) = oma.util.calculateMPC(curr.msh);
                    obj.MPDMatrix(o, curr.nze) = curr.MPD;
                    obj.MPMatrix(o, curr.nze)  = curr.MP;
                end

                prev = curr;
            end
            pb.done();

            obj.calcState = 1;
        end

        % =================================================================
        function calculateStabilizationMasks(obj, criteria)
            %CALCULATESTABILIZATIONMASKS Apply thresholds and build the masks.
            %
            %   OBJ.calculateStabilizationMasks(C) with C an OMA.STABCRITERIA
            %   builds
            %     masks.maskPre      valid poles inside the order range
            %     masks.maskAd       damping band
            %     masks.maskMpc      MPC >= mpcMin
            %     masks.maskMpd      MPD <= mpdMax
            %     masks.maskMC       modal contribution >= MCMin
            %     masks.maskDf/Dd/Dmac   difference criteria
            %     masks.maskStable   the AND of everything
            %
            %   nmasks holds the complementary "unstable in exactly this
            %   criterion" masks used for colour-coding the plot.
            if nargin < 2 || isempty(criteria); criteria = oma.StabCriteria(); end
            if ~isa(criteria, 'oma.StabCriteria')
                error('oma:StabilCalc:badCriteria', 'criteria must be an oma.StabCriteria.');
            end
            if obj.calcState < 1
                obj.calculateSoftCriteriaMatrices();
            end

            obj.criteria = criteria;
            obj.masks = struct();

            maskPre = obj.computeMaskPre(criteria.orderRange);
            obj.masks.maskPre = maskPre;

            obj.applyAbsoluteMasks(maskPre, criteria);

            stableMask = obj.combineIntoStableMask(maskPre, criteria);
            obj.masks.maskStable = stableMask;
            obj.nmasks = obj.buildNmasks(stableMask);

            obj.calcState = 2;
        end

        function updateStabilizationMasks(obj, varargin)
            %UPDATESTABILIZATIONMASKS Change some thresholds and re-mask.
            %
            %   OBJ.updateStabilizationMasks('dfMax', 0.02) keeps every other
            %   criterion and recomputes the masks.
            c = obj.criteria;
            if isempty(c); c = oma.StabCriteria(); end
            for k = 1:2:numel(varargin)
                c.(varargin{k}) = varargin{k+1};
            end
            obj.calculateStabilizationMasks(c);
        end

        function mask = getStabilizationMask(obj, name)
            %GETSTABILIZATIONMASK Logical mask of poles satisfying a criterion.
            %
            %   M = OBJ.getStabilizationMask('maskStable') returns TRUE where
            %   the pole is stable. Valid names are the fields of OBJ.masks.
            if ~isfield(obj.nmasks, name)
                warning('oma:StabilCalc:noMask', ...
                    'Mask ''%s'' not available; falling back to maskPre.', name);
                name = 'maskPre';
            end
            mask = obj.nmasks.(name);
            if ~strcmp(name, 'maskStable') && ~strcmp(name, 'maskPre')
                mask = ~mask;
            end
        end

        % =================================================================
        function addMode(obj, row, pole)
            %ADDMODE Mark the pole at (ROW, POLE) as a selected physical mode.
            %   ROW is the array row index (= model order + 1).
            if any(all(obj.selectModes == [row, pole], 2)); return; end
            obj.selectModes(end+1, :) = [row, pole];
        end

        function removeMode(obj, row, pole)
            %REMOVEMODE Unselect a previously selected pole.
            hit = all(obj.selectModes == [row, pole], 2);
            obj.selectModes(hit, :) = [];
        end

        function clearModes(obj)
            %CLEARMODES Unselect every mode.
            obj.selectModes = zeros(0, 2);
        end

        function [f, d, phi, orders, mpc, mpd, mc] = getSelectedModalValues(obj)
            %GETSELECTEDMODALVALUES Modal parameters of the selected poles.
            %
            %   [F, D, PHI] = OBJ.getSelectedModalValues() returns the
            %   frequencies [Hz], damping ratios [%] and mode shapes of the
            %   poles selected via ADDMODE or automatic selection, sorted by
            %   ascending frequency.
            %
            %   [F, D, PHI, ORDERS, MPC, MPD, MC] additionally returns the
            %   model order each mode was taken from and its quality metrics.
            sel = obj.selectModes;
            n = size(sel, 1);
            f = zeros(n, 1); d = zeros(n, 1);
            orders = zeros(n, 1); mpc = nan(n, 1); mpd = nan(n, 1); mc = nan(n, 1);
            nCh = size(obj.modalData.modeShapes, 1);
            phi = complex(zeros(nCh, n));

            for k = 1:n
                r = sel(k, 1); p = sel(k, 2);
                f(k) = obj.modalData.modalFrequencies(r, p);
                d(k) = obj.modalData.modalDamping(r, p);
                phi(:, k) = obj.modalData.modeShapes(:, p, r);
                orders(k) = r - 1;
                if ~isempty(obj.MPCMatrix); mpc(k) = obj.MPCMatrix(r, p); end
                if ~isempty(obj.MPDMatrix); mpd(k) = obj.MPDMatrix(r, p); end
                if obj.capabilities.MC
                    mc(k) = real(obj.modalData.modalContributions(r, p));
                end
            end

            [f, srt] = sort(f);
            d = d(srt); phi = phi(:, srt); orders = orders(srt);
            mpc = mpc(srt); mpd = mpd(srt); mc = mc(srt);
        end

        function T = resultsTable(obj)
            %RESULTSTABLE Selected modes as a MATLAB table.
            [f, d, ~, orders, mpc, mpd, mc] = obj.getSelectedModalValues();
            T = table((1:numel(f)).', f, d, orders, mpc, mpd, mc, ...
                'VariableNames', {'Mode', 'Frequency_Hz', 'Damping_pct', ...
                                  'ModelOrder', 'MPC', 'MPD_deg', 'ModalContrib'});
        end

        function exportResults(obj, fname)
            %EXPORTRESULTS Write the selected modes to a text file.
            [f, d, phi, orders, mpc, mpd, mc] = obj.getSelectedModalValues();
            fid = fopen(fname, 'w');
            if fid < 0
                error('oma:StabilCalc:cannotWrite', 'Could not open %s for writing.', fname);
            end
            c = onCleanup(@() fclose(fid));

            fprintf(fid, 'Modal Parameters -- %s\n', obj.modalData.setupName);
            fprintf(fid, 'Method: %s\n', class(obj.modalData));
            fprintf(fid, 'Generated: %s\n\n', ...
                char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));

            fprintf(fid, '%-6s %-14s %-12s %-8s %-8s %-9s %-9s\n', ...
                'Mode', 'Frequency[Hz]', 'Damping[%]', 'Order', 'MPC', 'MPD[deg]', 'MC');
            for k = 1:numel(f)
                fprintf(fid, '%-6d %-14.6f %-12.5f %-8d %-8.4f %-9.3f %-9.4f\n', ...
                    k, f(k), d(k), orders(k), mpc(k), mpd(k), mc(k));
            end

            fprintf(fid, '\nMode shapes (magnitude / phase [deg])\n');
            hdr = '';
            if ~isempty(obj.prepSignals); hdr = 'Channel'; end
            fprintf(fid, '%-14s', hdr);
            fprintf(fid, '%-22s', compose('%.4f Hz', f));
            fprintf(fid, '\n');
            for ch = 1:size(phi, 1)
                if ~isempty(obj.prepSignals)
                    fprintf(fid, '%-14s', obj.prepSignals.channelHeaders{ch});
                else
                    fprintf(fid, '%-14d', ch);
                end
                for k = 1:numel(f)
                    fprintf(fid, '%10.5f/%-10.2f', abs(phi(ch, k)), rad2deg(angle(phi(ch, k))));
                end
                fprintf(fid, '\n');
            end
        end

        % =================================================================
        function ax = plot(obj, opts)
            %PLOT Draw the stabilization diagram.
            %
            %   OBJ.plot() plots every pole as frequency (x) against model
            %   order (y), stable poles filled and unstable poles greyed out,
            %   over the singular-value spectrum of the PSD when signals are
            %   available.
            %
            %   Name-value options
            %     'axes'      target axes
            %     'freqLim'   [fmin fmax] in Hz
            %     'showSpec'  overlay the SV-PSD background (default true)
            arguments
                obj
                opts.axes = []
                opts.freqLim double = []
                opts.showSpec (1,1) logical = true
            end

            if obj.calcState < 2
                obj.calculateStabilizationMasks(oma.StabCriteria.recommended());
            end

            if isempty(opts.axes)
                figure('Name', 'Stabilization diagram', 'Color', 'w');
                ax = axes();
            else
                ax = opts.axes;
            end
            hold(ax, 'on');

            F = obj.maskedFrequencies;
            O = obj.orderDummy;
            stable = obj.masks.maskStable;
            pre    = obj.masks.maskPre;

            % background: singular values of the PSD
            if opts.showSpec && ~isempty(obj.prepSignals)
                try
                    sv = obj.prepSignals.svPSD();
                    fr = obj.prepSignals.freqs;
                    svdb = 20*log10(abs(sv(1, :)) / max(abs(sv(1, :))));
                    yy = (svdb - min(svdb)) / (max(svdb) - min(svdb)) * obj.maxModelOrder;
                    plot(ax, fr, yy, 'Color', [0.75 0.75 0.75], 'LineWidth', 1);
                catch
                    % spectrum is optional decoration
                end
            end

            unstable = pre & ~stable;
            plot(ax, F(unstable), O(unstable), '.', 'Color', [0.7 0.7 0.7], ...
                'MarkerSize', 4, 'DisplayName', 'unstable');
            plot(ax, F(stable), O(stable), 'k+', 'MarkerSize', 5, ...
                'LineWidth', 0.8, 'DisplayName', 'stable');

            if ~isempty(obj.selectModes)
                [f, ~] = obj.getSelectedModalValues();
                for k = 1:numel(f)
                    xline(ax, f(k), 'r--', 'LineWidth', 1);
                end
            end

            xlabel(ax, 'Frequency [Hz]');
            ylabel(ax, 'Model order');
            title(ax, sprintf('Stabilization diagram -- %s', class(obj.modalData)));
            grid(ax, 'on');
            legend(ax, 'Location', 'best');
            if ~isempty(opts.freqLim)
                xlim(ax, opts.freqLim);
            elseif ~isempty(obj.prepSignals)
                xlim(ax, [0, obj.maxFrequency]);
            end
            ylim(ax, [0, obj.maxModelOrder]);
            hold(ax, 'off');
        end
    end

    % =====================================================================
    methods (Access = protected)
        function buildCapabilities(obj)
            md = obj.modalData;
            c = struct();
            c.f   = ~isempty(md.modalFrequencies);
            c.d   = ~isempty(md.modalDamping);
            c.ev  = ~isempty(md.eigenvalues) && any(md.eigenvalues(:) ~= 0);
            c.msh = ~isempty(md.modeShapes);
            c.MC  = ~isempty(md.modalContributions);
            c.std = isprop(md, 'stdFrequencies') && ~isempty(md.stdFrequencies);
            c.MTN = isprop(md, 'modalTransferNorms') && ~isempty(md.modalTransferNorms);
            c.auto = false;
            obj.capabilities = c;
        end

        function initArrays(obj)
            md = obj.modalData;
            F = md.modalFrequencies;
            obj.maskedFrequencies = F;
            obj.maskedDamping     = md.modalDamping;
            if obj.capabilities.ev
                obj.maskedLambda = md.eigenvalues;
            else
                obj.maskedLambda = complex(zeros(size(F)));
            end
            % row r holds model order r-1
            obj.orderDummy = repmat((0:size(F,1)-1).', 1, size(F, 2));
        end

        function st = orderState(obj, o)
            % Extract the non-zero poles at array row o and their metrics.
            cap = obj.capabilities;
            md  = obj.modalData;

            if cap.ev
                row = obj.maskedLambda(o, :);
                nze = find(~isnan(imag(row)) & imag(row) ~= 0);
            else
                row = obj.maskedFrequencies(o, :);
                nze = find(~isnan(row) & row ~= 0);
            end

            st = struct();
            st.nze    = nze;
            st.length = numel(nze);
            st.freq   = obj.maskedFrequencies(o, nze).';
            st.damp   = md.modalDamping(o, nze).';
            if cap.ev
                st.lambda = obj.maskedLambda(o, nze).';
            end
            if cap.msh && st.length > 0
                msh = squeeze(md.modeShapes(:, nze, o));
                if isvector(msh) && st.length == 1; msh = msh(:); end
                st.msh = msh;
                [mpd, mp] = oma.util.calculateMPD(msh);
                st.MPD = mpd(:);
                st.MP  = mp(:);
                mpn = mp(:);
                mpn(mpn > 90) = mpn(mpn > 90) - 180;   % fold into [-90, 90]
                st.MPnew = mpn;
            elseif cap.msh
                st.msh = zeros(size(md.modeShapes, 1), 0);
                st.MPD = []; st.MP = []; st.MPnew = [];
            end
        end

        function maskPre = computeMaskPre(obj, orderRange)
            F = obj.maskedFrequencies;
            maskPre = ~isnan(F) & F ~= 0;

            if ~isempty(orderRange)
                start = max(0, orderRange(1));
                step  = orderRange(2);
                stop  = min(orderRange(3), obj.maxModelOrder);
                maskOrder = false(size(maskPre));
                for o = start:step:stop-1
                    maskOrder = maskOrder | (obj.orderDummy == o);
                end
                maskPre = maskPre & maskOrder;
            end
        end

        function applyAbsoluteMasks(obj, maskPre, c)
            md = obj.modalData;

            if ~isempty(c.dRange)
                if numel(c.dRange) ~= 2
                    error('oma:StabilCalc:badDRange', 'dRange must have 2 elements.');
                end
                obj.masks.maskAd = maskPre & ...
                    md.modalDamping >= c.dRange(1) & md.modalDamping <= c.dRange(2);
            end

            if ~isempty(c.mpcMin) && obj.capabilities.msh
                obj.masks.maskMpc = maskPre & (obj.MPCMatrix >= c.mpcMin);
            end
            if ~isempty(c.mpdMax) && obj.capabilities.msh
                obj.masks.maskMpd = maskPre & (obj.MPDMatrix <= c.mpdMax);
            end

            if ~isempty(c.MCMin) && obj.capabilities.MC
                mc = md.modalContributions;
                if ~isreal(mc); mc = abs(mc); end
                obj.masks.maskMC = maskPre & (mc >= c.MCMin);
            end

            if obj.capabilities.std
                nb = md.numBlocks;
                tFactor = obj.tPpf95(nb);
                sq = sqrt(nb);
                if ~isempty(c.stdfMax)
                    obj.masks.maskStdf = maskPre & ...
                        (tFactor * md.stdFrequencies / sq <= c.stdfMax);
                end
                if ~isempty(c.stddMax)
                    obj.masks.maskStdd = maskPre & ...
                        (tFactor * md.stdDamping / sq <= c.stddMax);
                end
            end
        end

        function stableMask = combineIntoStableMask(obj, maskPre, c)
            fullMasks = {};

            if ~isempty(c.dfMax)
                m = (obj.freqDiffs ~= 0) & (obj.freqDiffs <= c.dfMax);
                obj.masks.maskDf = maskPre & any(m, 3);
                fullMasks{end+1} = m; %#ok<AGROW>
            end
            if ~isempty(c.ddMax)
                m = (obj.dampDiffs ~= 0) & (obj.dampDiffs <= c.ddMax);
                obj.masks.maskDd = maskPre & any(m, 3);
                fullMasks{end+1} = m; %#ok<AGROW>
            end
            if ~isempty(c.dmacMax) && obj.capabilities.msh
                m = (obj.MACDiffs ~= 0) & (obj.MACDiffs <= c.dmacMax);
                obj.masks.maskDmac = maskPre & any(m, 3);
                fullMasks{end+1} = m; %#ok<AGROW>
            end

            if ~isempty(fullMasks)
                % A pole is stable only if ONE partner satisfies ALL the
                % difference criteria at once -- hence AND over criteria in
                % 3-D, then ANY over the partner axis.
                comb = true(size(fullMasks{1}));
                for k = 1:numel(fullMasks)
                    comb = comb & fullMasks{k};
                end
                stableMask = any(comb, 3);
            else
                stableMask = maskPre;
            end

            skip = {'maskStable', 'maskAutosel', 'maskAutoclear'};
            fn = fieldnames(obj.masks);
            for k = 1:numel(fn)
                if ismember(fn{k}, skip); continue; end
                stableMask = stableMask & obj.masks.(fn{k});
            end
        end

        function nmasks = buildNmasks(obj, stableMask)
            skip = {'maskPre', 'maskStable', 'maskAutosel', 'maskAutoclear'};
            fn = fieldnames(obj.masks);
            nmasks = struct();

            for k = 1:numel(fn)
                nmasks.(fn{k}) = ~stableMask;
            end
            for k = 1:numel(fn)
                nname = fn{k};
                if ismember(nname, skip); continue; end
                nmask = nmasks.(nname);
                for j = 1:numel(fn)
                    name = fn{j};
                    if ismember(name, skip); continue; end
                    if strcmp(name, nname)
                        nmask = nmask & ~obj.masks.(name);
                    else
                        nmask = nmask & obj.masks.(name);
                    end
                end
                nmasks.(nname) = nmask;
            end

            nmasks.maskStable = stableMask;
            nmasks.maskPre    = obj.masks.maskPre;
            if isfield(obj.masks, 'maskAutoclear')
                nmasks.maskAutoclear = ~obj.masks.maskAutoclear;
            end
        end
    end

    % =====================================================================
    methods (Static)
        function D = relDiffMatrix(prevVals, currVals)
            %RELDIFFMATRIX Symmetric relative differences between two pole sets.
            %
            %   D = oma.StabilCalc.relDiffMatrix(P, C) returns a
            %   (numel(C) x numel(P)) matrix
            %
            %       D(i,j) = |P_j - C_i| / max(|P_j|, |C_i|)
            %
            %   Normalising by the LARGER magnitude keeps D in [0, 2] and makes
            %   the measure symmetric, so a 1 % threshold means the same thing
            %   whichever pole is bigger.
            prevVals = prevVals(:);
            currVals = currVals(:);

            P = repmat(prevVals, 1, numel(currVals));     % nPrev x nCurr
            C = repmat(currVals.', numel(prevVals), 1);   % nPrev x nCurr

            divisor = max(abs(P), abs(C));
            D = abs((P - C) ./ divisor).';                % nCurr x nPrev
            D(~isfinite(D)) = 0;
        end

        function t = tPpf95(nu)
            %TPPF95 95th percentile of Student's t with NU degrees of freedom.
            %   Uses tinv when the Statistics Toolbox is present, otherwise a
            %   Cornish-Fisher expansion accurate to ~1e-3 for nu >= 3.
            if exist('tinv', 'file') == 2
                t = tinv(0.95, nu);
                return
            end
            z = 1.6448536269514722;      % standard normal 95th percentile
            g1 = (z^3 + z) / 4;
            g2 = (5*z^5 + 16*z^3 + 3*z) / 96;
            g3 = (3*z^7 + 19*z^5 + 17*z^3 - 15*z) / 384;
            t = z + g1./nu + g2./nu.^2 + g3./nu.^3;
        end
    end
end
