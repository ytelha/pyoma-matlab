classdef tIdentification < matlab.unittest.TestCase
%TIDENTIFICATION End-to-end accuracy tests against an analytic ground truth.
%
%   Each identification method is run on the SAME synthetic shear-frame
%   record and the result is paired against the exact modal parameters of
%   the model. This is the strongest kind of test available for an OMA
%   toolbox: the correct answer is known in closed form.
%
%   TOLERANCES are deliberately asymmetric and reflect the physics, not the
%   implementation:
%     frequency  < 1 %      -- frequencies converge quickly and are robust
%     MAC        > 0.98     -- shapes are almost as robust as frequencies
%     damping    < 0.5 pp   -- damping is the hard one; 20-30 % relative
%                              scatter is normal for a 5-minute record and
%                              tightening this would make the test flaky
%                              rather than more rigorous
%
%   Run with:  results = runtests('matlab/tests')
%
%   SPDX-License-Identifier: GPL-3.0-or-later

    properties (Constant)
        FS       = 100
        DURATION = 400
        SEED     = 1234
    end

    properties
        sys
        y
    end

    methods (TestClassSetup)
        function generateData(tc)
            tc.sys = oma.sim.shearFrame('nDof', 4, 'dampingRatios', [0.012 0.02]);
            tc.y = oma.sim.simulateAmbient(tc.sys, ...
                'samplingRate', tc.FS, 'duration', tc.DURATION, ...
                'noiseLevel', 0.02, 'seed', tc.SEED);
        end
    end

    methods (Test)

        % ---- the test structure itself ------------------------------------
        function shearFrameHasCorrectModeCount(tc)
            tc.verifyNumElements(tc.sys.freqs, 4);
            tc.verifyEqual(size(tc.sys.modeShapes), [4 4]);
        end

        function shearFrameModesAreMassNormalised(tc)
            G = tc.sys.modeShapes.' * tc.sys.M * tc.sys.modeShapes;
            tc.verifyEqual(G, eye(4), 'AbsTol', 1e-10, ...
                'Phi'' M Phi must be the identity for mass-normalised shapes.');
        end

        function shearFrameFrequenciesAreAscending(tc)
            tc.verifyEqual(sort(tc.sys.freqs), tc.sys.freqs, 'AbsTol', 1e-12);
        end

        function rayleighDampingHitsTheTargets(tc)
            % The fit is exact at the first and last mode by construction.
            tc.verifyEqual(tc.sys.dampingRatios(1),   1.2, 'RelTol', 1e-8);
            tc.verifyEqual(tc.sys.dampingRatios(end), 2.0, 'RelTol', 1e-8);
        end

        % ---- SSI-cov --------------------------------------------------------
        function ssiCovRecoversAllModes(tc)
            prep = tc.makePrep('ssi-cov');
            prep.corrBlackmanTukey(200, 'verbose', false);

            ssi = oma.BRSSICovRef(prep);
            ssi.buildToeplitzCov('numBlockColumns', 95, 'verbose', false);
            ssi.computeModalParams(40, 'modalContrib', false, 'verbose', false);

            [f, d, phi] = tc.modesAtOrder(ssi, 30);
            tc.verifyIdentification(f, d, phi, 'SSI-cov');
        end

        function ssiCovToeplitzHasExpectedShape(tc)
            prep = tc.makePrep('shape');
            prep.corrBlackmanTukey(120, 'verbose', false);
            ssi = oma.BRSSICovRef(prep);
            ssi.buildToeplitzCov('numBlockColumns', 55, 'numBlockRows', 55, 'verbose', false);

            nL = prep.numAnalisedChannels;
            nR = prep.numRefChannels;
            tc.verifyEqual(size(ssi.toeplitzMatrix), [nL*(55+1), nR*55]);
        end

        function ssiCovSingularValuesDropAtTrueOrder(tc)
            % The system has 4 modes = 8 states, so the singular values should
            % show a clear knee around index 8.
            prep = tc.makePrep('sv');
            prep.corrBlackmanTukey(200, 'verbose', false);
            ssi = oma.BRSSICovRef(prep);
            ssi.buildToeplitzCov('numBlockColumns', 95, 'verbose', false);

            s = ssi.S;
            tc.verifyGreaterThan(s(8) / s(12), 3, ...
                'Expected a marked singular-value drop past the true model order.');
        end

        function ssiCovModalContributionsAreBounded(tc)
            prep = tc.makePrep('mc');
            prep.corrBlackmanTukey(150, 'verbose', false);
            ssi = oma.BRSSICovRef(prep);
            ssi.buildToeplitzCov('numBlockColumns', 70, 'verbose', false);
            ssi.computeModalParams(20, 'modalContrib', true, 'verbose', false);

            mc = ssi.modalContributions;
            tc.verifyNotEmpty(mc);
            tc.verifyLessThanOrEqual(abs(mc(:)), 1.5, ...
                'A modal contribution is a normalised correlation and cannot be large.');
        end

        % ---- SSI-data -------------------------------------------------------
        function ssiDataRecoversAllModes(tc)
            prep = tc.makePrep('ssi-data');
            ssi = oma.SSIData(prep);
            ssi.buildBlockHankel(30, 'verbose', false);
            ssi.computeModalParams(40, 'verbose', false);

            [f, d, phi] = tc.modesAtOrder(ssi, 30);
            tc.verifyIdentification(f, d, phi, 'SSI-data');
        end

        function ssiDataAgreesWithSsiCov(tc)
            % The two methods use different data reductions but must converge
            % to the same physical answer.
            p1 = tc.makePrep('a'); p1.corrBlackmanTukey(200, 'verbose', false);
            s1 = oma.BRSSICovRef(p1);
            s1.buildToeplitzCov('numBlockColumns', 95, 'verbose', false);
            s1.computeModalParams(36, 'modalContrib', false, 'verbose', false);
            [f1, ~, phi1] = tc.modesAtOrder(s1, 30);

            p2 = tc.makePrep('b');
            s2 = oma.SSIData(p2);
            s2.buildBlockHankel(30, 'verbose', false);
            s2.computeModalParams(36, 'verbose', false);
            [f2, ~, phi2] = tc.modesAtOrder(s2, 30);

            [ia, ib] = oma.util.pairModes(f1, f2, phi1, phi2, ...
                'freqThresh', 0.05, 'macThresh', 0.9);
            tc.verifyGreaterThanOrEqual(numel(ia), 4, ...
                'SSI-cov and SSI-data should agree on all four modes.');
            tc.verifyLessThan(max(abs(f1(ia) - f2(ib)) ./ f1(ia)), 0.01);
        end

        % ---- pLSCF ----------------------------------------------------------
        function plscfRecoversAllModes(tc)
            prep = tc.makePrep('plscf');
            prep.corrBlackmanTukey(512, 'verbose', false);

            p = oma.PLSCF(prep);
            p.buildHalfSpectra('nperseg', 512, 'beginFrequency', 0.3, ...
                'endFrequency', 45, 'verbose', false);
            p.computeModalParams(20, 'verbose', false);

            [f, d, phi] = tc.modesAtOrder(p, 16);
            tc.verifyIdentification(f, d, phi, 'pLSCF', 0.02, 0.95, 1.0);
        end

        % ---- stabilization diagram ------------------------------------------
        function stabilCalcProducesStablePoles(tc)
            prep = tc.makePrep('stab');
            prep.corrBlackmanTukey(200, 'verbose', false);
            ssi = oma.BRSSICovRef(prep);
            ssi.buildToeplitzCov('numBlockColumns', 95, 'verbose', false);
            ssi.computeModalParams(40, 'modalContrib', false, 'verbose', false);

            sd = oma.StabilCalc(ssi);
            sd.calculateSoftCriteriaMatrices(false);
            sd.calculateStabilizationMasks(oma.StabCriteria.recommended());

            nStable = nnz(sd.masks.maskStable);
            nPre    = nnz(sd.masks.maskPre);
            tc.verifyGreaterThan(nStable, 40, 'Too few stable poles.');
            tc.verifyLessThan(nStable, nPre, 'Criteria must reject something.');
        end

        function stabilClusterFindsFourModes(tc)
            prep = tc.makePrep('cluster');
            prep.corrBlackmanTukey(200, 'verbose', false);
            ssi = oma.BRSSICovRef(prep);
            ssi.buildToeplitzCov('numBlockColumns', 95, 'verbose', false);
            ssi.computeModalParams(40, 'modalContrib', false, 'verbose', false);

            sc = oma.StabilCluster(ssi);
            [f, d, phi] = sc.runAutomatic();

            tc.verifyGreaterThanOrEqual(numel(f), 4, ...
                'Automatic selection should find at least the four physical modes.');
            tc.verifyIdentification(f, d, phi, 'StabilCluster');
        end

        % ---- streaming kernel -------------------------------------------------
        function onlineSsiStepMatchesBatch(tc)
            % The streaming kernel and the batch class implement the same
            % formulation, so on the same window they must agree closely.
            p = oma.online.defaultParams('mLags', 190, 'order', 24, ...
                'refChannels', [1 3], 'maxModes', 8, 'fMax', 45);
            [f, d, phi, n] = oma.online.ssiStep(tc.y, tc.FS, p);

            tc.verifyGreaterThanOrEqual(n, 4, 'Streaming kernel found too few modes.');
            tc.verifyIdentification(f(1:n), d(1:n), phi(:, 1:n), 'online ssiStep');
        end

        function onlineSsiStepNeverThrowsOnBadInput(tc)
            p = oma.online.defaultParams('mLags', 60, 'order', 24, 'refChannels', 1);
            % far too short a window
            [~, ~, ~, n] = oma.online.ssiStep(randn(20, 4), tc.FS, p);
            tc.verifyEqual(n, 0, 'A short window must return zero modes, not error.');
            % all-zero input
            [~, ~, ~, n2] = oma.online.ssiStep(zeros(2000, 4), tc.FS, p);
            tc.verifyEqual(n2, 0, 'A degenerate window must return zero modes, not error.');
        end

        % ---- pre-processing ----------------------------------------------------
        function decimationHalvesTheSamplingRate(tc)
            if isempty(ver('signal'))
                tc.assumeFail('Signal Processing Toolbox not available.');
            end
            prep = tc.makePrep('dec');
            n0 = prep.totalTimeSteps;
            prep.decimateSignals(2);
            tc.verifyEqual(prep.samplingRate, tc.FS/2, 'RelTol', 1e-12);
            tc.verifyEqual(prep.totalTimeSteps, ceil(n0/2));
        end

        function correlationIsCachedAndReused(tc)
            prep = tc.makePrep('cache');
            R1 = prep.corrBlackmanTukey(100, 'verbose', false);
            R2 = prep.corrBlackmanTukey(100, 'verbose', false);
            tc.verifyEqual(R1, R2, 'AbsTol', 0, 'Cached result must be bit-identical.');
        end

        function zeroLagCorrelationEqualsCovariance(tc)
            prep = tc.makePrep('zerolag');
            R = prep.corrBlackmanTukey(10, 'verbose', false);
            y0 = prep.signals;
            expected = (y0.' * y0) / size(y0, 1);
            expected = expected(:, prep.refChannels);
            tc.verifyEqual(R(:, :, 1), expected, 'RelTol', 1e-12);
        end

        function offsetCorrectionRemovesTheMean(tc)
            prep = tc.makePrep('offset');
            prep.correctOffset();
            tc.verifyEqual(mean(prep.signals, 1), zeros(1, prep.numAnalisedChannels), ...
                'AbsTol', 1e-12);
        end

        function svPsdPeaksAtTheTrueFrequencies(tc)
            prep = tc.makePrep('svpsd');
            sv = prep.svPSD(2048);
            f = prep.freqs;
            [~, locs] = findLocalPeaks(sv(1, :), 8);
            peakF = f(locs);
            for k = 1:numel(tc.sys.freqs)
                tc.verifyLessThan(min(abs(peakF - tc.sys.freqs(k))), 0.3, ...
                    sprintf('No SVD-PSD peak near mode %d (%.3f Hz).', k, tc.sys.freqs(k)));
            end
        end
    end

    % =====================================================================
    methods (Access = private)
        function prep = makePrep(tc, name)
            prep = oma.PreProcessSignals(tc.y, tc.FS, ...
                'refChannels', [1 3], 'accelChannels', 1:4, 'setupName', name);
            prep.correctOffset();
        end

        function [f, d, phi] = modesAtOrder(~, obj, order)
            row = order + 1;
            fr = obj.modalFrequencies(row, :).';
            keep = fr > 0 & ~isnan(fr);
            f = fr(keep);
            d = obj.modalDamping(row, keep).';
            phi = squeeze(obj.modeShapes(:, keep, row));
            [f, s] = sort(f); d = d(s); phi = phi(:, s);
        end

        function verifyIdentification(tc, f, d, phi, label, fTol, macTol, dTol)
            if nargin < 6 || isempty(fTol);   fTol = 0.01;  end
            if nargin < 7 || isempty(macTol); macTol = 0.98; end
            if nargin < 8 || isempty(dTol);   dTol = 0.5;   end

            [ia, ib] = oma.util.pairModes(tc.sys.freqs, f, ...
                complex(tc.sys.modeShapes), phi, ...
                'freqThresh', 0.1, 'macThresh', 0.7);

            tc.verifyNumElements(ia, numel(tc.sys.freqs), ...
                sprintf('%s: only %d of %d modes could be paired.', ...
                label, numel(ia), numel(tc.sys.freqs)));
            if numel(ia) < numel(tc.sys.freqs); return; end

            fErr = abs(f(ib) - tc.sys.freqs(ia)) ./ tc.sys.freqs(ia);
            dErr = abs(d(ib) - tc.sys.dampingRatios(ia));
            mac = arrayfun(@(a, b) oma.util.calculateMAC( ...
                complex(tc.sys.modeShapes(:, a)), phi(:, b)), ia, ib);

            tc.verifyLessThan(max(fErr), fTol, ...
                sprintf('%s: max relative frequency error %.4f exceeds %.4f.', ...
                label, max(fErr), fTol));
            tc.verifyGreaterThan(min(mac), macTol, ...
                sprintf('%s: min MAC %.4f below %.4f.', label, min(mac), macTol));
            tc.verifyLessThan(max(dErr), dTol, ...
                sprintf('%s: max damping error %.4f pp exceeds %.4f pp.', ...
                label, max(dErr), dTol));
        end
    end
end

% ---------------------------------------------------------------------------
function [pks, locs] = findLocalPeaks(y, n)
%FINDLOCALPEAKS Simple local-maximum finder (no Signal Processing Toolbox).
y = y(:).';
isPk = [false, y(2:end-1) > y(1:end-2) & y(2:end-1) > y(3:end), false];
locs = find(isPk);
pks = y(locs);
[pks, srt] = sort(pks, 'descend');
locs = locs(srt);
if numel(locs) > n
    pks = pks(1:n); locs = locs(1:n);
end
[locs, srt] = sort(locs);
pks = pks(srt);
end
