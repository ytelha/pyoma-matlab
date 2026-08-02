classdef tHelpers < matlab.unittest.TestCase
%THELPERS Unit tests for the numerical helper functions in +oma/+util.
%
%   Run with:  results = runtests('matlab/tests')
%
%   Reference values are either analytic or taken from the pyOMA Python
%   implementation on the same inputs.
%
%   SPDX-License-Identifier: GPL-3.0-or-later

    methods (Test)

        % ---- MAC ---------------------------------------------------------
        function macIdentityIsOne(tc)
            v = [1 0; 0 1; 1 1];
            M = oma.util.calculateMAC(v, v);
            tc.verifyEqual(diag(M), [1; 1], 'AbsTol', 1e-12, ...
                'A mode shape must be perfectly correlated with itself.');
        end

        function macOrthogonalIsZero(tc)
            v1 = [1; 0; 0];
            v2 = [0; 1; 0];
            tc.verifyEqual(oma.util.calculateMAC(v1, v2), 0, 'AbsTol', 1e-12);
        end

        function macIsScaleInvariant(tc)
            rng(1);
            v1 = randn(6, 3) + 1i*randn(6, 3);
            v2 = randn(6, 3) + 1i*randn(6, 3);
            M1 = oma.util.calculateMAC(v1, v2);
            M2 = oma.util.calculateMAC(v1 * 17.3, v2 * (-0.4));
            tc.verifyEqual(M1, M2, 'RelTol', 1e-12, ...
                'MAC must not depend on mode shape scaling.');
        end

        function macIsBounded(tc)
            rng(2);
            v1 = randn(8, 5) + 1i*randn(8, 5);
            v2 = randn(8, 4) + 1i*randn(8, 4);
            M = oma.util.calculateMAC(v1, v2);
            tc.verifyGreaterThanOrEqual(M(:), -1e-12);
            tc.verifyLessThanOrEqual(M(:), 1 + 1e-12);
        end

        % ---- MPC / MPD ---------------------------------------------------
        function mpcRealModeIsOne(tc)
            v = [1; -0.5; 0.8; -0.3];      % purely real = monophase
            tc.verifyEqual(oma.util.calculateMPC(v), 1, 'AbsTol', 1e-12);
        end

        function mpcComplexModeIsBelowOne(tc)
            v = [1; 1i; -1; -1i];          % maximally complex
            tc.verifyLessThan(oma.util.calculateMPC(v), 0.5);
        end

        function mpdRealModeIsZero(tc)
            v = [1; -0.5; 0.8; -0.3];
            mpd = oma.util.calculateMPD(v);
            tc.verifyEqual(mpd, 0, 'AbsTol', 1e-8, ...
                'A monophase mode has zero mean phase deviation.');
        end

        function mpdIsInZeroTo180(tc)
            rng(3);
            v = randn(6, 5) + 1i*randn(6, 5);
            [mpd, mp] = oma.util.calculateMPD(v);
            tc.verifyGreaterThanOrEqual(mpd, 0);
            tc.verifyGreaterThanOrEqual(mp, 0);
            tc.verifyLessThanOrEqual(mp, 180);
        end

        % ---- removeConjugates --------------------------------------------
        function removeConjugatesKeepsOnePerPair(tc)
            lam = [0.9+0.3i; 0.9-0.3i; 0.8+0.1i; 0.8-0.1i];
            idx = oma.util.removeConjugates(lam, [], [], true);
            tc.verifyNumElements(idx, 2, ...
                'Two conjugate pairs must reduce to two physical poles.');
        end

        function removeConjugatesDropsRealPoles(tc)
            lam = [0.9+0.3i; 0.9-0.3i; 0.5+0i];
            idx = oma.util.removeConjugates(lam, [], [], true);
            tc.verifyNotEqual(idx, 3, 'A purely real (overdamped) pole must be dropped.');
            tc.verifyNumElements(idx, 1);
        end

        function removeConjugatesDropsUnstablePoles(tc)
            lam = [1.2+0.3i; 1.2-0.3i];    % |lambda| > 1
            idx = oma.util.removeConjugates(lam, [], [], true);
            tc.verifyEmpty(idx, 'Negatively damped poles must be dropped.');
        end

        % ---- rescaleModeShape --------------------------------------------
        function rescaleGivesUnitMaxComponent(tc)
            v = [0.3+0.1i; -2+1i; 0.5];
            r = oma.util.rescaleModeShape(v);
            [~, k] = max(abs(r));
            tc.verifyEqual(r(k), 1+0i, 'AbsTol', 1e-12);
        end

        function rotateOnlyPreservesMagnitudes(tc)
            v = [0.3+0.1i; -2+1i; 0.5];
            r = oma.util.rescaleModeShape(v, true);
            tc.verifyEqual(abs(r), abs(v), 'RelTol', 1e-12);
            [~, k] = max(abs(r));
            tc.verifyEqual(imag(r(k)), 0, 'AbsTol', 1e-12);
        end

        % ---- integrateQuantities -----------------------------------------
        function integrateAccelDividesByOmegaSquared(tc)
            v = [1; 1; 1];
            omega = 2*pi*5;
            r = oma.util.integrateQuantities(v, [1 2], [], omega);
            tc.verifyEqual(r(1), -1/omega^2, 'RelTol', 1e-12);
            tc.verifyEqual(r(3), 1, 'RelTol', 1e-12, ...
                'Displacement channels must be left untouched.');
        end

        function integrateVeloRotatesBy90(tc)
            v = [1; 1];
            omega = 2*pi*3;
            r = oma.util.integrateQuantities(v, [], 1, omega);
            tc.verifyEqual(r(1), 1i/omega, 'RelTol', 1e-12);
        end

        % ---- lqDecomp ----------------------------------------------------
        function lqReconstructsTheMatrix(tc)
            rng(4);
            A = randn(5, 9);
            [L, Q] = oma.util.lqDecomp(A, 'full');
            tc.verifyEqual(L*Q, A, 'AbsTol', 1e-10);
        end

        function lqQHasOrthonormalRows(tc)
            rng(5);
            A = randn(5, 9);
            [~, Q] = oma.util.lqDecomp(A, 'reduced');
            tc.verifyEqual(Q*Q', eye(size(Q,1)), 'AbsTol', 1e-10);
        end

        function lqLIsLowerTriangular(tc)
            rng(6);
            A = randn(5, 9);
            L = oma.util.lqDecomp(A, 'reduced');
            tc.verifyEqual(triu(L, 1), zeros(size(L)), 'AbsTol', 1e-12);
        end

        % ---- irfft / crossPSD --------------------------------------------
        function irfftInvertsRfft(tc)
            rng(7);
            x = randn(64, 1);
            X = fft(x); X = X(1:33);
            tc.verifyEqual(oma.util.irfft(X, 64), x, 'AbsTol', 1e-10);
        end

        function crossPSDOfIdenticalSignalsIsReal(tc)
            rng(8);
            x = randn(256, 1);
            win = hannWin(256);
            [~, P] = oma.util.crossPSD(x, x, 100, win, 256);
            tc.verifyEqual(imag(P), zeros(size(P)), 'AbsTol', 1e-9, ...
                'The auto-spectrum of a real signal must be real.');
        end

        function crossPSDParsevalHolds(tc)
            % Total one-sided power must equal the signal variance.
            rng(9);
            N = 4096; fs = 100;
            x = randn(N, 1);
            win = ones(N, 1);
            [f, P] = oma.util.crossPSD(x, x, fs, win, N);
            power = trapz(f, real(P));
            tc.verifyEqual(power, var(x), 'RelTol', 0.05);
        end

        % ---- percentile ---------------------------------------------------
        function percentileMatchesKnownValues(tc)
            x = (1:11).';
            tc.verifyEqual(oma.util.percentile(x, 0),   1,  'AbsTol', 1e-12);
            tc.verifyEqual(oma.util.percentile(x, 50),  6,  'AbsTol', 1e-12);
            tc.verifyEqual(oma.util.percentile(x, 100), 11, 'AbsTol', 1e-12);
            tc.verifyEqual(oma.util.percentile(x, 25),  3.5, 'AbsTol', 1e-12);
        end

        % ---- pairModes -----------------------------------------------------
        function pairModesMatchesIdenticalSets(tc)
            f = [1; 2; 3];
            rng(10);
            phi = randn(5, 3);
            [ia, ib, ua, ub] = oma.util.pairModes(f, f, phi, phi);
            tc.verifyEqual(ia, (1:3).');
            tc.verifyEqual(ib, (1:3).');
            tc.verifyEmpty(ua); tc.verifyEmpty(ub);
        end

        function pairModesLeavesExtraModeUnpaired(tc)
            rng(11);
            phiA = randn(5, 3);
            fA = [1; 2; 3];
            fB = [1; 3];
            phiB = phiA(:, [1 3]);
            [ia, ib, ua, ~] = oma.util.pairModes(fA, fB, phiA, phiB);
            tc.verifyNumElements(ia, 2);
            tc.verifyNumElements(ib, 2);
            tc.verifyEqual(ua, 2, 'The middle mode of set A has no counterpart.');
        end
    end
end

% ---------------------------------------------------------------------------
function w = hannWin(n)
k = (0:n-1).';
w = 0.5 - 0.5*cos(2*pi*k/n);
end
