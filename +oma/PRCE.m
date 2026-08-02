classdef PRCE < oma.ModalBase
%PRCE Poly-reference Complex Exponential identification.
%
%   The multi-reference generalisation of the classical Complex Exponential
%   (Prony) method. It fits an auto-regressive model directly to the
%   cross-correlation functions in the TIME domain -- no SVD, no projection,
%   no frequency-domain transform. Fast and conceptually simple, but less
%   robust to noise than SSI and with no built-in noise rejection.
%
%   WORKFLOW
%   --------
%       prep = oma.PreProcessSignals(y, fs, 'refChannels', [1 3]);
%       p = oma.PRCE(prep);
%       p.buildCorrTensor(100);      % 2*100+1 correlation lags
%       p.computeModalParams(30);
%
%   THEORY
%   ------
%   The free-decay (correlation) response of an n-mode system satisfies an
%   AR recursion of order n:
%
%       sum_{j=0}^{p} B_j * R_{k+j} = 0     for every k
%
%   Stacking the recursion for many k gives an overdetermined linear system
%   for the matrix coefficients B_j (solved here in the least-squares sense).
%   The roots of the resulting companion matrix are the discrete-time poles
%   mu_k; frequencies and damping follow from lambda = log(mu)*fs. Mode
%   shapes come from a second least-squares fit of the residues against a
%   Vandermonde matrix of the poles.
%
%   USE THIS WHEN
%     * you want a fast independent cross-check of an SSI result
%     * the record is short and the modes are well separated
%   Prefer SSI-cov for noisy field data.
%
%   Port of pyOMA.core.PRCE.PRCE.
%
%   See also OMA.BRSSICOVREF, OMA.ERA, OMA.STABILCALC.

%   SPDX-License-Identifier: GPL-3.0-or-later
%   Copyright (C) 2015-2025  Simon Marwitz, Volkmar Zabel, Andrei Udrea et al.

    properties (SetAccess = protected)
        numCorrSamples double = []
        xCorrTensor    double = []   % (nRef x nCh x lags)
    end

    methods
        function obj = PRCE(prepSignals)
            %PRCE Construct a PRCE identification object.
            obj@oma.ModalBase(prepSignals);
            obj.state = false(1, 2);   % [corrTensor, modalParams]
        end

        function buildCorrTensor(obj, numCorrSamples)
            %BUILDCORRTENSOR Estimate 2*N+1 correlation lags and store them.
            %
            %   OBJ.buildCorrTensor(N) computes correlation functions with
            %   2*N+1 lags and stores them permuted to
            %   (nRefChannels x nChannels x lags), which is the layout the AR
            %   assembly expects.
            arguments
                obj
                numCorrSamples (1,1) double {mustBeInteger, mustBePositive}
            end
            obj.numCorrSamples = numCorrSamples;
            R = obj.prepSignals.correlation(2 * numCorrSamples + 1);
            obj.xCorrTensor = permute(R, [2 1 3]);
            obj.state(1) = true;
        end

        function computeModalParams(obj, maxModelOrder, opts)
            %COMPUTEMODALPARAMS Multi-order PRCE identification.
            %
            %   OBJ.computeModalParams(MAXORDER) fits the AR model at every
            %   order 1..MAXORDER. Order n yields up to n*nRefChannels poles.
            arguments
                obj
                maxModelOrder (1,1) double {mustBeInteger, mustBePositive}
                opts.verbose (1,1) logical = true
            end

            if ~obj.state(1)
                error('oma:PRCE:notBuilt', 'Call buildCorrTensor() first.');
            end

            nCh  = obj.prepSignals.numAnalisedChannels;
            nRef = obj.prepSignals.numRefChannels;
            fs   = obj.prepSignals.samplingRate;

            nCols = floor(nRef * maxModelOrder / 2);

            modalFrequencies = zeros(maxModelOrder, nCols);
            modalDamping     = zeros(maxModelOrder, nCols);
            modeShapes       = complex(ones(nCh, nCols, maxModelOrder));
            eigenvalues      = complex(zeros(maxModelOrder, nCols));

            pb = oma.util.progressBar(maxModelOrder, 'Computing modal parameters', opts.verbose);
            for order = 1:maxModelOrder
                pb.step();
                [f, d, phi, lam] = obj.computeOneOrder(order, nRef, nCh, fs);
                n = min(numel(f), nCols);
                if n == 0; continue; end
                modalFrequencies(order, 1:n) = f(1:n).';
                modalDamping(order, 1:n)     = d(1:n).';
                modeShapes(:, 1:n, order)    = phi(:, 1:n);
                eigenvalues(order, 1:n)      = lam(1:n).';
            end
            pb.done();

            obj.maxModelOrder      = maxModelOrder;
            obj.modalFrequencies   = modalFrequencies;
            obj.modalDamping       = modalDamping;
            obj.modeShapes         = modeShapes;
            obj.eigenvalues        = eigenvalues;
            obj.modalContributions = [];

            obj.state(2) = true;
        end
    end

    % =====================================================================
    methods (Access = protected)
        function [f, d, phi, lambda] = computeOneOrder(obj, order, nRef, nCh, fs)
            % One PRCE fit at a single model order.
            xCorr   = obj.xCorrTensor;
            numCorr = obj.numCorrSamples;

            [LHS, RHS] = obj.buildLhsRhs(order, nRef, nCh, numCorr, xCorr);

            % least-squares AR coefficients:  B = RHS*LHS' * (LHS*LHS')^-1
            B = (RHS * LHS.') / (LHS * LHS.');

            companion = obj.buildCompanion(order, nRef, B);
            [eigvecs, eigvalsD] = eig(companion);
            mu = diag(eigvalsD);

            W       = eigvecs((order-1)*nRef + 1 : order*nRef, :);
            WLambda = obj.buildWLambda(order, nRef, W, mu);
            Hj      = obj.buildHj(order, nRef, nCh, xCorr);

            WH  = WLambda';
            Aj1 = ((WH * WLambda) \ WH) * Hj;

            psi = obj.buildPsi(order, nRef, nCh, Aj1);

            [eigS, vecS] = oma.util.removeConjugates(mu, psi);

            nModes = numel(eigS);
            f = zeros(nModes, 1); d = zeros(nModes, 1);
            lambda = complex(zeros(nModes, 1));
            phi = complex(zeros(nCh, nModes));

            for k = 1:nModes
                lambdaK = log(complex(eigS(k))) * fs;
                f(k) = abs(lambdaK) / (2*pi);
                d(k) = real(lambdaK) / abs(lambdaK) * (-100);
                lambda(k) = lambdaK;
                phi(:, k) = vecS(:, k);
            end
        end
    end

    % =====================================================================
    methods (Static, Access = protected)
        function [LHS, RHS] = buildLhsRhs(order, nRef, nCh, numCorr, xCorr)
            % Stack the AR recursion for all channels and time shifts.
            LHS = zeros(nRef * order, nCh * numCorr);
            RHS = zeros(nRef,         nCh * numCorr);
            for jj = 1:nCh
                cols = (jj-1)*numCorr + (1:numCorr);
                for r = 0:order-1
                    % reshape drops the singleton 2nd dimension of the slice
                    LHS(r*nRef + (1:nRef), cols) = ...
                        reshape(xCorr(:, jj, r + (1:numCorr)), nRef, numCorr);
                end
                RHS(:, cols) = -reshape(xCorr(:, jj, order + (1:numCorr)), nRef, numCorr);
            end
        end

        function companion = buildCompanion(order, nRef, B)
            % Block companion matrix of the AR polynomial.
            sz = order * nRef;
            companion = zeros(sz, sz);
            for ii = 0:order-1
                beta = B(:, (order - ii - 1)*nRef + (1:nRef));
                companion(1:nRef, ii*nRef + (1:nRef)) = -beta;
            end
            if order > 1
                companion(nRef+1:sz, 1:(order-1)*nRef) = eye((order-1)*nRef);
            end
        end

        function WLambda = buildWLambda(order, nRef, W, mu)
            % Vandermonde-like stack  [W; W*L; W*L^2; ...]  with L = diag(mu).
            %
            % DEVIATION FROM pyOMA: the Python code writes `W_matrix @ Lambda**ii`
            % with Lambda = np.diag(mu). In NumPy `**` on an array is
            % ELEMENT-WISE, and 0**0 == 1, so at ii = 0 that expression
            % evaluates to W @ ones(n,n) instead of W -- every column of the
            % first block becomes the row sum of W. That is a bug; it corrupts
            % the residue fit and hence the PRCE mode shapes. Here the
            % mathematically intended W * diag(mu)^ii is used, which reduces
            % to W at ii = 0.
            WLambda = complex(zeros((order+1)*nRef, order*nRef));
            for ii = 0:order
                WLambda(ii*nRef + (1:nRef), :) = W .* (mu.').^ii;
            end
        end

        function Hj = buildHj(order, nRef, nCh, xCorr)
            % Right-hand side: correlation values at lags 0..order.
            Hj = zeros((order+1)*nRef, nCh);
            for jj = 1:nCh
                for ii = 0:order
                    Hj(ii*nRef + (1:nRef), jj) = xCorr(:, jj, ii+1);
                end
            end
        end

        function psi = buildPsi(order, nRef, nCh, Aj1)
            % Mode shapes from the modal residues A_j1 (order*nRef x nCh).
            %
            % The first channel's residue fixes the scaling (its shape
            % component is sqrt of the residue); the remaining channels are
            % divided by it.
            %
            % DEVIATION FROM pyOMA: the Python loop runs `for r in range(2*order)`,
            % which silently assumes exactly two reference channels. The
            % general bound is order*nRef rows, used here.
            psi = complex(zeros(nCh, order*nRef));
            psi(1, :) = sqrt(complex(Aj1(:, 1))).';
            if nCh > 1
                other = Aj1(:, 2:nCh);
                nRows = min(order*nRef, size(other, 1));
                for r = 1:nRows
                    other(r, :) = other(r, :) / psi(1, r);
                end
                psi(2:nCh, :) = other.';
            end
        end
    end
end
