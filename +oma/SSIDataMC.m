classdef SSIDataMC < oma.ModalBase
%SSIDATAMC Data-driven Stochastic Subspace Identification (SSI-data).
%
%   Reference-based, data-driven SSI with residual-based estimation of the
%   noise covariances Q, R, S ("MC" = modal contributions from synthesised
%   signals). Unlike SSI-cov, no correlation functions are formed: the raw
%   time series are stacked into a block-Hankel matrix and factored by an LQ
%   decomposition, which is numerically better conditioned and never squares
%   the data.
%
%   WORKFLOW
%   --------
%       prep = oma.PreProcessSignals(y, fs, 'refChannels', [1 3]);
%       ssi  = oma.SSIDataMC(prep);
%       ssi.buildBlockHankel(40);        % Hankel + LQ + SVD
%       ssi.computeModalParams(60);
%       sd   = oma.StabilCalc(ssi);
%
%   THEORY
%   ------
%   Stack past reference outputs Y- (q blocks) above future outputs Y+
%   (p+1 blocks), scaled by 1/sqrt(N):
%
%       H = [Y-; Y+] / sqrt(N)     and     H = L * Q   (LQ decomposition)
%
%   The oblique projection of the future onto the past then reads simply
%
%       P_i = L(q*n_r+1:end, 1:q*n_r) * Q(1:q*n_r, :)
%
%   Its SVD  P_i = U*S*V'  gives the observability matrix O = U*sqrt(S) and
%   the Kalman state sequence X_i = sqrt(S)*V'. A and C then follow from a
%   least-squares fit of the one-step-ahead state/output relation, and the
%   residuals of that fit give Q, R, S directly (Peeters 1999).
%
%   COMPARED TO SSI-COV
%     + better conditioned, no correlation-estimation bias
%     + gives noise covariances -> Kalman filter -> synthesised responses
%     - much larger matrices, slower and more memory-hungry
%
%   Port of pyOMA.core.SSIData.SSIDataMC.
%
%   See also OMA.SSIDATA, OMA.BRSSICOVREF, OMA.STABILCALC.

%   SPDX-License-Identifier: GPL-3.0-or-later
%   Copyright (C) 2015-2025  Simon Marwitz, Volkmar Zabel et al. (original Python)

    properties (SetAccess = protected)
        numBlockRows double = []
        LRed  double = []
        QRed  double = []
        PiRef double = []      % projection of the future onto the past
        Pi1   double = []      % shifted projection
        Yii   double = []      % the "present" output block row
        U     double = []
        S     double = []
        VT    double = []      % empty when 'reducedProjection' is used
        sigSynth double = []
    end

    methods
        function obj = SSIDataMC(prepSignals)
            %SSIDATAMC Construct an SSI-data identification object.
            obj@oma.ModalBase(prepSignals);
            obj.state = false(1, 3);   % [hankel, stateMatrices, modalParams]
        end

        % =================================================================
        function buildBlockHankel(obj, numBlockRows, opts)
            %BUILDBLOCKHANKEL Assemble the block-Hankel matrix and factor it.
            %
            %   OBJ.buildBlockHankel(NBR) builds
            %
            %       [ y_0     y_1     ...  y_{N-1}   ]   past refs (NBR blocks)
            %       [ ...                            ]
            %       [ y_{2i-1} y_{2i} ...  y_{2i+N-2}]   future outputs (NBR+1)
            %
            %   scaled by 1/sqrt(N), then LQ-decomposes it and SVDs the
            %   projection. N = totalTimeSteps - 2*NBR columns are used.
            %
            %   OBJ.buildBlockHankel(NBR, 'reducedProjection', false) SVDs the
            %   full projection P_i (needs the explicit N-column product, so it
            %   is much slower for long records) instead of only the L block.
            %   The singular values are identical; the right singular vectors
            %   are only available in the non-reduced form.
            %
            %   Memory: the Hankel matrix is (NBR*n_r + (NBR+1)*n_l) x N. For a
            %   200k-sample, 12-channel record with NBR = 40 that is roughly
            %   1 GB in double precision -- decimate first.
            arguments
                obj
                numBlockRows (1,1) double {mustBeInteger, mustBePositive}
                opts.reducedProjection (1,1) logical = true
                opts.verbose (1,1) logical = true
            end

            obj.numBlockRows = numBlockRows;

            signals = obj.prepSignals.signals;
            totalTimeSteps = obj.prepSignals.totalTimeSteps;
            refCh = sort(obj.prepSignals.refChannels);
            nL = obj.prepSignals.numAnalisedChannels;
            nR = obj.prepSignals.numRefChannels;

            q = numBlockRows;
            p = numBlockRows;
            N = totalTimeSteps - 2*p;

            if N <= 0
                error('oma:SSIDataMC:tooShort', ...
                    'Record has %d samples, too short for %d block rows.', totalTimeSteps, p);
            end

            if opts.verbose
                fprintf('Building block-Hankel matrix: %d block rows, %d columns.\n', q, N);
            end

            H = obj.assembleHankelMatrix(signals, refCh, nL, nR, p, q, N);

            % Economy LQ: L is (m x m), Q is (m x N) with orthonormal rows.
            % (pyOMA passes mode='full', which NumPy aliases to 'reduced'.)
            [L, Q] = oma.util.lqDecomp(H, 'reduced');

            if opts.verbose; fprintf('Estimating subspace matrix...\n'); end

            % Block partition of the LQ factors (Peeters 1999 notation):
            %   a = n_r*p   past reference block rows
            %   b = n_r     present reference outputs
            %   c = n_l-n_r present non-reference outputs   (b + c = n_l)
            %   d = n_l*p   future output block rows
            a = nR * p;
            b = nR;
            c = nL - nR;
            d = nL * p;

            % Projection of the future onto the past: P_i = L21 * Q1
            LBlock = L(a+1 : a+b+c+d, 1:a);
            PiRef  = LBlock * Q(1:a, :);

            if opts.reducedProjection
                % The SVD of L21 has the same singular values as L21*Q1
                % (Q1 has orthonormal rows), so the expensive N-column
                % product is avoided. V is then no longer meaningful.
                [Umat, Smat, ~] = svd(LBlock, 'econ');
                VTmat = [];
            else
                [Umat, Smat, Vmat] = svd(PiRef, 'econ');
                VTmat = Vmat.';
            end

            % Shifted projection P_{i+1}: one output block row fewer on top,
            % one reference block more in the past.
            Pi1 = L(a+b+c+1 : a+b+c+d, 1:a+b) * Q(1:a+b, :);

            % "Present" output block row, taken straight from the data.
            Yii = H(a+1 : a+b+c, :);

            obj.LRed  = L(a+1:end, 1:a+b);
            obj.QRed  = Q(1:a+b, :);
            obj.PiRef = PiRef;
            obj.Pi1   = Pi1;
            obj.Yii   = Yii;
            obj.U     = Umat;
            obj.S     = diag(Smat);
            obj.VT    = VTmat;

            obj.state(1) = true;
        end

        % =================================================================
        function [A, C, Q, R, S] = estimateState(obj, order)
            %ESTIMATESTATE State-space and noise covariance matrices at one order.
            %
            %   [A, C, Q, R, S] = OBJ.estimateState(ORDER) truncates the
            %   projection SVD at ORDER and solves the least-squares problem
            %
            %       [X_{i+1}; Y_{i|i}] = [A; C] * X_i + [w; v]
            %
            %   returning A (ORDER x ORDER), C (nCh x ORDER) and the residual
            %   covariances Q (ORDER x ORDER), R (nCh x nCh), S (ORDER x nCh).
            %
            %   Q, R, S are what make the Kalman-filter based modal
            %   contributions in SYNTHESIZESIGNALS possible.
            if ~obj.state(1)
                error('oma:SSIDataMC:notBuilt', 'Call buildBlockHankel() first.');
            end
            if order > numel(obj.S)
                error('oma:SSIDataMC:orderTooHigh', ...
                    'Order cannot exceed %d.', numel(obj.S));
            end

            nbr = obj.numBlockRows;
            nL  = obj.prepSignals.numAnalisedChannels;

            Ur = obj.U(:, 1:order);
            Sr = obj.S(1:order);

            S2 = sqrt(Sr);
            O  = Ur .* S2.';

            Oi1 = O(1 : nL*nbr, 1:order);
            Oi  = O(:, 1:order);

            if ~isempty(obj.VT)
                VTr = obj.VT(1:order, :);
                Xi = S2 .* VTr;
            else
                Xi = pinv(Oi) * obj.PiRef;
            end
            Xi1 = pinv(Oi1) * obj.Pi1;

            Xi1Yi = [Xi1; obj.Yii];

            AC = Xi1Yi * pinv(Xi);
            A  = AC(1:order, :);
            C  = AC(order+1:end, :);

            rohWV = Xi1Yi - AC * Xi;
            QSR = rohWV * rohWV.';

            Q = QSR(1:order,        1:order);
            S = QSR(1:order,        order+1 : order+nL);
            R = QSR(order+1:order+nL, order+1 : order+nL);

            obj.state(2) = true;
        end

        % =================================================================
        function [f, d, phi, lambda] = modalAnalysis(obj, A, C, rescaleFun)
            %MODALANALYSIS Modal parameters from one state-space model.
            %   Identical formulation to OMA.BRSSICOVREF/modalAnalysis.
            if nargin < 4; rescaleFun = []; end

            accelCh = obj.accelChannels;
            veloCh  = obj.veloChannels;
            fs      = obj.samplingRate;
            nL      = obj.numAnalisedChannels;

            order = size(A, 1);
            f      = nan(order, 1);
            d      = nan(order, 1);
            phi    = nan(nL, order) + 0i;
            lambda = nan(order, 1) + 0i;

            [eigvecsR, eigvalsD] = eig(A);
            eigvals = diag(eigvalsD);
            Phi = C * eigvecsR;

            conjIdx = oma.util.removeConjugates(eigvals, eigvecsR, [], true);

            for i = 1:numel(conjIdx)
                ind = conjIdx(i);
                lambdaI = eigvals(ind);
                shapeI  = Phi(:, ind);

                [freqI, dampI] = oma.ModalBase.discreteEigToModal(lambdaI, fs);

                if ~isempty(rescaleFun); shapeI = rescaleFun(shapeI); end
                shapeI = oma.util.integrateQuantities(shapeI, accelCh, veloCh, freqI * 2 * pi);
                shapeI = oma.util.rescaleModeShape(shapeI);

                f(i) = freqI;
                d(i) = dampI;
                phi(1:numel(shapeI), i) = shapeI;
                lambda(i) = lambdaI;
            end

            [f, srt] = sort(f);
            d = d(srt); phi = phi(:, srt); lambda = lambda(srt);
        end

        % =================================================================
        function [sigSynth, modalContributions] = synthesizeSignals(obj, A, C, Q, R, S, j)
            %SYNTHESIZESIGNALS Kalman-filtered modal responses and contributions.
            %
            %   [YSYN, RHO] = OBJ.synthesizeSignals(A, C, Q, R, S) solves the
            %   discrete algebraic Riccati equation for the steady-state error
            %   covariance P, forms the Kalman gain
            %
            %       K = (A P C' + S) * (C P C' + R)^-1
            %
            %   runs the modally decoupled Kalman filter over the measured
            %   outputs, and returns the response of each mode plus its scalar
            %   contribution RHO to the measured signals.
            %
            %   [...] = OBJ.synthesizeSignals(A, C, Q, R, S, J) uses only the
            %   first J samples (the filter recursion is the slowest part of
            %   SSI-data; J = 5000 is usually plenty for contribution ranking).
            %
            %   With noise-free synthetic data Q, R, S can be numerically
            %   singular and the DARE has no solution; in that case a warning
            %   is issued and zero contributions are returned rather than
            %   aborting the whole multi-order run.
            if nargin < 7 || isempty(j); j = obj.prepSignals.totalTimeSteps; end

            order = size(A, 1);
            signals = obj.prepSignals.signals(1:j, :);
            nL = obj.prepSignals.numAnalisedChannels;

            modalContributions = zeros(order, 1);
            sigSynth = zeros(nL, j, max(floor(order/2), 1));

            % --- steady-state Kalman gain via the DARE -------------------
            P = [];
            try
                % idare solves  A'PA - E'PE - (A'PB+Sd)(B'PB+Rd)^-1(...)' + Qd = 0
                % pyOMA calls scipy.linalg.solve_discrete_are(a=A', b=C', q=Q, r=R, s=S)
                if exist('idare', 'file')
                    P = idare(A.', C.', Q, R, S, eye(order));
                elseif exist('dare', 'file')
                    P = dare(A.', C.', Q, R, S);
                end
            catch
                P = [];
            end
            if isempty(P)
                warning('oma:SSIDataMC:dareFailed', ...
                    ['Could not solve the DARE (residual covariances not positive ', ...
                     'definite). Skipping modal contributions at order %d.'], order);
                obj.sigSynth = sigSynth;
                return
            end

            APCS = A * P * C.' + S;
            CPCR = C * P * C.' + R;
            K = (CPCR.' \ APCS.').';

            [eigvecsR, eigvalsD] = eig(A);
            eigvals = diag(eigvalsD);
            conjIdx = oma.util.removeConjugates(eigvals, eigvecsR, [], true);

            C0 = C * eigvecsR;
            K0 = eigvecsR \ K;

            states = zeros(order, j);
            states = complex(states);

            AKC = diag(eigvals) - K0 * C0;
            K0m = K0 * signals.';

            for k = 1:j-1
                states(:, k+1) = K0m(:, k) + AKC * states(:, k);
            end

            Y = signals.';
            SigmaData = sum(Y .* Y, 2);            % nL x 1
            SigmaDataSynth = zeros(nL, order);

            for i = 1:numel(conjIdx)
                ind = conjIdx(i);
                lambdaI = eigvals(ind);

                sel = abs(eigvals - conj(lambdaI)) <= 1e-8 + 1e-5*abs(lambdaI);
                sel(ind) = true;

                thisSig = C0(:, sel) * states(sel, :);
                if i <= size(sigSynth, 3)
                    sigSynth(:, :, i) = real(thisSig);
                    SigmaDataSynth(:, i) = sum(real(thisSig) .* Y, 2);
                end
            end

            totalSynth = sum(sigSynth, 3);
            SigmaSynth = sum(totalSynth .* totalSynth, 2);

            denom = sqrt(SigmaData .* SigmaSynth);
            modalContributions(:) = mean(SigmaDataSynth ./ denom, 1, 'omitnan').';

            obj.sigSynth = sigSynth;
        end

        % =================================================================
        function computeModalParams(obj, maxModelOrder, opts)
            %COMPUTEMODALPARAMS Multi-order identification for the stabilization diagram.
            %
            %   OBJ.computeModalParams(MAXORDER) loops orders 1..MAXORDER-1.
            %
            %   Name-value options
            %     'synthSig'  true (default) also computes modal contributions
            %                 via the Kalman filter -- this dominates the
            %                 runtime, set false for a quick look
            %     'j'         number of samples used for the filter recursion
            arguments
                obj
                maxModelOrder double = []
                opts.synthSig (1,1) logical = true
                opts.j double = []
                opts.verbose (1,1) logical = true
            end

            if ~obj.state(1)
                error('oma:SSIDataMC:notBuilt', 'Call buildBlockHankel() first.');
            end
            if isempty(maxModelOrder); maxModelOrder = numel(obj.S); end
            if maxModelOrder > numel(obj.S)
                error('oma:SSIDataMC:orderTooHigh', ...
                    'maxModelOrder must be <= %d.', numel(obj.S));
            end

            nL = obj.prepSignals.numAnalisedChannels;
            j  = opts.j;
            if isempty(j); j = obj.prepSignals.totalTimeSteps; end

            nRows = maxModelOrder;
            modalFrequencies = zeros(nRows, maxModelOrder);
            modalDamping     = zeros(nRows, maxModelOrder);
            modeShapes       = complex(zeros(nL, maxModelOrder, nRows));
            eigenvalues      = complex(zeros(nRows, maxModelOrder));
            if opts.synthSig
                modalContributions = zeros(nRows, maxModelOrder);
            else
                modalContributions = [];
            end

            pb = oma.util.progressBar(maxModelOrder-1, 'Computing modal parameters', opts.verbose);
            for order = 1:maxModelOrder-1
                pb.step();
                row = order + 1;

                [A, C, Q, R, S] = obj.estimateState(order);
                [f, d, phi, lam] = obj.modalAnalysis(A, C);

                modalFrequencies(row, 1:order) = f(1:order).';
                modalDamping(row, 1:order)     = d(1:order).';
                modeShapes(1:size(phi,1), 1:order, row) = phi(:, 1:order);
                eigenvalues(row, 1:order)      = lam(1:order).';

                if opts.synthSig
                    [~, delta] = obj.synthesizeSignals(A, C, Q, R, S, j);
                    modalContributions(row, 1:order) = delta(1:order).';
                end
            end
            pb.done();

            obj.maxModelOrder      = maxModelOrder;
            obj.modalFrequencies   = modalFrequencies;
            obj.modalDamping       = modalDamping;
            obj.modeShapes         = modeShapes;
            obj.eigenvalues        = eigenvalues;
            obj.modalContributions = modalContributions;

            obj.state(3) = true;
        end
    end

    % =====================================================================
    methods (Static)
        function H = assembleHankelMatrix(signals, refChannels, nL, nR, p, q, N)
            %ASSEMBLEHANKELMATRIX Stack past references over future outputs, scaled by 1/sqrt(N).
            %
            %   H = oma.SSIDataMC.assembleHankelMatrix(Y, REFCH, NL, NR, P, Q, N)
            %   returns a ((Q*NR + (P+1)*NL) x N) matrix. The past block rows
            %   are stored in REVERSE lag order (newest at the bottom), which
            %   is what makes the LQ factor block-structured.
            Yminus = zeros(q * nR, N);
            Yplus  = zeros((p + 1) * nL, N);

            for ii = 0:q-1
                rows = (q - ii - 1) * nR + (1:nR);
                Yminus(rows, :) = signals(ii + (1:N), refChannels).';
            end
            for ii = 0:p
                rows = ii * nL + (1:nL);
                Yplus(rows, :) = signals(q + ii + (1:N), :).';
            end

            H = [Yminus; Yplus] / sqrt(N);
        end
    end
end
