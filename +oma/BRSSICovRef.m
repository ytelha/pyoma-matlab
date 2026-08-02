classdef BRSSICovRef < oma.ModalBase
%BRSSICOVREF Covariance-driven Stochastic Subspace Identification (SSI-cov).
%
%   Reference-based, Block-Row (BR) covariance-driven SSI. This is the
%   workhorse OMA method: it builds a block-Toeplitz matrix of output
%   correlation functions, factors it once by SVD, and then reads state-space
%   models of every model order straight out of that single factorisation.
%
%   WORKFLOW
%   --------
%       prep = oma.PreProcessSignals(y, fs, 'refChannels', [1 3]);
%       prep.correlation(200);                       % Blackman-Tukey
%       ssi = oma.BRSSICovRef(prep);
%       ssi.buildToeplitzCov('numBlockColumns', 60); % Toeplitz + SVD
%       ssi.computeModalParams(80);                  % all orders 1..80
%       sd = oma.StabilCalc(ssi);
%
%   THEORY
%   ------
%   For a stochastic state-space system  x_{k+1} = A x_k + w_k,
%   y_k = C x_k + v_k, the output correlations satisfy
%
%       R_tau = C * A^(tau-1) * G,     G = E[x_{k+1} y_k']
%
%   so the block-Toeplitz matrix of correlations factors as
%
%       T_{1|i} = O * Gamma,   O = [C; CA; ...; CA^i]  (observability)
%                              Gamma = [A^i G, ..., AG, G]  (controllability)
%
%   A truncated SVD  T = U*S*V'  gives  O = U*sqrt(S),  Gamma = sqrt(S)*V',
%   and A follows from the shift-invariance of O:  O_up * A = O_down.
%   Truncating S at successive orders yields the whole stabilization diagram
%   from ONE decomposition -- that is why SSI-cov is fast.
%
%   Port of pyOMA.core.SSICovRef.BRSSICovRef.
%
%   References
%     Peeters & De Roeck (1999), "Reference-based stochastic subspace
%       identification for output-only modal analysis", MSSP 13(6).
%     Reynders (2012), "System identification methods for (operational) modal
%       analysis", Arch. Comput. Methods Eng. 19.
%
%   See also OMA.PREPROCESSSIGNALS, OMA.SSIDATAMC, OMA.STABILCALC.

%   SPDX-License-Identifier: GPL-3.0-or-later
%   Copyright (C) 2015-2025  Simon Marwitz, Volkmar Zabel et al. (original Python)

    properties (SetAccess = protected)
        numBlockColumns double = []
        numBlockRows    double = []
        shift           (1,1) double = 0
        toeplitzMatrix  double = []
        U               double = []   % left singular vectors
        S               double = []   % singular values (column)
        VT              double = []   % right singular vectors, transposed
        numBlocks       double = []   % cross-validation blocks (or [])
        trainingBlocks  double = []
        corrMatrixSynth double = []
    end

    methods
        function obj = BRSSICovRef(prepSignals)
            %BRSSICOVREF Construct an SSI-cov identification object.
            obj@oma.ModalBase(prepSignals);
            obj.state = false(1, 3);   % [toeplitz, stateMatrices, modalParams]
        end

        % =================================================================
        function buildToeplitzCov(obj, opts)
            %BUILDTOEPLITZCOV Assemble the block-Toeplitz correlation matrix and factor it.
            %
            %   OBJ.buildToeplitzCov('numBlockColumns', NC) builds
            %
            %      [ R_m    R_m-1  ...  R_1  ]
            %      [ R_m+1  R_m    ...  R_2  ]   (numBlockRows+1) blocks tall
            %      [  ...                    ]   NC blocks wide
            %      [ R_2m-1 ...     ...  R_m ]
            %
            %   and computes its economy SVD. Each block R_tau is
            %   (nChannels x nRefChannels).
            %
            %   Name-value options
            %     'numBlockColumns'  default floor((mLags - shift)/2)
            %     'numBlockRows'     default = numBlockColumns
            %     'shift'            lag offset of the first block column, default 0
            %     'numBlocks'        split the record into NB blocks and average
            %                        only 'trainingBlocks' into the Toeplitz
            %                        matrix (cross-validation)
            %     'trainingBlocks'   1-based block indices, default all
            %
            %   Requirement: numBlockColumns + numBlockRows + shift <= mLags,
            %   the number of pre-computed correlation lags.
            arguments
                obj
                opts.numBlockColumns double = []
                opts.numBlockRows    double = []
                opts.shift           (1,1) double {mustBeInteger, mustBeNonnegative} = 0
                opts.numBlocks       double = []
                opts.trainingBlocks  double = []
                opts.verbose         (1,1) logical = true
            end

            nL = obj.numAnalisedChannels;
            nR = obj.numRefChannels;
            shift = opts.shift;

            if ~isempty(opts.numBlocks)
                [corrMatrix, nbr, nbc, trainingBlocks] = obj.resolveCVCorrelation( ...
                    opts.numBlocks, opts.trainingBlocks, ...
                    opts.numBlockColumns, opts.numBlockRows, shift, opts.verbose);
                obj.numBlocks      = opts.numBlocks;
                obj.trainingBlocks = trainingBlocks;
            else
                maxLags = obj.prepSignals.mLags;
                nbc = opts.numBlockColumns;
                nbr = opts.numBlockRows;

                if isempty(nbc)
                    if isempty(maxLags)
                        error('oma:BRSSICovRef:noLags', ...
                            ['Either numBlockColumns must be given, or correlation ', ...
                             'functions must be pre-computed via prepSignals.correlation(mLags).']);
                    end
                    if ~isempty(nbr)
                        nbc = maxLags - nbr - shift;
                    else
                        nbc = floor((maxLags - shift) / 2);
                    end
                end
                if isempty(nbr); nbr = nbc; end

                mLagsNeeded = nbr + 1 + nbc - 1 + shift;
                if ~isempty(maxLags) && maxLags < mLagsNeeded
                    warning('oma:BRSSICovRef:shortCorr', ...
                        ['The pre-computed correlation function (%d lags) is too short for ', ...
                         '%d block rows + %d block columns + shift %d (needs %d lags).'], ...
                        maxLags, nbr, nbc, shift, mLagsNeeded);
                end

                corrMatrix = obj.prepSignals.correlation(mLagsNeeded);
                obj.numBlocks = []; obj.trainingBlocks = [];
            end

            if opts.verbose
                fprintf('Assembling block-Toeplitz matrix: %d block columns, %d block rows.\n', ...
                    nbc, nbr + 1);
            end

            T = obj.fillToeplitzMatrix(corrMatrix, nL, nR, nbr, nbc, shift);

            [Umat, Smat, Vmat] = svd(T, 'econ');

            obj.numBlockColumns = nbc;
            obj.numBlockRows    = nbr;
            obj.shift           = shift;
            obj.toeplitzMatrix  = T;
            obj.U  = Umat;
            obj.S  = diag(Smat);
            obj.VT = Vmat.';

            obj.state(1) = true;
        end

        % =================================================================
        function [A, C, G] = estimateState(obj, order, maxModes, algo)
            %ESTIMATESTATE State-space matrices at one model order.
            %
            %   [A, C, G] = OBJ.estimateState(ORDER) truncates the SVD of the
            %   Toeplitz matrix at ORDER and returns
            %       A  (ORDER x ORDER)              state matrix
            %       C  (nChannels x ORDER)          output matrix
            %       G  (ORDER x nRefChannels)       next-state/output covariance
            %
            %   [A, C, G] = OBJ.estimateState(ORDER, MAXMODES) additionally
            %   truncates the pseudo-inverse of the shifted observability
            %   matrix at MAXMODES singular values ("Crystal Clear SSI"),
            %   suppressing noise modes when the true model order is known.
            %
            %   [A, C, G] = OBJ.estimateState(ORDER, MAXMODES, ALGO) selects
            %   'svd' (default, pseudo-inverse) or 'qr' (faster, less robust)
            %   for the shift-invariance least-squares solve.
            if nargin < 3; maxModes = []; end
            if nargin < 4 || isempty(algo); algo = 'svd'; end

            if ~obj.state(1)
                error('oma:BRSSICovRef:notBuilt', 'Call buildToeplitzCov() first.');
            end
            if order > numel(obj.S)
                error('oma:BRSSICovRef:orderTooHigh', ...
                    'Order cannot exceed %d. Use more block rows/columns.', numel(obj.S));
            end
            if ~ismember(lower(algo), {'svd', 'qr'})
                error('oma:BRSSICovRef:badAlgo', 'algo must be ''svd'' or ''qr''.');
            end

            nL = obj.numAnalisedChannels;
            nR = obj.numRefChannels;
            nbr = obj.numBlockRows;

            Ur  = obj.U(:, 1:order);
            Sr  = obj.S(1:order);
            VTr = obj.VT(1:order, :);

            S2 = sqrt(Sr);
            O  = Ur .* S2.';        % observability, (nL*(nbr+1) x order)
            Z  = S2 .* VTr;         % controllability, (order x nR*nbc)

            OnUp   = O(1 : nL*nbr,             1:order);
            OnDown = O(nL+1 : nL*(nbr+1),      1:order);

            switch lower(algo)
                case 'svd'
                    if ~isempty(maxModes)
                        [u, s, v] = svd(OnUp, 'econ');
                        sInv = 1 ./ diag(s);
                        sInv = sInv(1:maxModes);
                        OnUpInv = v(:, 1:maxModes) * (sInv .* u(:, 1:maxModes).');
                    else
                        OnUpInv = pinv(OnUp);
                    end
                    A = OnUpInv * OnDown;
                case 'qr'
                    [Q, R] = qr(OnUp, 0);
                    A = R \ (Q.' * OnDown);
            end

            C = O(1:nL, 1:order);              % output matrix
            G = Z(1:order, end-nR+1:end);      % next-state/output covariance

            obj.state(2) = true;
        end

        % =================================================================
        function [f, d, phi, lambda] = modalAnalysis(obj, A, C, rescaleFun)
            %MODALANALYSIS Modal parameters from one state-space model.
            %
            %   [F, D, PHI, LAMBDA] = OBJ.modalAnalysis(A, C) eigendecomposes A,
            %   maps the observed eigenvectors through C, discards conjugate
            %   duplicates plus unstable and overdamped poles, converts each
            %   remaining pole to frequency [Hz] and damping [% of critical],
            %   integrates accelerations/velocities to displacements, and
            %   normalises the shape. Outputs are sorted by ascending frequency
            %   and zero-padded to length ORDER.
            %
            %   [...] = OBJ.modalAnalysis(A, C, RESCALEFUN) applies the function
            %   handle RESCALEFUN to each raw mode shape before integration
            %   (used by the multi-setup PoGER merging).
            if nargin < 4; rescaleFun = []; end

            accelCh = obj.accelChannels;
            veloCh  = obj.veloChannels;
            fs      = obj.samplingRate;
            nL      = obj.numAnalisedChannels;

            order = size(A, 1);
            if order ~= size(A, 2)
                error('oma:BRSSICovRef:notSquare', 'A must be square.');
            end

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

                if ~isempty(rescaleFun)
                    shapeI = rescaleFun(shapeI);
                end

                shapeI = oma.util.integrateQuantities(shapeI, accelCh, veloCh, freqI * 2 * pi);
                shapeI = oma.util.rescaleModeShape(shapeI);

                f(i)             = freqI;
                d(i)             = dampI;
                phi(1:numel(shapeI), i) = shapeI;
                lambda(i)        = lambdaI;
            end

            [f, srt] = obj.sortWithNaN(f);
            d      = d(srt);
            phi    = phi(:, srt);
            lambda = lambda(srt);
        end

        % =================================================================
        function [corrSynth, modalContributions] = synthesizeCorrelation(obj, A, C, G, validationBlocks)
            %SYNTHESIZECORRELATION Modally decomposed correlations and mode contributions.
            %
            %   [RSYN, RHO] = OBJ.synthesizeCorrelation(A, C, G) resynthesises
            %   the correlation functions of the identified system, decoupled
            %   per mode (Reynders 2012, Eq. 161):
            %
            %       R_tau^(m) = sum over the conjugate pair of
            %                   Phi_m * mu_m^tau * Gm_m
            %
            %   and returns for each mode the scalar contribution
            %
            %       rho_m = mean over channel pairs of
            %               <R_data, R_syn^(m)> / sqrt(<R_data,R_data><R_syn,R_syn>)
            %
            %   RHO is a physically meaningful stabilization criterion: spurious
            %   noise modes contribute almost nothing to the measured
            %   correlations even when they look numerically stable.
            %
            %   RSYN is (nChannels x nRefChannels x mLags x order/2).
            if nargin < 5; validationBlocks = []; end

            nbr = obj.numBlockRows;
            nbc = obj.numBlockColumns;
            nL  = obj.numAnalisedChannels;
            nR  = obj.numRefChannels;

            order = size(A, 1);
            mLags = nbr + 1 + nbc - 1;

            if ~isempty(obj.numBlocks)
                vb = validationBlocks;
                if isempty(vb); vb = 1:obj.numBlocks; end
                corrData = reshape(mean(obj.prepSignals.corrMatricesBT(vb, :, :, 1:mLags), 1), ...
                    [nL, nR, mLags]);
            else
                R = obj.prepSignals.corrMatrix;
                corrData = R(:, :, 1:mLags);
            end

            [eigvecsR, eigvalsD] = eig(A);
            eigvals = diag(eigvalsD);
            Phi = C * eigvecsR;
            conjIdx = oma.util.removeConjugates(eigvals, eigvecsR, [], true);

            % Peeters (2000) Eq. 2.57: modal participation factors
            Gm = eigvecsR \ G;

            nModes = floor(order / 2);
            corrSynth = zeros(nL, nR, mLags, max(nModes, 1));

            tauPow = (0:mLags-1).';

            for i = 1:numel(conjIdx)
                ind = conjIdx(i);
                lambdaI = eigvals(ind);

                % the pole itself plus its conjugate partner
                sel = abs(eigvals - conj(lambdaI)) <= 1e-8 + 1e-5*abs(lambdaI);
                sel(ind) = true;

                cEig = eigvals(sel).';        % 1 x nSel
                cPhi = Phi(:, sel);           % nL x nSel
                cGm  = Gm(sel, :);            % nSel x nR

                % sum over the selected poles of  mu^tau * phi * gm'
                thisSynth = zeros(nL, nR, mLags);
                for s = 1:numel(cEig)
                    powers = cEig(s) .^ tauPow;                  % mLags x 1
                    outer  = cPhi(:, s) * cGm(s, :);             % nL x nR
                    thisSynth = thisSynth + reshape(outer, [nL, nR, 1]) .* reshape(powers, [1, 1, mLags]);
                end

                if any(abs(imag(thisSynth(:))) > 1e-8 * max(abs(real(thisSynth(:))), [], 'all') + 1e-12)
                    warning('oma:BRSSICovRef:complexSynth', ...
                        'Synthesised correlations are complex for mode %d -- check the pairing.', ind);
                end

                if i <= size(corrSynth, 4)
                    corrSynth(:, :, :, i) = real(thisSynth);
                end
            end

            modalContributions = obj.computeModalContributions( ...
                corrData, corrSynth, numel(conjIdx), nL, nR, order);

            obj.corrMatrixSynth = corrSynth;
        end

        % =================================================================
        function computeModalParams(obj, maxModelOrder, opts)
            %COMPUTEMODALPARAMS Multi-order identification for the stabilization diagram.
            %
            %   OBJ.computeModalParams(MAXORDER) loops over model orders
            %   1..MAXORDER-1, calling estimateState + modalAnalysis (and
            %   synthesizeCorrelation when 'modalContrib' is true) at each, and
            %   fills the result arrays described in OMA.MODALBASE.
            %
            %   Name-value options
            %     'maxModes'     truncate the observability pseudo-inverse
            %     'algo'         'svd' (default) | 'qr'
            %     'modalContrib' true (default) also computes modal contributions
            %     'validationBlocks'  held-out blocks for cross-validated contributions
            %
            %   Cost is dominated by one eigendecomposition per order; the
            %   expensive SVD was already done in buildToeplitzCov.
            arguments
                obj
                maxModelOrder double = []
                opts.maxModes     double = []
                opts.algo         char   = 'svd'
                opts.modalContrib (1,1) logical = true
                opts.validationBlocks double = []
                opts.verbose      (1,1) logical = true
            end

            if ~obj.state(1)
                error('oma:BRSSICovRef:notBuilt', 'Call buildToeplitzCov() first.');
            end

            if isempty(maxModelOrder)
                maxModelOrder = numel(obj.S);
            end
            if maxModelOrder > numel(obj.S)
                error('oma:BRSSICovRef:orderTooHigh', ...
                    'maxModelOrder must be <= %d, got %d.', numel(obj.S), maxModelOrder);
            end

            nL = obj.numAnalisedChannels;

            % row (order+1) holds model order `order`  -> maxModelOrder+1 rows,
            % but pyOMA allocates exactly maxModelOrder rows (orders 0..maxModelOrder-1)
            nRows = maxModelOrder;
            nSol  = maxModelOrder;

            modalFrequencies = zeros(nRows, nSol);
            modalDamping     = zeros(nRows, nSol);
            modeShapes       = complex(zeros(nL, nSol, nRows));
            eigenvalues      = complex(zeros(nRows, nSol));
            if opts.modalContrib
                modalContributions = zeros(nRows, nSol);
            else
                modalContributions = [];
            end

            pb = oma.util.progressBar(maxModelOrder - 1, 'Computing modal parameters', opts.verbose);
            for order = 1:maxModelOrder-1
                pb.step();
                row = order + 1;

                [A, C, G] = obj.estimateState(order, opts.maxModes, opts.algo);
                [f, d, phi, lam] = obj.modalAnalysis(A, C);

                modalFrequencies(row, 1:order) = f(1:order).';
                modalDamping(row, 1:order)     = d(1:order).';
                modeShapes(1:size(phi,1), 1:order, row) = phi(:, 1:order);
                eigenvalues(row, 1:order)      = lam(1:order).';

                if opts.modalContrib
                    [~, delta] = obj.synthesizeCorrelation(A, C, G, opts.validationBlocks);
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
    methods (Access = protected)
        function [corrMatrix, nbr, nbc, trainingBlocks] = resolveCVCorrelation( ...
                obj, numBlocks, trainingBlocks, nbc, nbr, shift, verbose)
            % Re-estimate correlations block-wise and average the training blocks.
            if isempty(trainingBlocks); trainingBlocks = 1:numBlocks; end

            N = obj.prepSignals.totalTimeSteps;
            nBlock = floor(N / numBlocks);

            if isempty(nbc)
                if ~isempty(nbr)
                    nbc = floor(nBlock / 2) - nbr - shift;
                else
                    nbc = floor((floor(nBlock / 2) - shift) / 2);
                end
            end
            if isempty(nbr); nbr = nbc; end
            mLags = nbr + 1 + nbc - 1 + shift;

            obj.prepSignals.corrBlackmanTukey(mLags, 'nSegments', numBlocks, ...
                'refsOnly', true, 'verbose', verbose);

            nL = obj.numAnalisedChannels;
            nR = obj.numRefChannels;
            corrMatrix = reshape(mean( ...
                obj.prepSignals.corrMatricesBT(trainingBlocks, :, :, 1:mLags), 1), [nL, nR, mLags]);
        end
    end

    % =====================================================================
    methods (Static)
        function T = fillToeplitzMatrix(corrMatrix, nL, nR, nbr, nbc, shift)
            %FILLTOEPLITZMATRIX Assemble a block-Toeplitz matrix of correlations.
            %
            %   T = oma.BRSSICovRef.fillToeplitzMatrix(R, NL, NR, NBR, NBC, SHIFT)
            %   returns a (NL*(NBR+1) x NR*NBC) matrix whose (i,j) block is
            %   R(:,:, NBC-j+i+SHIFT). R is (NL x NR x mLags) with lag index 1
            %   holding the zero lag.
            %
            %   Built row by row: each new block row is the previous one shifted
            %   one block to the right, with the newest lag inserted on the left.
            T = zeros(nL * (nbr + 1), nR * nbc);

            % first block row: lags nbc+shift down to 1+shift, left to right
            for ii = 0:nbc-1
                tau = nbc - ii + shift;
                T(1:nL, ii*nR + (1:nR)) = corrMatrix(:, :, tau);
            end

            % subsequent block rows: shift down-and-left, then fill leftmost block
            for i = 1:nbr
                prevRow = (i-1) * nL;
                blk = T(prevRow + (1:nL), 1 : nR*(nbc-1));
                thisRow = i * nL;
                T(thisRow + (1:nL), nR+1 : nR*nbc) = blk;

                tau = nbc + i + shift;
                T(thisRow + (1:nL), 1:nR) = corrMatrix(:, :, tau);
            end
        end

        function modalContributions = computeModalContributions( ...
                corrData, corrSynth, nModesUsed, nL, nR, order)
            %COMPUTEMODALCONTRIBUTIONS Correlation-based contribution factor per mode.
            SigmaData      = zeros(nL * nR, 1);
            SigmaSynth     = zeros(nL * nR, 1);
            SigmaDataSynth = zeros(nL * nR, order);
            modalContributions = zeros(order, 1);

            corrSynthTotal = sum(corrSynth, 4);

            for iR = 1:nR
                for iL = 1:nL
                    k = (iR - 1) * nL + iL;
                    cData  = squeeze(corrData(iL, iR, :));
                    cSynth = squeeze(corrSynthTotal(iL, iR, :));

                    SigmaData(k)  = cData.'  * cData;
                    SigmaSynth(k) = cSynth.' * cSynth;

                    for i = 1:nModesUsed
                        SigmaDataSynth(k, i) = cData.' * squeeze(corrSynth(iL, iR, :, i));
                    end
                end
            end

            denom = sqrt(SigmaData .* SigmaSynth);
            for i = 1:nModesUsed
                rho = SigmaDataSynth(:, i) ./ denom;
                modalContributions(i) = mean(rho, 'omitnan');
            end
        end

        function [sorted, idx] = sortWithNaN(v)
            %SORTWITHNAN Ascending sort placing NaN last (numpy argsort order).
            [sorted, idx] = sort(v);
        end
    end
end
