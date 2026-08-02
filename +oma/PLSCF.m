classdef PLSCF < oma.ModalBase
%PLSCF poly-reference Least-Squares Complex Frequency-domain identification.
%
%   The frequency-domain counterpart of SSI, and the method behind the
%   commercial "PolyMAX" algorithm. It fits a right matrix-fraction
%   description (RMFD) to positive half spectra and is known for producing
%   exceptionally clean stabilization diagrams.
%
%   WORKFLOW
%   --------
%       prep = oma.PreProcessSignals(y, fs, 'refChannels', [1 3]);
%       prep.corrBlackmanTukey(512);
%       p = oma.PLSCF(prep);
%       p.buildHalfSpectra('nperseg', 512, 'beginFrequency', 0.5, 'endFrequency', 20);
%       p.computeModalParams(30);
%
%   THEORY
%   ------
%   The positive half spectrum is modelled as
%
%       H(omega) = ( sum_j z^j * B_j ) * ( sum_j z^j * A_j )^-1,
%       z = exp(i*omega*dt)
%
%   The numerator coefficients B_j are eliminated analytically, leaving
%   reduced normal equations in the denominator coefficients alpha only
%   (Peeters 2004, Eq. 10). The companion matrix of the denominator
%   polynomial is then eigendecomposed (Reynders 2012, Lemma 2.2) to give
%   the poles, and its eigenvectors mapped through the numerator give the
%   mode shapes.
%
%   Because the model order enters the polynomial degree, order n yields up
%   to n * nRefChannels poles -- far more than SSI at the same n, so use
%   smaller maximum orders (20-40 is typical).
%
%   EXPONENTIAL WINDOW
%   ------------------
%   The correlation functions are tapered with an exponential window to
%   suppress leakage from the truncated tail. That window adds a known
%   artificial damping factor_a = -1/tau, which is subtracted back out of
%   every damping ratio. The frequencies are unaffected.
%
%   Port of pyOMA.core.PLSCF.PLSCF.
%
%   References
%     Peeters, Van der Auweraer et al. (2004), "The PolyMAX frequency-domain
%       method: a new standard for modal parameter estimation", Shock & Vib. 11.
%     Cauberghe (2004), "Applied frequency-domain system identification",
%       PhD thesis, VUB, Sections 3.4ff and 5.2.1.
%
%   See also OMA.VARPLSCF, OMA.BRSSICOVREF, OMA.STABILCALC.

%   SPDX-License-Identifier: GPL-3.0-or-later
%   Copyright (C) 2015-2025  Simon Marwitz, Volkmar Zabel et al. (original Python)

    properties (SetAccess = protected)
        nperseg             double = []
        beginFrequency      double = []
        endFrequency        double = []
        windowDecay         double = 0.001
        factorA             double = []   % artificial damping of the exp. window
        selectedOmegaVector double = []   % [rad/s]
        posHalfSpectra      double = []   % (n_l x n_r x numOmega) complex
        numBlocks           double = []
        trainingBlocks      double = []
    end

    properties (Dependent, SetAccess = private)
        numOmega
    end

    methods
        function obj = PLSCF(prepSignals)
            %PLSCF Construct a pLSCF identification object.
            obj@oma.ModalBase(prepSignals);
            obj.state = false(1, 3);   % [halfSpectra, model, modalParams]
        end

        function v = get.numOmega(obj); v = numel(obj.selectedOmegaVector); end

        % =================================================================
        function buildHalfSpectra(obj, opts)
            %BUILDHALFSPECTRA Positive half spectra over the analysis band.
            %
            %   OBJ.buildHalfSpectra('nperseg', NP) windows the positive
            %   correlation functions with an exponential window, transforms
            %   them with an rFFT of NP points, and keeps the frequency lines
            %   inside (beginFrequency, endFrequency).
            %
            %   Name-value options
            %     'nperseg'         number of correlation lags / FFT length
            %     'beginFrequency'  lower band edge [Hz], default 0
            %     'endFrequency'    upper band edge [Hz], default Nyquist
            %     'windowDecay'     final value of the exponential window in
            %                       (0,1), default 1e-3. Smaller = stronger
            %                       taper = more artificial damping to correct
            %     'numBlocks'       split the record for cross-validation
            %     'trainingBlocks'  which blocks feed the estimate
            %     'weights'         per-training-block weights (renormalised)
            %
            %   Restricting the band is not cosmetic: the polynomial only has
            %   to fit what you keep, so a tight band around the modes of
            %   interest markedly improves the stabilization diagram.
            arguments
                obj
                opts.nperseg        double = []
                opts.beginFrequency double = []
                opts.endFrequency   double = []
                opts.windowDecay    (1,1) double {mustBePositive} = 0.001
                opts.numBlocks      double = []
                opts.trainingBlocks double = []
                opts.weights        double = []
                opts.verbose        (1,1) logical = true
            end

            fs  = obj.prepSignals.samplingRate;
            nyq = fs / 2;

            beginF = opts.beginFrequency; if isempty(beginF); beginF = 0;   end
            endF   = opts.endFrequency;   if isempty(endF);   endF   = nyq; end
            if beginF < 0 || beginF >= nyq
                error('oma:PLSCF:badBand', 'beginFrequency must lie in [0, %g).', nyq);
            end
            if endF <= beginF || endF > nyq
                error('oma:PLSCF:badBand', 'endFrequency must lie in (%g, %g].', beginF, nyq);
            end

            nperseg = opts.nperseg;
            if isempty(nperseg)
                nperseg = obj.prepSignals.mLags;
                if isempty(nperseg)
                    error('oma:PLSCF:noNperseg', ...
                        ['Provide ''nperseg'', or pre-compute correlation functions ', ...
                         'with prepSignals.corrBlackmanTukey(mLags).']);
                end
            end

            if opts.verbose; fprintf('Constructing half-spectrum matrix...\n'); end

            if ~isempty(opts.numBlocks)
                trainingBlocks = opts.trainingBlocks;
                if isempty(trainingBlocks); trainingBlocks = 1:opts.numBlocks; end

                obj.prepSignals.corrBlackmanTukey(nperseg, 'nSegments', opts.numBlocks, ...
                    'refsOnly', true, 'verbose', opts.verbose);

                nL = obj.numAnalisedChannels;
                nR = obj.numRefChannels;
                corrBlocks = obj.prepSignals.corrMatricesBT(trainingBlocks, :, :, 1:nperseg);

                w = opts.weights;
                if isempty(w)
                    correlationMatrix = reshape(mean(corrBlocks, 1), [nL, nR, nperseg]);
                else
                    w = w(:) / sum(w);
                    if numel(w) ~= numel(trainingBlocks)
                        error('oma:PLSCF:badWeights', ...
                            'weights must have one entry per training block (%d).', numel(trainingBlocks));
                    end
                    correlationMatrix = reshape( ...
                        sum(corrBlocks .* w, 1), [nL, nR, nperseg]);
                end
                obj.numBlocks      = opts.numBlocks;
                obj.trainingBlocks = trainingBlocks;
            else
                if strcmp(obj.prepSignals.lastMethod, 'welch')
                    warning('oma:PLSCF:welchNotRecommended', ...
                        ['Welch-based correlations are not recommended for pLSCF: the ', ...
                         'segment window adds a damping bias that cannot be corrected. ', ...
                         'Use prepSignals.corrBlackmanTukey instead.']);
                end
                correlationMatrix = obj.prepSignals.correlation(nperseg);
                obj.numBlocks = []; obj.trainingBlocks = [];
            end

            [omegaVec, spectrum, factorA] = obj.windowedHalfSpectrum( ...
                correlationMatrix, nperseg, opts.windowDecay, beginF, endF, fs);

            obj.beginFrequency      = beginF;
            obj.endFrequency        = endF;
            obj.nperseg             = nperseg;
            obj.windowDecay         = opts.windowDecay;
            obj.selectedOmegaVector = omegaVec;
            obj.posHalfSpectra      = spectrum;
            obj.factorA             = factorA;

            obj.state(1) = true;
        end

        % =================================================================
        function [alpha, betaLI] = estimateModel(obj, order, complexCoefficients)
            %ESTIMATEMODEL Fit the right matrix-fraction model at one order.
            %
            %   [ALPHA, BETA] = OBJ.estimateModel(ORDER) solves the reduced
            %   normal equations (Peeters 2004; Cauberghe 2004 Sec. 5.2.1) and
            %   returns
            %     ALPHA  ((ORDER+1)*nRef x nRef)  denominator coefficients,
            %                                      normalised so the highest
            %                                      block equals the identity
            %     BETA   ((ORDER+1) x nRef x nCh) numerator coefficients
            %
            %   [...] = OBJ.estimateModel(ORDER, true) assumes complex rather
            %   than real polynomial coefficients. Verboven (2002) argues for
            %   complex; in practice real coefficients give cleaner
            %   stabilization diagrams, so FALSE is the default (as in pyOMA).
            if nargin < 3 || isempty(complexCoefficients); complexCoefficients = false; end

            if ~obj.state(1)
                error('oma:PLSCF:notBuilt', 'Call buildHalfSpectra() first.');
            end
            if order > obj.nperseg - 1
                error('oma:PLSCF:orderTooHigh', 'Order cannot exceed nperseg-1 (=%d).', obj.nperseg - 1);
            end

            nL = obj.numAnalisedChannels;
            nR = obj.numRefChannels;
            omegaVec = obj.selectedOmegaVector(:);
            nOmega   = numel(omegaVec);
            H = obj.posHalfSpectra;

            dt = 1 / obj.prepSignals.samplingRate;

            % X_o(k, j) = exp(i * omega_k * dt * j),  j = 0..order
            Xo  = exp(1i * omegaVec * dt * (0:order));      % nOmega x (order+1)
            XoH = Xo';                                      % conjugate transpose

            Ro = obj.asReal(XoH * Xo, complexCoefficients); % (order+1) x (order+1)

            nCoef = (order + 1) * nR;
            RSsolutions = zeros(order + 1, nCoef, nL);
            if complexCoefficients; RSsolutions = complex(RSsolutions); end
            M = zeros(nCoef, nCoef);
            if complexCoefficients; M = complex(M); end

            Yo = complex(zeros(nOmega, nCoef));

            for iL = 1:nL
                % Y_o(k, :) = kron(-X_o(k,:), H(iL, :, k))
                Hk = reshape(H(iL, :, :), [nR, nOmega]).';   % nOmega x nR
                for j = 0:order
                    cols = j * nR + (1:nR);
                    Yo(:, cols) = -Xo(:, j+1) .* Hk;
                end

                So = obj.asReal(XoH * Yo,  complexCoefficients);   % (order+1) x nCoef
                To = obj.asReal(Yo' * Yo,  complexCoefficients);   % nCoef x nCoef

                RSsolution = Ro \ So;

                M = M + (To - So' * RSsolution);

                RSsolutions(:, :, iL) = RSsolution;
            end

            % factor 2 from the derivative of the quadratic cost function
            % (Peeters 2004, Eq. 10) -- applies to the whole channel sum
            M = 2 * M;

            Maa = M(1 : order*nR, 1 : order*nR);
            Mab = M(1 : order*nR, end-nR+1 : end);

            alphaB = -(Maa \ Mab);
            alpha  = [alphaB; eye(nR)];        % ((order+1)*nR x nR)

            betaLI = zeros(order + 1, nR, nL);
            if complexCoefficients; betaLI = complex(betaLI); end
            for iL = 1:nL
                betaL = -RSsolutions(:, :, iL) * alpha;    % (order+1) x nR
                betaLI(:, :, iL) = betaL;
            end

            obj.state(2) = true;
        end

        % =================================================================
        function [f, d, phi, lambda] = modalAnalysisStateSpace(obj, alpha, betaLI)
            %MODALANALYSISSTATESPACE Poles and shapes from the RMFD coefficients.
            %
            %   [F, D, PHI, LAMBDA] = OBJ.modalAnalysisStateSpace(ALPHA, BETA)
            %   converts the matrix polynomial into its companion (state-space)
            %   form (Reynders 2012, Lemma 2.2), eigendecomposes it, and
            %   converts each retained pole to
            %
            %       lambda = log(mu) * fs
            %       f      = |lambda| / (2*pi)
            %       d      = -100 * ( Re(lambda)/|lambda| - factor_a*fs/(2*pi*f) )
            %
            %   The second term removes the artificial damping introduced by
            %   the exponential window.
            %
            %   Poles outside [beginFrequency, endFrequency] are discarded --
            %   the polynomial was never fitted there, so those poles are
            %   mathematical artefacts.
            accelCh = obj.prepSignals.accelChannels;
            veloCh  = obj.prepSignals.veloChannels;

            nL = obj.numAnalisedChannels;
            nR = obj.numRefChannels;
            fs = obj.prepSignals.samplingRate;
            factorA = obj.factorA;

            order = size(alpha, 1) / nR - 1;

            % --- companion matrix A_c and output matrix C_c ---------------
            Ap = alpha(end-nR+1:end, :);            % highest-order block
            Bp = betaLI(order+1, :, :);
            Bp = reshape(Bp, [nR, nL]).';           % nL x nR

            Ac = zeros(order*nR, order*nR);
            Cc = zeros(nL, order*nR);
            if ~isreal(alpha); Ac = complex(Ac); Cc = complex(Cc); end

            for pi_ = 0:order-1
                ApI = alpha((order - pi_ - 1)*nR + (1:nR), :);
                blockAc = -(Ap \ ApI);
                Ac(1:nR, pi_*nR + (1:nR)) = blockAc;

                BpI = reshape(betaLI(order - pi_, :, :), [nR, nL]).';   % nL x nR
                Cc(:, pi_*nR + (1:nR)) = BpI + Bp * blockAc;
            end
            Ac(nR+1:end, 1:(order-1)*nR) = eye((order-1)*nR);

            [eigvecsR, eigvalsD] = eig(Ac);
            eigvals = diag(eigvalsD);

            conjIdx = oma.util.removeConjugates(eigvals, eigvecsR, [], true);
            nModes = numel(conjIdx);

            f      = zeros(nModes, 1);
            d      = zeros(nModes, 1);
            phi    = complex(zeros(nL, nModes));
            lambda = complex(zeros(nModes, 1));

            Phi = Cc * eigvecsR;

            % pyOMA iterates the conjugate indices in reverse order
            revIdx = flipud(conjIdx(:));
            for i = 1:nModes
                ind = revIdx(i);
                lambdaI = log(eigvals(ind)) * fs;

                freqI = abs(lambdaI) / (2*pi);
                dampI = obj.computeDamping(lambdaI, freqI, factorA, fs);

                shapeI = Phi(:, ind);
                shapeI = oma.util.integrateQuantities(shapeI, accelCh, veloCh, freqI * 2*pi);
                shapeI = oma.util.rescaleModeShape(shapeI);

                f(i) = freqI;
                d(i) = dampI;
                phi(:, i) = shapeI;
                lambda(i) = lambdaI;
            end

            [~, srt] = sort(f);
            % drop poles outside the fitted frequency band
            keep = f(srt) >= obj.beginFrequency & f(srt) <= obj.endFrequency;
            srt = srt(keep);

            f = f(srt); d = d(srt); phi = phi(:, srt); lambda = lambda(srt);
        end

        % =================================================================
        function computeModalParams(obj, maxModelOrder, opts)
            %COMPUTEMODALPARAMS Multi-order identification for the stabilization diagram.
            %
            %   OBJ.computeModalParams(MAXORDER) fits the RMFD at every order
            %   1..MAXORDER and stores the poles. Note that order n produces up
            %   to n*nRefChannels poles, so the result arrays are wider than
            %   for the SSI methods.
            %
            %   Name-value option 'complexCoefficients' (default false).
            arguments
                obj
                maxModelOrder (1,1) double {mustBeInteger, mustBePositive}
                opts.complexCoefficients (1,1) logical = false
                opts.verbose (1,1) logical = true
            end

            if ~obj.state(1)
                error('oma:PLSCF:notBuilt', 'Call buildHalfSpectra() first.');
            end
            if maxModelOrder > obj.nperseg - 1
                error('oma:PLSCF:orderTooHigh', ...
                    'maxModelOrder (%d) exceeds nperseg-1 (=%d).', maxModelOrder, obj.nperseg - 1);
            end

            nL = obj.numAnalisedChannels;
            nR = obj.numRefChannels;

            % Order n yields up to n*nR poles; after conjugate removal at most
            % half of those survive when coefficients are real.
            nRows = maxModelOrder;
            if opts.complexCoefficients
                nSol = maxModelOrder * nR;
            else
                nSol = floor(maxModelOrder * nR / 2);
            end

            modalFrequencies = zeros(nRows, nSol);
            modalDamping     = zeros(nRows, nSol);
            modeShapes       = complex(zeros(nL, nSol, nRows));
            eigenvalues      = complex(zeros(nRows, nSol));

            pb = oma.util.progressBar(maxModelOrder - 1, 'Computing modal parameters', opts.verbose);
            for order = 1:maxModelOrder-1
                pb.step();
                row = order + 1;

                [alpha, betaLI] = obj.estimateModel(order, opts.complexCoefficients);
                [f, d, phi, lam] = obj.modalAnalysisStateSpace(alpha, betaLI);

                n = numel(f);
                if n == 0; continue; end
                n = min(n, nSol);

                modalFrequencies(row, 1:n) = f(1:n).';
                modalDamping(row, 1:n)     = d(1:n).';
                modeShapes(:, 1:n, row)    = phi(:, 1:n);
                eigenvalues(row, 1:n)      = lam(1:n).';
            end
            pb.done();

            obj.maxModelOrder      = maxModelOrder;
            obj.modalFrequencies   = modalFrequencies;
            obj.modalDamping       = modalDamping;
            obj.modeShapes         = modeShapes;
            obj.eigenvalues        = eigenvalues;
            obj.modalContributions = [];

            obj.state(3) = true;
        end
    end

    % =====================================================================
    methods (Access = protected)
        function d = computeDamping(~, lambdaI, freqI, factorA, fs)
            % Damping ratio [%], with the exponential-window correction.
            if isempty(factorA)
                d = real(lambdaI) / abs(lambdaI) * (-100);
            else
                d = (real(lambdaI) / abs(lambdaI) - factorA * fs / (freqI * 2 * pi)) * (-100);
            end
        end
    end

    methods (Static, Access = protected)
        function [omegaVec, spectrum, factorA] = windowedHalfSpectrum( ...
                correlationMatrix, nperseg, windowDecay, beginF, endF, fs)
            %WINDOWEDHALFSPECTRUM Exponential window + rFFT + band selection.
            tau = -nperseg / log(windowDecay);
            k   = (0:nperseg-1).';
            win = exp(-k / tau);            % scipy ('exponential', 0, tau)
            factorA = -1 / tau;

            R = correlationMatrix(:, :, 1:nperseg);
            Rw = R .* reshape(win, 1, 1, []);

            nF = floor(nperseg/2) + 1;
            spec = fft(Rw, nperseg, 3);
            spec = spec(:, :, 1:nF);

            freqs = (0:nF-1).' * (fs / nperseg);
            keep  = freqs > beginF & freqs < endF;

            omegaVec = freqs(keep) * 2 * pi;
            spectrum = spec(:, :, keep);

            if isempty(omegaVec)
                error('oma:PLSCF:emptyBand', ...
                    ['No frequency lines fall inside (%g, %g) Hz with nperseg = %d ', ...
                     '(resolution %g Hz). Widen the band or increase nperseg.'], ...
                    beginF, endF, nperseg, fs/nperseg);
            end
        end

        function out = asReal(arr, complexCoefficients)
            if complexCoefficients; out = arr; else; out = real(arr); end
        end
    end
end
