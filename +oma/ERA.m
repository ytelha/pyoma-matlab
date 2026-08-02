classdef ERA < oma.ModalBase
%ERA Eigensystem Realisation Algorithm (input-output, requires excitation).
%
%   The only INPUT-OUTPUT method in this toolbox: ERA needs a measured
%   excitation signal F in addition to the responses, so it is an EMA
%   (experimental modal analysis) method rather than a true OMA one. Include
%   it when a shaker or impact hammer record is available and you want an
%   independent reference for the output-only results.
%
%   WORKFLOW
%   --------
%       prep = oma.PreProcessSignals(y, fs, 'F', force);
%       e = oma.ERA(prep);
%       e.calculateIRF();          % FRF = Y(f)/F(f), then inverse transform
%       e.buildHankelMatrix(60);
%       e.computeStateMatrices();
%       e.computeModalParams(40);
%
%   THEORY
%   ------
%   ERA (Juang & Pappa 1985) realises a minimal state-space model from
%   Markov parameters (impulse-response samples) h_k = C A^(k-1) B. The
%   Hankel matrix of those samples factors as H = O * Gamma; a truncated SVD
%   gives O = U*sqrt(S), and A follows from the shift-invariance
%   O_up * A = O_down -- exactly as in SSI-cov, with impulse responses in
%   place of correlation functions. (That equivalence is why SSI-cov is
%   sometimes called "ERA applied to correlation functions": under white
%   excitation the two coincide up to a scaling.)
%
%   LIMITATION (inherited from pyOMA): the FRF is estimated by plain
%   spectral division Y(f)/F(f) with a single Hamming window over the whole
%   record -- no averaging, no coherence weighting. That is fine for clean
%   impact/shaker data and poor for noisy records. For output-only data use
%   OMA.BRSSICOVREF instead.
%
%   Port of pyOMA.core.ERA.ERA.
%
%   See also OMA.BRSSICOVREF, OMA.PRCE.

%   SPDX-License-Identifier: GPL-3.0-or-later
%   Copyright (C) 2015-2025  Simon Marwitz, Volkmar Zabel, Andrei Udrea et al.

    properties (SetAccess = protected)
        numBlockColumns double = []
        numBlockRows    double = []
        hankelMatrix    double = []
        IRF             double = []   % (nChannels x nTimeSteps)
        Oi              double = []   % observability matrix
        outputMatrix    double = []   % C
    end

    methods
        function obj = ERA(prepSignals)
            %ERA Construct an ERA identification object.
            obj@oma.ModalBase(prepSignals);
            obj.state = false(1, 3);   % [hankel, stateMatrices, modalParams]
        end

        function calculateIRF(obj)
            %CALCULATEIRF Impulse-response functions from measured input and output.
            %
            %   OBJ.calculateIRF() computes, per channel,
            %       FRF(f) = FFT(hamming .* y) / FFT(hamming .* F)
            %   and inverse-transforms it. Requires prepSignals.F to hold the
            %   measured excitation.
            if isempty(obj.prepSignals.F)
                error('oma:ERA:noExcitation', ...
                    ['ERA requires a measured excitation. Construct the signal object ', ...
                     'with oma.PreProcessSignals(y, fs, ''F'', force).']);
            end

            y = obj.prepSignals.signals;
            F = obj.prepSignals.F(:);
            nCh = size(y, 2);
            nT  = numel(F);

            if size(y, 1) < nT
                error('oma:ERA:lengthMismatch', ...
                    'Excitation (%d samples) is longer than the responses (%d samples).', ...
                    nT, size(y, 1));
            end

            w = hammingWin(nT);

            Ffft = fftReal(w .* F, nT);
            if any(abs(Ffft) < eps)
                warning('oma:ERA:zeroInput', ...
                    ['The excitation spectrum has near-zero lines; the FRF will be ', ...
                     'ill-conditioned there. Consider a broadband excitation.']);
            end

            nF = floor(nT/2) + 1;
            FRF = complex(zeros(nF, nCh));
            for c = 1:nCh
                FRF(:, c) = fftReal(w .* y(1:nT, c), nT) ./ Ffft;
            end

            irf = zeros(nT, nCh);
            for c = 1:nCh
                irf(:, c) = oma.util.irfft(FRF(:, c), nT);
            end

            obj.IRF = irf.';
        end

        function buildHankelMatrix(obj, numBlockColumns)
            %BUILDHANKELMATRIX Shifted Hankel matrix of the impulse responses.
            %
            %   OBJ.buildHankelMatrix(NBC) stacks NBC+1 block rows, each of
            %   which is the impulse-response matrix shifted one sample
            %   further, giving a (nCh*(NBC+1) x NBC) Hankel matrix.
            arguments
                obj
                numBlockColumns (1,1) double {mustBeInteger, mustBePositive}
            end
            if isempty(obj.IRF)
                error('oma:ERA:noIRF', 'Call calculateIRF() first.');
            end

            nCh = obj.prepSignals.numAnalisedChannels;
            numBlockRows = numBlockColumns + 1;

            if size(obj.IRF, 2) < numBlockColumns + numBlockRows
                error('oma:ERA:tooShort', ...
                    'IRF has %d samples, need at least %d for %d block columns.', ...
                    size(obj.IRF, 2), numBlockColumns + numBlockRows, numBlockColumns);
            end

            obj.numBlockColumns = numBlockColumns;
            obj.numBlockRows    = numBlockRows;

            H = complex(zeros(nCh * numBlockRows, numBlockColumns));
            for i = 0:numBlockRows-1
                j = i + 1;
                H(i*nCh + (1:nCh), :) = obj.IRF(1:nCh, j + (1:numBlockColumns));
            end

            obj.hankelMatrix = H;
            obj.state(1) = true;
        end

        function computeStateMatrices(obj, maxModelOrder)
            %COMPUTESTATEMATRICES SVD of the Hankel matrix -> observability matrix.
            if nargin < 2; maxModelOrder = []; end
            if ~obj.state(1)
                error('oma:ERA:notBuilt', 'Call buildHankelMatrix() first.');
            end

            nCh = obj.prepSignals.numAnalisedChannels;

            [U, Smat, ~] = svd(obj.hankelMatrix, 'econ');
            Ssqrt = sqrt(diag(Smat));

            Oi = U .* Ssqrt.';
            C  = Oi(1:nCh, :);

            obj.Oi           = Oi;
            obj.outputMatrix = C;
            if isempty(maxModelOrder)
                maxModelOrder = size(Oi, 2);
            end
            obj.maxModelOrder = maxModelOrder;

            obj.state(2) = true;
            obj.state(3) = false;
        end

        function computeModalParams(obj, maxModelOrder, opts)
            %COMPUTEMODALPARAMS Multi-order ERA identification.
            arguments
                obj
                maxModelOrder double = []
                opts.verbose (1,1) logical = true
            end

            if ~obj.state(2)
                error('oma:ERA:noStates', 'Call computeStateMatrices() first.');
            end
            if ~isempty(maxModelOrder)
                if maxModelOrder > obj.maxModelOrder
                    error('oma:ERA:orderTooHigh', ...
                        'maxModelOrder (%d) exceeds the available %d.', maxModelOrder, obj.maxModelOrder);
                end
                obj.maxModelOrder = maxModelOrder;
            end
            maxModelOrder = obj.maxModelOrder;

            nCh = obj.prepSignals.numAnalisedChannels;
            nbr = obj.numBlockRows;
            Oi  = obj.Oi;
            C   = obj.outputMatrix;
            fs  = obj.prepSignals.samplingRate;

            modalFrequencies = zeros(maxModelOrder, maxModelOrder);
            modalDamping     = zeros(maxModelOrder, maxModelOrder);
            eigenvalues      = complex(zeros(maxModelOrder, maxModelOrder));
            modeShapes       = complex(zeros(nCh, maxModelOrder, maxModelOrder));

            pb = oma.util.progressBar(maxModelOrder-1, 'Computing modal parameters', opts.verbose);
            for order = 1:maxModelOrder-1
                pb.step();
                row = order + 1;

                Oi0 = Oi(1 : nCh*(nbr-1),      1:order);
                Oi1 = Oi(nCh+1 : nCh*nbr,      1:order);

                A = pinv(Oi0) * Oi1;

                [eigvecs, eigvalsD] = eig(A);
                mu = diag(eigvalsD);

                [muS, vecS] = oma.util.removeConjugates(mu, eigvecs);

                for k = 1:numel(muS)
                    lambdaK = log(complex(muS(k))) * fs;
                    modalFrequencies(row, k) = abs(lambdaK) / (2*pi);
                    modalDamping(row, k)     = real(lambdaK) / abs(lambdaK) * (-100);
                    eigenvalues(row, k)      = lambdaK;
                    shape = C(:, 1:order) * vecS(:, k);
                    modeShapes(:, k, row)    = oma.util.rescaleModeShape(shape);
                end
            end
            pb.done();

            obj.modalFrequencies   = modalFrequencies;
            obj.modalDamping       = modalDamping;
            obj.modeShapes         = modeShapes;
            obj.eigenvalues        = eigenvalues;
            obj.modalContributions = [];

            obj.state(3) = true;
        end
    end
end

% ---------------------------------------------------------------------------
function w = hammingWin(n)
% Symmetric Hamming window (numpy.hamming), no toolbox required.
if n == 1; w = 1; return; end
k = (0:n-1).';
w = 0.54 - 0.46 * cos(2*pi*k/(n-1));
end

function X = fftReal(x, n)
% One-sided FFT (numpy.fft.rfft).
X = fft(x, n);
X = X(1:floor(n/2)+1);
end
