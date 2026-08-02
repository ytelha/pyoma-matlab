classdef SSIData < oma.SSIDataMC
%SSIDATA Classic data-driven SSI (shift-invariance variant, no noise model).
%
%   Same block-Hankel / LQ / SVD front end as OMA.SSIDATAMC, but A is obtained
%   from the shift-invariance of the observability matrix (exactly as in
%   SSI-cov) rather than from a least-squares fit of the state sequence:
%
%       O_up * A = O_down        =>     A = pinv(O_up) * O_down
%       C = O(1:n_l, :)
%
%   No noise covariances Q, R, S are produced, so no Kalman filter and no
%   signal-synthesis based modal contributions are available. In exchange it
%   is considerably faster than OMA.SSIDATAMC and never trips over degenerate
%   residual covariances on noise-free data.
%
%   USE THIS WHEN
%     * you only need the stabilization diagram (frequencies, damping, MAC)
%     * the data are synthetic/noise-free and the DARE in SSIDataMC fails
%     * runtime matters more than the extra contribution criterion
%
%   Example
%       ssi = oma.SSIData(prep);
%       ssi.buildBlockHankel(40);
%       ssi.computeModalParams(60);
%
%   Port of pyOMA.core.SSIData.SSIData.
%
%   See also OMA.SSIDATAMC, OMA.BRSSICOVREF.

%   SPDX-License-Identifier: GPL-3.0-or-later
%   Copyright (C) 2015-2025  Simon Marwitz, Volkmar Zabel et al. (original Python)

    methods
        function obj = SSIData(prepSignals)
            obj@oma.SSIDataMC(prepSignals);
        end

        function [A, C, Q, R, S] = estimateState(obj, order, maxModes, algo)
            %ESTIMATESTATE State matrices from the shift-invariance of O.
            %
            %   [A, C] = OBJ.estimateState(ORDER) returns the state and output
            %   matrices. Q, R and S are returned empty -- this variant has no
            %   noise model.
            %
            %   [A, C] = OBJ.estimateState(ORDER, MAXMODES) truncates the
            %   pseudo-inverse of O_up at MAXMODES singular values
            %   ("Crystal Clear SSI").
            %
            %   [A, C] = OBJ.estimateState(ORDER, MAXMODES, ALGO) picks 'svd'
            %   (default) or 'qr' for the least-squares solve.
            if nargin < 3; maxModes = []; end
            if nargin < 4 || isempty(algo); algo = 'svd'; end

            if ~obj.state(1)
                error('oma:SSIData:notBuilt', 'Call buildBlockHankel() first.');
            end
            if order > numel(obj.S)
                error('oma:SSIData:orderTooHigh', 'Order cannot exceed %d.', numel(obj.S));
            end
            if ~ismember(lower(algo), {'svd', 'qr'})
                error('oma:SSIData:badAlgo', 'algo must be ''svd'' or ''qr''.');
            end

            nL  = obj.numAnalisedChannels;
            nbr = obj.numBlockRows;

            Ur = obj.U(:, 1:order);
            Sr = obj.S(1:order);

            S2 = sqrt(Sr);
            O  = Ur .* S2.';

            OnUp   = O(1 : nL*nbr,        1:order);
            OnDown = O(nL+1 : nL*(nbr+1), 1:order);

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
                    [Qq, Rq] = qr(OnUp, 0);
                    A = Rq \ (Qq.' * OnDown);
            end

            C = O(1:nL, 1:order);
            Q = []; R = []; S = [];

            obj.state(2) = true;
        end

        function computeModalParams(obj, maxModelOrder, opts)
            %COMPUTEMODALPARAMS Multi-order identification (no modal contributions).
            arguments
                obj
                maxModelOrder double = []
                opts.maxModes double = []
                opts.algo     char   = 'svd'
                opts.verbose  (1,1) logical = true
            end

            if ~obj.state(1)
                error('oma:SSIData:notBuilt', 'Call buildBlockHankel() first.');
            end
            if isempty(maxModelOrder); maxModelOrder = numel(obj.S); end
            if maxModelOrder > numel(obj.S)
                error('oma:SSIData:orderTooHigh', 'maxModelOrder must be <= %d.', numel(obj.S));
            end

            nL = obj.numAnalisedChannels;
            modalFrequencies = zeros(maxModelOrder, maxModelOrder);
            modalDamping     = zeros(maxModelOrder, maxModelOrder);
            modeShapes       = complex(zeros(nL, maxModelOrder, maxModelOrder));
            eigenvalues      = complex(zeros(maxModelOrder, maxModelOrder));

            pb = oma.util.progressBar(maxModelOrder-1, 'Computing modal parameters', opts.verbose);
            for order = 1:maxModelOrder-1
                pb.step();
                row = order + 1;
                [A, C] = obj.estimateState(order, opts.maxModes, opts.algo);
                [f, d, phi, lam] = obj.modalAnalysis(A, C);

                modalFrequencies(row, 1:order) = f(1:order).';
                modalDamping(row, 1:order)     = d(1:order).';
                modeShapes(1:size(phi,1), 1:order, row) = phi(:, 1:order);
                eigenvalues(row, 1:order)      = lam(1:order).';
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
end
