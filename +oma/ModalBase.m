classdef (Abstract) ModalBase < handle
%MODALBASE Abstract base class for all OMA identification methods.
%
%   Every identification method in this toolbox (SSI-cov, SSI-data, pLSCF,
%   PRCE, ERA) derives from ModalBase. The class fixes the result layout that
%   the stabilization diagram consumes, and provides the numerical utilities
%   that all methods share.
%
%   RESULT LAYOUT (identical to pyOMA)
%   ----------------------------------
%   Results are stored per model order in arrays whose ROW INDEX is
%   (order + 1), so row 1 holds model order 0 (always empty) and row k holds
%   model order k-1. This keeps a 1:1 correspondence with the Python arrays.
%
%     modalFrequencies    (maxModelOrder+1 x nSolutions)   [Hz]
%     modalDamping        (maxModelOrder+1 x nSolutions)   [% of critical]
%     eigenvalues         (maxModelOrder+1 x nSolutions)   complex
%     modeShapes          (nChannels x nSolutions x maxModelOrder+1) complex
%     modalContributions  (maxModelOrder+1 x nSolutions)   [-] or []
%
%   Unused entries are zero. nSolutions is the largest number of physical
%   modes that can appear at any order (order/2 for state-space methods).
%
%   SUBCLASS CONTRACT
%   -----------------
%   A subclass must implement:
%     computeModalParams(maxModelOrder, ...)  fill the arrays above
%     modalAnalysis(...)                      one order -> f, d, phi, lambda
%   and should set obj.state flags as its pipeline stages complete.
%
%   Port of pyOMA.core.ModalBase.ModalBase.
%
%   See also OMA.BRSSICOVREF, OMA.SSIDATAMC, OMA.PLSCF, OMA.PRCE, OMA.ERA,
%   OMA.STABILCALC.

%   SPDX-License-Identifier: GPL-3.0-or-later
%   Copyright (C) 2015-2025  Simon Marwitz, Volkmar Zabel et al. (original Python)

    properties
        prepSignals            % oma.PreProcessSignals
        setupName   char = ''
        startTime        = []

        maxModelOrder      double = []
        eigenvalues        double = []
        modalDamping       double = []
        modalFrequencies   double = []
        modeShapes         double = []
        modalContributions double = []
    end

    properties (SetAccess = protected)
        numAnalisedChannels double = []
        numRefChannels      double = []
        state logical = false(1, 3)   % pipeline stage flags
    end

    properties (Dependent, SetAccess = private)
        accelChannels
        veloChannels
        dispChannels
        samplingRate
        numSolutions
    end

    methods
        function obj = ModalBase(prepSignals)
            %MODALBASE Construct from a pre-processed signal object.
            if nargin == 0 || isempty(prepSignals); return; end

            if ~isa(prepSignals, 'oma.PreProcessSignals')
                error('oma:ModalBase:badInput', ...
                    'prepSignals must be an oma.PreProcessSignals, got %s.', class(prepSignals));
            end
            obj.prepSignals         = prepSignals;
            obj.setupName           = prepSignals.setupName;
            obj.startTime           = prepSignals.startTime;
            obj.numAnalisedChannels = prepSignals.numAnalisedChannels;
            obj.numRefChannels      = prepSignals.numRefChannels;
        end

        function v = get.accelChannels(obj); v = obj.prepSignals.accelChannels; end
        function v = get.veloChannels(obj);  v = obj.prepSignals.veloChannels;  end
        function v = get.dispChannels(obj);  v = obj.prepSignals.dispChannels;  end
        function v = get.samplingRate(obj);  v = obj.prepSignals.samplingRate;  end
        function v = get.numSolutions(obj)
            if isempty(obj.modalFrequencies); v = []; else; v = size(obj.modalFrequencies, 2); end
        end

        function [f, d, phi] = modesAtOrder(obj, order)
            %MODESATORDER Non-zero modes identified at one model order.
            %
            %   [F, D, PHI] = OBJ.modesAtOrder(ORDER) returns the frequencies
            %   [Hz], damping ratios [%] and mode shapes at model ORDER, with
            %   the zero padding removed and sorted by ascending frequency.
            row = order + 1;
            if row < 1 || row > size(obj.modalFrequencies, 1)
                error('oma:ModalBase:badOrder', 'Order %d is outside [0, %d].', ...
                    order, size(obj.modalFrequencies, 1) - 1);
            end
            f = obj.modalFrequencies(row, :).';
            keep = ~isnan(f) & f ~= 0;
            f = f(keep);
            d = obj.modalDamping(row, keep).';
            phi = squeeze(obj.modeShapes(:, keep, row));
            [f, srt] = sort(f);
            d = d(srt);
            phi = phi(:, srt);
        end

        function s = summary(obj)
            %SUMMARY Short description of the identification result.
            str = sprintf('%s "%s": %d channels, %d refs, orders 0..%d', ...
                class(obj), obj.setupName, obj.numAnalisedChannels, ...
                obj.numRefChannels, obj.maxModelOrder);
            if nargout > 0; s = str; else; disp(str); end
        end

        function saveState(obj, fname)
            %SAVESTATE Save the identification result to a .mat file.
            %   The stored struct can be reloaded with OBJ.loadState. Only the
            %   results are stored, not the signal object.
            s = struct(); %#ok<NASGU>
            s = obj.collectState();
            [d, ~, ~] = fileparts(fname);
            if ~isempty(d) && ~isfolder(d); mkdir(d); end
            save(fname, '-struct', 's', '-v7.3');
        end
    end

    methods (Access = protected)
        function s = collectState(obj)
            s = struct( ...
                'className',          class(obj), ...
                'state',              obj.state, ...
                'setupName',          obj.setupName, ...
                'maxModelOrder',      obj.maxModelOrder, ...
                'modalFrequencies',   obj.modalFrequencies, ...
                'modalDamping',       obj.modalDamping, ...
                'modeShapes',         obj.modeShapes, ...
                'eigenvalues',        obj.eigenvalues, ...
                'modalContributions', obj.modalContributions);
        end

        function applyState(obj, s)
            obj.state              = s.state;
            obj.setupName          = s.setupName;
            obj.maxModelOrder      = s.maxModelOrder;
            obj.modalFrequencies   = s.modalFrequencies;
            obj.modalDamping       = s.modalDamping;
            obj.modeShapes         = s.modeShapes;
            obj.eigenvalues        = s.eigenvalues;
            obj.modalContributions = s.modalContributions;
        end
    end

    % =====================================================================
    methods (Static)
        function varargout = removeConjugates(varargin)
            %REMOVECONJUGATES See OMA.UTIL.REMOVECONJUGATES.
            [varargout{1:nargout}] = oma.util.removeConjugates(varargin{:});
        end

        function v = integrateQuantities(varargin)
            %INTEGRATEQUANTITIES See OMA.UTIL.INTEGRATEQUANTITIES.
            v = oma.util.integrateQuantities(varargin{:});
        end

        function v = rescaleModeShape(varargin)
            %RESCALEMODESHAPE See OMA.UTIL.RESCALEMODESHAPE.
            v = oma.util.rescaleModeShape(varargin{:});
        end

        function [f, d] = discreteEigToModal(lambdaDiscrete, samplingRate)
            %DISCRETEEIGTOMODAL Discrete-time eigenvalue -> frequency and damping.
            %
            %   [F, D] = oma.ModalBase.discreteEigToModal(MU, FS) converts a
            %   discrete-time (z-domain) pole MU to
            %       a = |atan2(Im(mu), Re(mu))|,  b = log|mu|
            %       f = sqrt(a^2 + b^2) * fs / (2*pi)       [Hz]
            %       d = 100 * |b| / sqrt(a^2 + b^2)         [% of critical]
            %
            %   This is the form used by SSI-cov and SSI-data (Peeters 1999,
            %   Doehler 2012). It is numerically equivalent to
            %   lambda = log(mu)*fs, f = |lambda|/(2*pi), d = -100*Re(lambda)/|lambda|
            %   (the form used by pLSCF/PRCE/ERA) but avoids a complex LOG.
            a = abs(atan2(imag(lambdaDiscrete), real(lambdaDiscrete)));
            b = log(abs(lambdaDiscrete));
            f = sqrt(a.^2 + b.^2) * samplingRate / 2 / pi;
            d = 100 * abs(b) ./ sqrt(a.^2 + b.^2);
        end
    end
end
