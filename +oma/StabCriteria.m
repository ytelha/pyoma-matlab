classdef StabCriteria
%STABCRITERIA Threshold parameters for stabilization-diagram masking.
%
%   C = oma.StabCriteria() returns the defaults (all empty = criterion off).
%   C = oma.StabCriteria('dfMax', 0.01, 'ddMax', 0.05, 'dmacMax', 0.02, ...)
%   sets them by name.
%
%   Pass an instance to OMA.STABILCALC/calculateStabilizationMasks.
%
%   DIFFERENCE CRITERIA (pole-to-pole, consecutive orders)
%     dfMax    max relative frequency difference          e.g. 0.01  (1 %)
%     ddMax    max relative damping difference            e.g. 0.05  (5 %)
%     dmacMax  max (1 - MAC) between the two shapes       e.g. 0.02
%     devMin   min relative eigenvalue difference
%     dmtnMin  min modal transfer norm difference
%
%   A pole is "stable" when it has at least one partner at the previous
%   order satisfying ALL active difference criteria simultaneously.
%
%   ABSOLUTE CRITERIA (single pole)
%     orderRange  [start, step, stop] model orders to display
%     dRange      [min, max] damping ratio band [%]        e.g. [0.1, 5]
%     mpcMin      min Modal Phase Collinearity             e.g. 0.85
%     mpdMax      max Mean Phase Deviation [deg]           e.g. 15
%     mtnMin      min Modal Transfer Norm
%     MCMin       min Modal Contribution                   e.g. 0.02
%     stdfMax     max relative std. dev. of frequency [%]  (variance methods)
%     stddMax     max relative std. dev. of damping [%]    (variance methods)
%
%   PRACTICAL DEFAULTS
%     A good starting point for a clean SSI-cov diagram:
%       oma.StabCriteria('dfMax', 0.01, 'ddMax', 0.05, 'dmacMax', 0.02, ...
%                        'dRange', [0.1 5], 'mpcMin', 0.85, 'mpdMax', 15)
%     Tighten dmacMax before tightening dfMax -- shape consistency separates
%     physical from spurious poles far better than frequency alone.
%
%   Port of pyOMA.core.StabilDiagram.StabCriteria.
%
%   See also OMA.STABILCALC, OMA.STABILCLUSTER.

%   SPDX-License-Identifier: GPL-3.0-or-later

    properties
        orderRange double = []
        dRange     double = []
        stdfMax    double = []
        stddMax    double = []
        mpcMin     double = []
        mpdMax     double = []
        mtnMin     double = []
        dfMax      double = []
        ddMax      double = []
        dmacMax    double = []
        devMin     double = []
        dmtnMin    double = []
        MCMin      double = []
    end

    methods
        function obj = StabCriteria(varargin)
            if mod(numel(varargin), 2) ~= 0
                error('oma:StabCriteria:badArgs', 'Arguments must be name-value pairs.');
            end
            valid = properties(obj);
            for k = 1:2:numel(varargin)
                name = varargin{k};
                if ~ischar(name) && ~isstring(name)
                    error('oma:StabCriteria:badName', 'Property names must be char.');
                end
                name = char(name);
                if ~ismember(name, valid)
                    error('oma:StabCriteria:unknown', ...
                        'Unknown criterion ''%s''. Valid: %s.', name, strjoin(valid.', ', '));
                end
                obj.(name) = varargin{k+1};
            end
        end

        function s = struct(obj)
            %STRUCT Convert to a plain struct of the active (non-empty) criteria.
            s = struct();
            p = properties(obj);
            for k = 1:numel(p)
                v = obj.(p{k});
                if ~isempty(v); s.(p{k}) = v; end
            end
        end

        function disp(obj)
            act = obj.struct();
            f = fieldnames(act);
            if isempty(f)
                fprintf('  oma.StabCriteria: no active criteria\n');
                return
            end
            fprintf('  oma.StabCriteria with %d active criteria:\n', numel(f));
            for k = 1:numel(f)
                fprintf('    %-12s %s\n', f{k}, mat2str(act.(f{k})));
            end
        end
    end

    methods (Static)
        function c = recommended()
            %RECOMMENDED Sensible starting thresholds for an SSI-cov diagram.
            c = oma.StabCriteria('dfMax', 0.01, 'ddMax', 0.05, 'dmacMax', 0.02, ...
                'dRange', [0.1 5], 'mpcMin', 0.85, 'mpdMax', 15);
        end
    end
end
