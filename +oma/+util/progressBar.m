function pb = progressBar(total, label, enabled)
%PROGRESSBAR Minimal text progress indicator (no toolbox, no figure).
%
%   PB = oma.util.progressBar(TOTAL) returns a struct with function handles:
%       PB.step()   advance one step and redraw if a new percent was reached
%       PB.done()   finish the line
%
%   PB = oma.util.progressBar(TOTAL, LABEL, ENABLED) sets the prefix text and
%   allows the bar to be switched off entirely (ENABLED = false makes both
%   calls no-ops, so callers need no conditional logic).
%
%   Equivalent of pyOMA.core.Helpers.simplePbar.

%   SPDX-License-Identifier: GPL-3.0-or-later

if nargin < 2 || isempty(label);   label = '';   end
if nargin < 3 || isempty(enabled); enabled = true; end

if ~enabled || total <= 0
    pb = struct('step', @() [], 'done', @() []);
    return
end

count    = 0;
lastPct  = -1;
started  = false;

pb = struct('step', @stepFcn, 'done', @doneFcn);

    function stepFcn()
        if ~started
            if ~isempty(label); fprintf('%s ', label); end
            started = true;
        end
        count = count + 1;
        pct = floor(100 * count / total);
        if pct > lastPct
            nDots = pct - max(lastPct, 0);
            fprintf(repmat('.', 1, max(nDots, 0)) );
            lastPct = pct;
        end
    end

    function doneFcn()
        if started
            fprintf(' done\n');
        end
    end
end
