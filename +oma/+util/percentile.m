function p = percentile(x, q)
%PERCENTILE Linear-interpolation percentile, no toolbox required.
%
%   P = oma.util.percentile(X, Q) returns the Q-th percentile (0 <= Q <= 100)
%   of the finite elements of X, using the same linear-interpolation
%   definition as NumPy's PERCENTILE and the Statistics Toolbox PRCTILE with
%   'Method','approximate' disabled -- i.e.
%
%       rank  = (Q/100) * (n - 1)          (0-based, fractional)
%       P     = x_sorted(floor(rank)) + frac * (next - current)
%
%   Q may be a vector, in which case P has the same shape.
%
%   The toolbox uses this rather than PRCTILE so that the automatic
%   clustering in OMA.STABILCLUSTER runs on a bare MATLAB installation.
%
%   See also SORT, OMA.STABILCLUSTER.

%   SPDX-License-Identifier: GPL-3.0-or-later

x = x(:);
x = x(isfinite(x));

if isempty(x)
    p = nan(size(q));
    return
end

xs = sort(x);
n  = numel(xs);

p = zeros(size(q));
for k = 1:numel(q)
    qq = min(max(q(k), 0), 100);
    rank = (qq / 100) * (n - 1);      % 0-based fractional rank
    lo = floor(rank);
    hi = ceil(rank);
    frac = rank - lo;
    if hi >= n; hi = n - 1; end
    if lo >= n; lo = n - 1; end
    p(k) = xs(lo + 1) + frac * (xs(hi + 1) - xs(lo + 1));
end
end
