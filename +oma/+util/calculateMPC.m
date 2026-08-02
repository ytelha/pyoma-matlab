function MPC = calculateMPC(v)
%CALCULATEMPC Modal Phase Collinearity for each mode shape (column of V).
%
%   MPC = oma.util.calculateMPC(V) returns a 1 x nModes row vector
%
%       MPC_k = |sum_i v_ik^2|^2 / |sum_i v_ik * conj(v_ik)|^2
%
%   MPC is 1 for a perfectly real (monophase / normal) mode and decreases
%   towards 0 as the mode becomes more complex. It is a standard absolute
%   stabilization criterion.
%
%   Port of pyOMA.core.Helpers.calculateMPC.
%
%   See also OMA.UTIL.CALCULATEMPD, OMA.UTIL.CALCULATEMAC.

%   SPDX-License-Identifier: GPL-3.0-or-later

if isvector(v); v = v(:); end

num = abs(sum(v.^2, 1)).^2;
den = abs(sum(v .* conj(v), 1)).^2;

MPC = num ./ den;
end
