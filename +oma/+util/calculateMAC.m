function MAC = calculateMAC(v1, v2)
%CALCULATEMAC Modal Assurance Criterion matrix between two mode shape sets.
%
%   MAC = oma.util.calculateMAC(V1, V2) expects mode shapes in the COLUMNS of
%   V1 (nChannels x nModesA) and V2 (nChannels x nModesB) and returns the
%   (nModesA x nModesB) MAC matrix
%
%       MAC(i,j) = |v1_i^T * conj(v2_j)|^2 / (|v1_i|^2 * |v2_j|^2)
%
%   Values lie in [0, 1]; 1 indicates perfectly correlated shapes.
%
%   Port of pyOMA.core.Helpers.calculateMAC.
%
%   See also OMA.UTIL.CALCULATEMPC, OMA.UTIL.CALCULATEMPD.

%   SPDX-License-Identifier: GPL-3.0-or-later

if isvector(v1); v1 = v1(:); end
if isvector(v2); v2 = v2(:); end

if size(v1, 1) ~= size(v2, 1)
    error('oma:util:calculateMAC:dimMismatch', ...
        'v1 and v2 must have the same number of rows (channels), got %d and %d.', ...
        size(v1, 1), size(v2, 1));
end

% squared 2-norm of each column
v1Norms = sum(v1 .* conj(v1), 1);   % 1 x nModesA
v2Norms = sum(v2 .* conj(v2), 1);   % 1 x nModesB

% NOTE: v1.' is the *non-conjugate* transpose -- matches numpy's v1.T
MAC = abs(v1.' * conj(v2)).^2 ./ (v1Norms.' * v2Norms);

MAC = real(MAC);
end
