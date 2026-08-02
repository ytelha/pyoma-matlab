function [L, Q] = lqDecomp(a, mode, unique)
%LQDECOMP LQ decomposition A = L*Q with L lower triangular, Q orthonormal rows.
%
%   [L, Q] = oma.util.lqDecomp(A) computes the ECONOMY LQ decomposition: for
%   A of size (M x N) with M <= N, L is (M x M) lower triangular and Q is
%   (M x N) with orthonormal rows.
%
%   [L, Q] = oma.util.lqDecomp(A, MODE, UNIQUE)
%       MODE   'reduced' (default) | 'full' | 'complete'
%              'full' is an ALIAS for 'reduced', matching NumPy -- which is
%              what pyOMA relies on when it calls lq_decomp(H, mode='full').
%              Only 'complete' returns the square (N x N) Q.
%       UNIQUE true (default) forces the diagonal of L to be non-negative,
%              removing the sign ambiguity of the QR so repeated calls give
%              bit-identical results across LAPACK builds (Doehler 2011).
%
%   Implemented via the QR of the transpose:
%       A' = Q_qr * R      =>   A = R' * Q_qr'   =>   L = R', Q = Q_qr'
%
%   Used by SSI-data to factor the block-Hankel matrix, where the LQ form
%   gives the projection of the future outputs onto the past reference
%   outputs without ever forming the (huge) data covariance explicitly.
%
%   MEMORY WARNING: the Hankel matrix has one COLUMN PER TIME STEP, so N is
%   the record length. 'complete' would allocate an (N x N) Q -- 800 GB for a
%   100k-sample record. Never use 'complete' on measurement data.
%
%   Port of pyOMA.core.Helpers.lq_decomp.
%
%   See also QR, OMA.SSIDATAMC.

%   SPDX-License-Identifier: GPL-3.0-or-later

if nargin < 2 || isempty(mode);   mode = 'reduced'; end
if nargin < 3 || isempty(unique); unique = true;    end

switch lower(mode)
    case {'reduced', 'full'}
        % NumPy treats 'full' as a deprecated alias for 'reduced'; pyOMA
        % passes 'full' but gets the economy factorisation.
        [q, r] = qr(a.', 0);
    case 'complete'
        [q, r] = qr(a.');
    otherwise
        error('oma:util:lqDecomp:badMode', ...
            'mode must be ''reduced'', ''full'' or ''complete'', got ''%s''.', mode);
end

L = r.';
Q = q.';

if unique
    % Force a non-negative diagonal on L (a deterministic sign convention).
    d = diag(L);
    s = sign(d);
    s(s == 0) = 1;
    n = numel(s);
    L(:, 1:n) = L(:, 1:n) .* s.';
    Q(1:n, :) = Q(1:n, :) .* s;
end
end
