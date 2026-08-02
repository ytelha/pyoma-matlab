function x = irfft(X, n)
%IRFFT Inverse real FFT -- equivalent of NUMPY.FFT.IRFFT.
%
%   X = oma.util.irfft(SPEC) takes a one-sided spectrum SPEC of length M and
%   returns the real signal of length N = 2*(M-1).
%
%   X = oma.util.irfft(SPEC, N) forces the output length N; SPEC is truncated
%   or zero-padded to floor(N/2)+1 bins first.
%
%   The Hermitian half-spectrum is mirrored (with conjugation) before the
%   inverse transform, so the result is real by construction. Any imaginary
%   residual is discarded, as NumPy does.
%
%   See also FFT, IFFT, OMA.UTIL.CROSSPSD.

%   SPDX-License-Identifier: GPL-3.0-or-later

X = X(:);
m = numel(X);

if nargin < 2 || isempty(n)
    n = 2 * (m - 1);
end

nF = floor(n/2) + 1;
if m < nF
    X(end+1:nF) = 0;
elseif m > nF
    X = X(1:nF);
end

if mod(n, 2) == 0
    % even: mirror bins 2..nF-1
    full = [X; conj(X(nF-1:-1:2))];
else
    % odd: mirror bins 2..nF
    full = [X; conj(X(nF:-1:2))];
end

x = real(ifft(full, n));
end
