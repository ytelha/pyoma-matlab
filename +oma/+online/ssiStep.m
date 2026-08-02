function [f, zeta, phi, nModes, sv] = ssiStep(buffer, fs, p)
%SSISTEP One covariance-driven SSI identification on a single data window.
%
%   [F, ZETA, PHI, NMODES] = oma.online.ssiStep(BUFFER, FS, P) runs a complete
%   SSI-cov identification on BUFFER (nSamples x nChannels) and returns up to
%   P.maxModes physical modes.
%
%   This is the numerical kernel shared by the batch class OMA.BRSSICOVREF and
%   the streaming Simulink blocks. It is deliberately self-contained,
%   allocation-light and free of classes, so it can be compiled by MATLAB
%   Coder and dropped into a MATLAB Function block or generated C code.
%
%   P is a struct (see OMA.ONLINE.DEFAULTPARAMS) with fields
%     mLags       number of correlation lags                  (e.g. 60)
%     order       model order to truncate the SVD at          (e.g. 24)
%     refChannels 1-based reference channel indices           (e.g. [1 3])
%     maxModes    length of the fixed-size output vectors     (e.g. 12)
%     fMin, fMax  frequency band to accept [Hz]
%     zetaMin     minimum damping ratio [%]                   (e.g. 0.05)
%     zetaMax     maximum damping ratio [%]                   (e.g. 15)
%     detrend     subtract the channel means first (logical)
%
%   Outputs are ZERO-PADDED to P.maxModes so the block has a fixed signal
%   width; NMODES says how many entries are meaningful.
%     F      (maxModes x 1) frequencies [Hz], ascending
%     ZETA   (maxModes x 1) damping ratios [% of critical]
%     PHI    (nChannels x maxModes) complex mode shapes
%     NMODES scalar count of valid modes
%     SV     (order x 1) singular values of the Toeplitz matrix -- watch these
%            to judge whether the chosen model order is sensible
%
%   ROBUSTNESS
%   ----------
%   A streaming block must never throw. Every failure mode (window too short,
%   rank-deficient Toeplitz matrix, no physical poles) returns NMODES = 0
%   rather than erroring, so the simulation keeps running.
%
%   See also OMA.ONLINE.DEFAULTPARAMS, OMA.BRSSICOVREF, OMA.ONLINE.TRACKMODES.

%#codegen
%   SPDX-License-Identifier: GPL-3.0-or-later

[N, nCh] = size(buffer);

maxModes = p.maxModes;
f    = zeros(maxModes, 1);
zeta = zeros(maxModes, 1);
phi  = complex(zeros(nCh, maxModes));
sv   = zeros(p.order, 1);
nModes = 0;

mLags = p.mLags;
order = p.order;
refCh = p.refChannels(:);
nR = numel(refCh);

% ---- guards -------------------------------------------------------------
nbc = floor(mLags / 2);
nbr = nbc;
if nbc < 2 || N < mLags + 10
    return
end
if order > min(nCh * (nbr + 1), nR * nbc)
    order = min(nCh * (nbr + 1), nR * nbc);
end
if order < 2
    return
end

% ---- detrend ------------------------------------------------------------
y = buffer;
if p.detrend
    y = y - repmat(mean(y, 1), N, 1);
end

% ---- unbiased correlation functions (Blackman-Tukey) --------------------
R = zeros(nCh, nR, mLags);
for lag = 0:mLags-1
    ya = y(1+lag:N, :);
    yr = y(1:N-lag, refCh);
    R(:, :, lag+1) = (ya.' * yr) / (N - lag);
end

% ---- block-Toeplitz matrix ----------------------------------------------
T = zeros(nCh * (nbr + 1), nR * nbc);
for ii = 0:nbc-1
    tau = nbc - ii;
    T(1:nCh, ii*nR + (1:nR)) = R(:, :, tau);
end
for i = 1:nbr
    prevRow = (i-1) * nCh;
    T(i*nCh + (1:nCh), nR+1 : nR*nbc) = T(prevRow + (1:nCh), 1 : nR*(nbc-1));
    T(i*nCh + (1:nCh), 1:nR) = R(:, :, nbc + i);
end

if any(~isfinite(T(:)))
    return
end

% ---- SVD and state matrices ---------------------------------------------
[U, S, ~] = svd(T, 'econ');
sVals = diag(S);
nS = min(numel(sVals), p.order);
sv(1:nS) = sVals(1:nS);

if numel(sVals) < order || sVals(order) <= 0
    return
end

S2 = sqrt(sVals(1:order));
O = U(:, 1:order) .* repmat(S2.', size(U, 1), 1);

OnUp   = O(1 : nCh*nbr,        1:order);
OnDown = O(nCh+1 : nCh*(nbr+1), 1:order);

A = pinv(OnUp) * OnDown;
C = O(1:nCh, 1:order);

if any(~isfinite(A(:)))
    return
end

% ---- eigendecomposition and pole selection ------------------------------
[V, Lam] = eig(A);
mu = diag(Lam);
Phi = C * V;

fTmp    = zeros(order, 1);
zTmp    = zeros(order, 1);
phiTmp  = complex(zeros(nCh, order));
cnt = 0;

for i = 1:order
    lam = mu(i);

    % reject real (overdamped) and unstable poles
    if abs(imag(lam)) < 1e-10;  continue; end
    if abs(lam) > 1;            continue; end
    if imag(lam) < 0;           continue; end   % keep one of each conj. pair

    a = abs(atan2(imag(lam), real(lam)));
    b = log(abs(lam));
    denom = sqrt(a^2 + b^2);
    if denom <= 0; continue; end

    fi = denom * fs / (2*pi);
    zi = 100 * abs(b) / denom;

    if fi < p.fMin || fi > p.fMax;        continue; end
    if zi < p.zetaMin || zi > p.zetaMax;  continue; end

    shape = Phi(:, i);
    % accelerations -> displacements, then normalise
    omega = 2*pi*fi;
    if p.integrateAccel && omega > 0
        shape = shape * (-1 / omega^2);
    end
    [~, kmax] = max(abs(shape));
    if abs(shape(kmax)) == 0; continue; end
    shape = shape / shape(kmax);

    cnt = cnt + 1;
    fTmp(cnt)      = fi;
    zTmp(cnt)      = zi;
    phiTmp(:, cnt) = shape;
end

if cnt == 0
    return
end

[fSorted, srt] = sort(fTmp(1:cnt));
nModes = min(cnt, maxModes);

f(1:nModes)    = fSorted(1:nModes);
zTmpS          = zTmp(srt);
zeta(1:nModes) = zTmpS(1:nModes);
phiS           = phiTmp(:, srt);
phi(:, 1:nModes) = phiS(:, 1:nModes);
end
