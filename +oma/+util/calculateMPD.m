function [MPD, MP] = calculateMPD(v, weighted, regressionType)
%CALCULATEMPD Mean Phase Deviation and Mean Phase of complex mode shapes.
%
%   [MPD, MP] = oma.util.calculateMPD(V) returns, for each column of V, the
%   mean phase MP (degrees) of the best-fit line through the mode shape
%   components in the complex plane, and the mean phase deviation MPD
%   (degrees) about that line.
%
%   [MPD, MP] = oma.util.calculateMPD(V, WEIGHTED, REGRESSIONTYPE)
%       WEIGHTED        logical, default TRUE. Weight each channel's phase
%                       contribution by its modal amplitude |v_i|.
%       REGRESSIONTYPE  'usv' (default) | 'ortho' | 'arithm'
%                       'usv'    - SVD-based total least squares (pyOMA default)
%                       'ortho'  - closed-form orthogonal regression through
%                                  the origin
%                       'arithm' - arithmetic mean of the wrapped phases
%
%   MPD near 0 deg indicates a monophase (real) mode. It is used as an
%   absolute stabilization criterion (mpdMax).
%
%   Port of pyOMA.core.Helpers.calculateMPD.
%
%   See also OMA.UTIL.CALCULATEMPC, OMA.UTIL.CALCULATEMAC.

%   SPDX-License-Identifier: GPL-3.0-or-later

if nargin < 2 || isempty(weighted);       weighted = true;        end
if nargin < 3 || isempty(regressionType); regressionType = 'usv'; end

if isvector(v); v = v(:); end

switch lower(regressionType)
    case 'ortho'
        [MPD, MP] = mpdOrtho(v, weighted);
    case 'arithm'
        [MPD, MP] = mpdArithm(v, weighted);
    case 'usv'
        [MPD, MP] = mpdUsv(v, weighted);
    otherwise
        error('oma:util:calculateMPD:badType', ...
            'regressionType must be ''usv'', ''ortho'' or ''arithm'', got ''%s''.', ...
            regressionType);
end

% Common post-processing: the regression line has no orientation, so a mean
% phase of -70 deg and +110 deg describe the same line. Wrapping MP into
% [0, 180] makes the value unique. MPD is a dispersion and cannot be negative.
% (Downstream, StabilCalc folds MP back into [-90, 90] before differencing
% consecutive orders, which only works if MP starts in [0, 180].)
MP(MP < 0) = MP(MP < 0) + 180;
MPD(MPD < 0) = -MPD(MPD < 0);
end

% ---------------------------------------------------------------------------
function [MPD, MP] = mpdOrtho(v, weighted)
% Orthogonal regression through the origin (closed form).
re = real(v);
im = imag(v);

ssxy = sum(re .* im, 1);
ssxx = sum(re .* re, 1);
ssyy = sum(im .* im, 1);

MP = atan2(2 * ssxy, ssxx - ssyy) / 2;      % radians, 1 x nModes

% rotate the complex plane by -MP so the regression line is the real axis
vr = v .* exp(-1i * MP);
phase = rad2deg(angle(vr));

% fold into the 1st/4th quadrant
phase(phase >  90) = phase(phase >  90) - 180;
phase(phase < -90) = phase(phase < -90) + 180;

if ~weighted
    MPD = std(phase, 0, 1);
else
    w = abs(vr);
    mu = mean(phase, 1);
    MPD = sqrt(sum(w .* (phase - mu).^2, 1) ./ sum(w, 1));
end

MP = rad2deg(MP);
end

% ---------------------------------------------------------------------------
function [MPD, MP] = mpdArithm(v, weighted)
% Arithmetic-mean regression on phases wrapped into [0, 180).
phase = rad2deg(angle(v));
phase(phase < 0) = phase(phase < 0) + 180;

if ~weighted
    MP  = mean(phase, 1);
    MPD = std(phase, 0, 1);
else
    w  = abs(v);
    MP = sum(w .* phase, 1) ./ sum(w, 1);
    MPD = sqrt(sum(w .* (phase - MP).^2, 1) ./ sum(w, 1));
end
end

% ---------------------------------------------------------------------------
function [MPD, MP] = mpdUsv(v, weighted)
% SVD-based total-least-squares regression (pyOMA default).
nModes = size(v, 2);
MP  = zeros(1, nModes);
MPD = zeros(1, nModes);

for k = 1:nModes
    vk = v(:, k);
    % 2-column matrix of [Re, Im] of the mode shape
    A = [real(vk), imag(vk)];

    [~, ~, V] = svd(A, 'econ');     % A = U*S*V',  numpy returns V_T = V'
    VT = V.';                       % 2 x 2, VT(i,j) == numpy V_T[i-1, j-1]

    % distance of each point to the fitted line, expressed as an angle
    absvk = abs(vk);
    argIn = abs(VT(2,2) * real(vk) - VT(2,1) * imag(vk)) ./ ...
            (sqrt(VT(1,2)^2 + VT(2,2)^2) * absvk);
    argIn = min(max(argIn, -1), 1);         % guard against |arg| slightly > 1
    ang = acos(argIn);
    ang(~isfinite(ang)) = 0;                % zero-amplitude channels

    if weighted
        w = absvk;
    else
        w = ones(size(absvk));
    end

    MPD(k) = rad2deg(sum(w .* ang) / sum(w));
    MP(k)  = rad2deg(atan(-VT(2,1) / VT(2,2)));   % in [-90, 90]
end
end
