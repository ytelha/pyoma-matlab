function [f, Pxy] = crossPSD(x, y, fs, win, nfft, noverlap, detrendMode)
%CROSSPSD One-sided cross power spectral density (Welch), scipy-compatible.
%
%   [F, PXY] = oma.util.crossPSD(X, Y, FS, WIN, NFFT) computes the one-sided
%   cross-spectral density of the real signals X and Y using Welch's method,
%   reproducing SCIPY.SIGNAL.CSD(x, y, fs, window=win, nperseg=numel(win),
%   nfft=NFFT, noverlap=NOVERLAP, scaling='density', return_onesided=True).
%
%   [F, PXY] = oma.util.crossPSD(X, Y, FS, WIN, NFFT, NOVERLAP, DETRENDMODE)
%       WIN         window vector; its length sets the segment length
%       NFFT        FFT length (>= numel(WIN)); segments are zero-padded
%       NOVERLAP    samples of overlap between segments (default 0)
%       DETRENDMODE 'constant' (default, subtract segment mean) | 'none'
%
%   IMPORTANT sign convention: this returns Pxy = mean( conj(FFT(x)) .* FFT(y) ),
%   which is SciPy's convention and the CONJUGATE of MATLAB's built-in CPSD.
%   pyOMA relies on the SciPy convention, so the ported code must too. Using
%   CPSD here instead would flip the sign of every cross-spectrum phase and
%   mirror the identified mode shapes.
%
%   Requires no toolbox -- implemented directly with FFT.
%
%   See also OMA.PREPROCESSSIGNALS/psdWelch.

%   SPDX-License-Identifier: GPL-3.0-or-later

if nargin < 6 || isempty(noverlap);    noverlap = 0;            end
if nargin < 7 || isempty(detrendMode); detrendMode = 'constant'; end

x   = x(:);
y   = y(:);
win = win(:);

nperseg = numel(win);
if nargin < 5 || isempty(nfft); nfft = nperseg; end
if nfft < nperseg
    error('oma:util:crossPSD:badNfft', 'nfft (%d) must be >= nperseg (%d).', nfft, nperseg);
end

N = numel(x);
if numel(y) ~= N
    error('oma:util:crossPSD:lenMismatch', 'x and y must be the same length.');
end
if N < nperseg
    error('oma:util:crossPSD:tooShort', ...
        'Signal length (%d) is shorter than the segment length (%d).', N, nperseg);
end

step  = nperseg - noverlap;
starts = 1:step:(N - nperseg + 1);
nSeg  = numel(starts);

nFreq = floor(nfft / 2) + 1;
acc   = zeros(nFreq, 1);

% scaling='density': 1 / (fs * sum(win.^2))
scale = 1 / (fs * sum(win.^2));

for s = 1:nSeg
    idx = starts(s):(starts(s) + nperseg - 1);
    xs = x(idx);
    ys = y(idx);

    if strcmpi(detrendMode, 'constant')
        xs = xs - mean(xs);
        ys = ys - mean(ys);
    end

    X = fft(xs .* win, nfft);
    Y = fft(ys .* win, nfft);

    acc = acc + conj(X(1:nFreq)) .* Y(1:nFreq);
end

Pxy = (acc / nSeg) * scale;

% one-sided: double everything except DC and (for even nfft) Nyquist
if mod(nfft, 2) == 0
    Pxy(2:end-1) = 2 * Pxy(2:end-1);
else
    Pxy(2:end) = 2 * Pxy(2:end);
end

f = (0:nFreq-1).' * (fs / nfft);
end
