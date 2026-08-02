function p = defaultParams(opts)
%DEFAULTPARAMS Parameter struct for the streaming SSI identification.
%
%   P = oma.online.defaultParams() returns sensible defaults.
%   P = oma.online.defaultParams('order', 30, 'fMax', 20, ...) overrides them.
%
%   FIELDS
%     mLags           number of correlation lags. Half of it becomes the
%                     number of block rows/columns, so mLags must comfortably
%                     exceed 2 * (order / nChannels). Default 60.
%     order           model order (state dimension). Rule of thumb: 3-4x the
%                     number of modes you expect. Default 24.
%     refChannels     1-based reference channels. Default 1.
%     maxModes        fixed output width of the streaming blocks. Default 12.
%     fMin, fMax      accepted frequency band [Hz]. Default 0.1 .. Inf.
%     zetaMin,zetaMax accepted damping band [%]. Default 0.05 .. 15.
%     detrend         subtract channel means from each window. Default true.
%     integrateAccel  treat channels as accelerations and integrate the mode
%                     shapes twice to displacements. Default true.
%     windowSeconds   length of the streaming window [s]. Default 60.
%     updateSeconds   how often to re-identify [s]. Default 10.
%
%   CHOOSING windowSeconds
%   ----------------------
%   The window must contain enough cycles of the LOWEST mode for its
%   correlation function to be estimable -- 200-1000 cycles is the usual
%   guidance for a damping estimate to settle. At 1 Hz that is 200-1000 s.
%   Shorter windows track changes faster but give noisier damping; frequency
%   estimates converge much sooner than damping ones.
%
%   See also OMA.ONLINE.SSISTEP, OMA.ONLINE.TRACKMODES.

%   SPDX-License-Identifier: GPL-3.0-or-later

arguments
    opts.mLags          (1,1) double = 60
    opts.order          (1,1) double = 24
    opts.refChannels          double = 1
    opts.maxModes       (1,1) double = 12
    opts.fMin           (1,1) double = 0.1
    opts.fMax           (1,1) double = Inf
    opts.zetaMin        (1,1) double = 0.05
    opts.zetaMax        (1,1) double = 15
    opts.detrend        (1,1) logical = true
    opts.integrateAccel (1,1) logical = true
    opts.windowSeconds  (1,1) double = 60
    opts.updateSeconds  (1,1) double = 10
end

p = struct( ...
    'mLags',          opts.mLags, ...
    'order',          opts.order, ...
    'refChannels',    opts.refChannels(:), ...
    'maxModes',       opts.maxModes, ...
    'fMin',           opts.fMin, ...
    'fMax',           opts.fMax, ...
    'zetaMin',        opts.zetaMin, ...
    'zetaMax',        opts.zetaMax, ...
    'detrend',        opts.detrend, ...
    'integrateAccel', opts.integrateAccel, ...
    'windowSeconds',  opts.windowSeconds, ...
    'updateSeconds',  opts.updateSeconds);
end
