classdef PreProcessSignals < handle
%PREPROCESSSIGNALS Container and pre-processing engine for measured signals.
%
%   PREP = oma.PreProcessSignals(SIGNALS, FS) wraps a measurement record.
%   SIGNALS is (nTimeSteps x nChannels) and FS the sampling rate in Hz.
%
%   PREP = oma.PreProcessSignals(SIGNALS, FS, Name, Value, ...) accepts:
%     'refChannels'    1-based indices of the reference (projection) channels.
%                      Default: all channels.
%     'accelChannels'  1-based indices of acceleration channels.
%     'veloChannels'   1-based indices of velocity channels.
%     'dispChannels'   1-based indices of displacement channels.
%                      If none of the three is given, all channels are assumed
%                      to be accelerations (pyOMA's default).
%     'setupName'      char, free text label for this measurement setup.
%     'channelHeaders' cellstr of channel names.
%     'chanDofs'       (nCh x 4) [channel, node, azimuth_deg, elevation_deg]
%                      mapping used for 3-D mode shape plotting.
%     'startTime'      datetime of the first sample.
%
%   Typical workflow
%   ----------------
%       prep = oma.PreProcessSignals(y, 128, 'refChannels', [1 3]);
%       prep.correctOffset();
%       prep.decimateSignals(4);              % 128 Hz -> 32 Hz
%       prep.filterSignals('lowpass', 12);
%       R = prep.correlation(200);            % (n_l x n_r x 200) tensor
%       S = prep.psd(1024);                   % (n_l x n_r x 513) tensor
%
%   Spectral estimates are cached: calling CORRELATION twice with the same
%   arguments recomputes nothing. Any operation that modifies the signals
%   (filtering, decimation, offset correction, noise) clears the cache.
%
%   Port of pyOMA.core.PreProcessingTools.PreProcessSignals.
%
%   See also OMA.BRSSICOVREF, OMA.SSIDATAMC, OMA.PLSCF, OMA.SIGNALPLOT.

%   SPDX-License-Identifier: GPL-3.0-or-later
%   Copyright (C) 2015-2025  Simon Marwitz, Volkmar Zabel et al. (original Python)

    properties
        signals          double = []      % (nTimeSteps x nChannels)
        samplingRate     (1,1) double = 1 % [Hz]
        setupName        char   = ''
        channelHeaders   cell   = {}
        chanDofs         double = []      % [channel, node, az, elev]
        startTime                = []
        F                double = []      % optional input/excitation signals
    end

    properties (SetAccess = protected)
        refChannels    double = []        % 1-based
        accelChannels  double = []        % 1-based
        veloChannels   double = []        % 1-based
        dispChannels   double = []        % 1-based
    end

    % ---- cached spectral estimates ---------------------------------------
    properties (SetAccess = protected)
        corrMatrixBT    double = []   % (n_l x n_r x mLags)   mean over segments
        corrMatricesBT  double = []   % (nSeg x n_l x n_r x mLags)
        varCorrBT       double = []
        mLagsBT         double = []
        nSegmentsBT     double = []

        psdMatrixWL     double = []   % (n_l x n_r x nLines/2+1)
        psdMatricesWL   double = []
        varPsdWL        double = []
        nLinesWL        double = []
        nSegmentsWL     double = []

        corrMatrixWL    double = []
        corrMatricesWL  double = []
        varCorrWL       double = []
        mLagsWL         double = []

        psdMatrixBT     double = []
        nLinesBT        double = []

        sValsPsd        double = []
        lastMethod      char   = ''   % 'welch' | 'blackman-tukey'
    end

    properties (Access = private)
        undoStack cell = {}
    end

    properties (Dependent, SetAccess = private)
        numAnalisedChannels
        numRefChannels
        totalTimeSteps
        dt
        duration
        t
        nLines
        mLags
        nSegments
        corrMatrix
        psdMatrix
        freqs
        lags
        signalPower
        signalRms
    end

    methods
        % =================================================================
        function obj = PreProcessSignals(signals, samplingRate, opts)
            arguments
                signals double
                samplingRate (1,1) double {mustBePositive}
                opts.refChannels    double = []
                opts.accelChannels  double = []
                opts.veloChannels   double = []
                opts.dispChannels   double = []
                opts.setupName      char   = ''
                opts.channelHeaders cell   = {}
                opts.chanDofs       double = []
                opts.startTime             = []
                opts.F              double = []
            end

            if ndims(signals) ~= 2 %#ok<ISMAT>
                error('oma:PreProcessSignals:badShape', ...
                    'signals must be a 2-D array (nTimeSteps x nChannels).');
            end
            if size(signals, 1) < size(signals, 2)
                warning('oma:PreProcessSignals:shapeSuspicious', ...
                    ['signals has more columns (%d) than rows (%d). ', ...
                     'Expected (nTimeSteps x nChannels) -- did you transpose?'], ...
                    size(signals, 2), size(signals, 1));
            end
            if any(~isfinite(signals(:)))
                error('oma:PreProcessSignals:nonFinite', ...
                    'signals contains NaN or Inf values.');
            end

            obj.signals      = signals;
            obj.samplingRate = samplingRate;
            obj.setupName    = opts.setupName;
            obj.chanDofs     = opts.chanDofs;
            obj.startTime    = opts.startTime;
            obj.F            = opts.F;

            nCh = size(signals, 2);

            % --- reference channels ---
            if isempty(opts.refChannels)
                obj.refChannels = (1:nCh).';
            else
                obj.refChannels = sort(opts.refChannels(:));
            end
            obj.validateChannels(obj.refChannels, 'refChannels');

            % --- measured quantities ---
            if isempty(opts.accelChannels) && isempty(opts.veloChannels) && isempty(opts.dispChannels)
                % pyOMA default: everything is an accelerometer
                obj.accelChannels = (1:nCh).';
                obj.veloChannels  = zeros(0,1);
                obj.dispChannels  = zeros(0,1);
            else
                obj.accelChannels = sort(opts.accelChannels(:));
                obj.veloChannels  = sort(opts.veloChannels(:));
                obj.dispChannels  = sort(opts.dispChannels(:));
                obj.validateChannels(obj.accelChannels, 'accelChannels');
                obj.validateChannels(obj.veloChannels,  'veloChannels');
                obj.validateChannels(obj.dispChannels,  'dispChannels');

                allQ = [obj.accelChannels; obj.veloChannels; obj.dispChannels];
                if numel(unique(allQ)) ~= numel(allQ)
                    error('oma:PreProcessSignals:quantityOverlap', ...
                        'A channel was assigned to more than one measured quantity.');
                end
                undef = setdiff((1:nCh).', allQ);
                if ~isempty(undef)
                    warning('oma:PreProcessSignals:undefinedQuantity', ...
                        'Channels [%s] have no measured quantity assigned; treated as displacements.', ...
                        num2str(undef.'));
                    obj.dispChannels = sort([obj.dispChannels; undef]);
                end
            end

            % --- headers ---
            if isempty(opts.channelHeaders)
                obj.channelHeaders = arrayfun(@(k) sprintf('Channel %d', k), ...
                    1:nCh, 'UniformOutput', false);
            else
                if numel(opts.channelHeaders) ~= nCh
                    error('oma:PreProcessSignals:headerCount', ...
                        'channelHeaders has %d entries but there are %d channels.', ...
                        numel(opts.channelHeaders), nCh);
                end
                obj.channelHeaders = opts.channelHeaders(:).';
            end
        end

        % ============ dependent properties ================================
        function v = get.numAnalisedChannels(obj); v = size(obj.signals, 2);    end
        function v = get.numRefChannels(obj);      v = numel(obj.refChannels);   end
        function v = get.totalTimeSteps(obj);      v = size(obj.signals, 1);     end
        function v = get.dt(obj);                  v = 1 / obj.samplingRate;     end
        function v = get.duration(obj);            v = obj.totalTimeSteps * obj.dt; end
        function v = get.t(obj)
            v = (0:obj.totalTimeSteps-1).' * obj.dt;
        end
        function v = get.signalPower(obj); v = mean(obj.signals.^2, 1); end
        function v = get.signalRms(obj);   v = sqrt(obj.signalPower);   end

        function v = get.nLines(obj)
            if ~isempty(obj.nLinesWL);    v = obj.nLinesWL;
            elseif ~isempty(obj.nLinesBT); v = obj.nLinesBT;
            elseif ~isempty(obj.mLagsBT);  v = (obj.mLagsBT - 1) * 2;
            else,                          v = [];
            end
        end

        function v = get.mLags(obj)
            switch obj.lastMethod
                case 'welch',          v = obj.mLagsWL;
                case 'blackman-tukey', v = obj.mLagsBT;
                otherwise
                    v = obj.mLagsBT;
                    if isempty(v); v = obj.mLagsWL; end
            end
        end

        function v = get.nSegments(obj)
            switch obj.lastMethod
                case 'welch',          v = obj.nSegmentsWL;
                case 'blackman-tukey', v = obj.nSegmentsBT;
                otherwise,             v = [];
            end
        end

        function v = get.corrMatrix(obj)
            switch obj.lastMethod
                case 'welch',          v = obj.corrMatrixWL;
                case 'blackman-tukey', v = obj.corrMatrixBT;
                otherwise
                    v = obj.corrMatrixBT;
                    if isempty(v); v = obj.corrMatrixWL; end
            end
        end

        function v = get.psdMatrix(obj)
            switch obj.lastMethod
                case 'welch',          v = obj.psdMatrixWL;
                case 'blackman-tukey', v = obj.psdMatrixBT;
                otherwise
                    v = obj.psdMatrixWL;
                    if isempty(v); v = obj.psdMatrixBT; end
            end
        end

        function v = get.freqs(obj)
            n = obj.nLines;
            if isempty(n); v = []; return; end
            v = (0:floor(n/2)).' * (obj.samplingRate / n);
        end

        function v = get.lags(obj)
            m = obj.mLags;
            if isempty(m); v = []; return; end
            v = (0:m-1).' * obj.dt;
        end

        % ============ signal conditioning =================================
        function correctOffset(obj)
            %CORRECTOFFSET Subtract the mean of every channel (remove DC).
            obj.saveUndoSnapshot();
            obj.signals = obj.signals - mean(obj.signals, 1);
            obj.clearSpectralValues();
        end

        function preconditionSignals(obj, method)
            %PRECONDITIONSIGNALS Centre and scale each channel.
            %   method = 'iqr' (default, robust) or 'range' or 'std'.
            if nargin < 2 || isempty(method); method = 'iqr'; end
            obj.saveUndoSnapshot();
            y = obj.signals;
            y = y - mean(y, 1);
            switch lower(method)
                case 'iqr'
                    s = zeros(1, size(y, 2));
                    for c = 1:size(y, 2)
                        s(c) = oma.util.percentile(y(:, c), 75) ...
                             - oma.util.percentile(y(:, c), 25);
                    end
                case 'range'
                    s = max(y, [], 1) - min(y, [], 1);
                case 'std'
                    s = std(y, 0, 1);
                otherwise
                    error('oma:PreProcessSignals:badPrecondition', ...
                        'method must be ''iqr'', ''range'' or ''std''.');
            end
            s(s == 0) = 1;
            obj.signals = y ./ s;
            obj.clearSpectralValues();
        end

        function addNoise(obj, amplitude, snr)
            %ADDNOISE Add white Gaussian noise, by absolute amplitude or SNR [dB].
            if nargin < 2; amplitude = 0; end
            if nargin < 3; snr = 0;       end
            if amplitude == 0 && snr == 0
                warning('oma:PreProcessSignals:noNoise', 'Amplitude and SNR are both zero.');
                return
            end
            obj.saveUndoSnapshot();
            if snr ~= 0
                amplitude = obj.signalRms / snr;   % per-channel
            end
            obj.signals = obj.signals + amplitude .* randn(size(obj.signals));
            obj.clearSpectralValues();
        end

        function out = filterSignals(obj, opts)
            %FILTERSIGNALS Zero-phase IIR/FIR filtering of the signals.
            %
            %   PREP.filterSignals('lowpass', FC) applies a lowpass at FC Hz.
            %   PREP.filterSignals('highpass', FC) applies a highpass.
            %   PREP.filterSignals('lowpass', F2, 'highpass', F1) -> bandpass.
            %
            %   Name-value options:
            %     'order'     filter order (default 8 for IIR, 21 for FIR)
            %     'ftype'     'cheby1' (default) | 'butter' | 'cheby2' |
            %                 'ellip' | 'brickwall' (FIR)
            %     'RpRs'      [Rp Rs] ripple/attenuation in dB (default [0.1 60])
            %     'overwrite' true (default) writes back into obj.signals,
            %                 false only returns the filtered array
            %
            %   Uses zero-phase FILTFILT (forward-backward), so no phase
            %   distortion is introduced and modal damping is not biased.
            %   Requires the Signal Processing Toolbox for the IIR designs.
            arguments
                obj
                opts.lowpass   double = []
                opts.highpass  double = []
                opts.order     double = []
                opts.ftype     char   = 'cheby1'
                opts.RpRs      double = [0.1 60]
                opts.overwrite (1,1) logical = true
            end

            if isempty(ver('signal'))
                error('oma:PreProcessSignals:noSignalToolbox', ...
                    ['filterSignals requires the Signal Processing Toolbox ', ...
                     '(butter/cheby1/filtfilt). Everything else in this toolbox -- ', ...
                     'correlation and PSD estimation, all identification methods, ', ...
                     'the stabilization diagram -- runs on bare MATLAB.']);
            end

            nyq = obj.samplingRate / 2;
            [btype, wn] = obj.resolveBtypeFreqs(opts.lowpass, opts.highpass, nyq);

            isFir = strcmpi(opts.ftype, 'brickwall');
            order = opts.order;
            if isempty(order)
                if isFir; order = 21; else; order = 8; end
            end

            if isFir
                b = fir1(order, wn, btype);
                a = 1;
            else
                switch lower(opts.ftype)
                    case 'butter'
                        [b, a] = butter(order, wn, btype);
                    case 'cheby1'
                        [b, a] = cheby1(order, opts.RpRs(1), wn, btype);
                    case 'cheby2'
                        [b, a] = cheby2(order, opts.RpRs(2), wn, btype);
                    case 'ellip'
                        [b, a] = ellip(order, opts.RpRs(1), opts.RpRs(2), wn, btype);
                    otherwise
                        error('oma:PreProcessSignals:badFtype', ...
                            'Unknown ftype ''%s''.', opts.ftype);
                end
            end

            filtered = filtfilt(b, a, obj.signals);

            if opts.overwrite
                obj.saveUndoSnapshot();
                obj.signals = filtered;
                obj.clearSpectralValues();
            end
            if nargout > 0; out = filtered; end
        end

        function decimateSignals(obj, decimateFactor, opts)
            %DECIMATESIGNALS Anti-alias filter then downsample by an integer factor.
            %
            %   PREP.decimateSignals(4) lowpass-filters at fs/(4*2.5) and keeps
            %   every 4th sample, dividing the sampling rate by 4.
            %
            %   Name-value options:
            %     'nyqRat'     corner = fs/(factor*nyqRat), default 2.5, must be >= 2
            %     'highpass'   optional simultaneous highpass corner [Hz]
            %     'order'      anti-alias filter order (default 8)
            %     'filterType' default 'cheby1'
            %
            %   For large total factors call this repeatedly with moderate
            %   factors (two passes of 3 beats one pass of 9) -- steep filters
            %   at very low relative corner frequencies are ill-conditioned.
            arguments
                obj
                decimateFactor (1,1) double {mustBeInteger, mustBePositive}
                opts.nyqRat     (1,1) double = 2.5
                opts.highpass   double = []
                opts.order      double = []
                opts.filterType char   = 'cheby1'
            end

            if opts.nyqRat < 2
                error('oma:PreProcessSignals:badNyqRat', 'nyqRat must be >= 2, got %g.', opts.nyqRat);
            end
            if decimateFactor == 1; return; end

            obj.saveUndoSnapshot();

            order = opts.order;
            if isempty(order)
                if strcmpi(opts.filterType, 'brickwall')
                    order = 21 * decimateFactor - 1;
                else
                    order = 8;
                end
            end

            nyqNew = obj.samplingRate / decimateFactor;
            filtered = obj.filterSignals('lowpass', nyqNew / opts.nyqRat, ...
                'highpass', opts.highpass, 'overwrite', false, ...
                'order', order, 'ftype', opts.filterType);

            obj.signals      = filtered(1:decimateFactor:end, :);
            obj.samplingRate = obj.samplingRate / decimateFactor;
            if ~isempty(obj.F)
                obj.F = obj.F(1:decimateFactor:end, :);
            end
            obj.clearSpectralValues();
        end

        function tf = undoAvailable(obj); tf = ~isempty(obj.undoStack); end

        function undo(obj)
            %UNDO Restore the signals from before the last modifying operation.
            if isempty(obj.undoStack)
                warning('oma:PreProcessSignals:noUndo', 'Nothing to undo.');
                return
            end
            snap = obj.undoStack{end};
            obj.undoStack(end) = [];
            obj.signals      = snap.signals;
            obj.samplingRate = snap.samplingRate;
            obj.F            = snap.F;
            obj.clearSpectralValues();
        end

        % ============ spectral estimation =================================
        function corrMatrix = corrBlackmanTukey(obj, mLags, opts)
            %CORRBLACKMANTUKEY Unbiased direct estimate of the correlation functions.
            %
            %   R = PREP.corrBlackmanTukey(MLAGS) returns an
            %   (nChannels x nRefChannels x MLAGS) tensor where
            %
            %       R(i,j,tau+1) = 1/(N-tau) * sum_k y_i(k+tau) * y_j(k)
            %
            %   i.e. the standard unbiased estimator with the implicit
            %   rectangular window reverted. Lag index 1 is the zero lag.
            %
            %   R = PREP.corrBlackmanTukey(MLAGS, 'nSegments', NB) splits the
            %   record into NB non-overlapping blocks, estimates the
            %   correlations in each and returns their mean; the per-block
            %   estimates are kept in PREP.corrMatricesBT and their variance in
            %   PREP.varCorrBT (used for cross-validation and UQ).
            %
            %   'refsOnly' false uses every channel as a reference.
            %
            %   This is the recommended estimator for SSI-cov and pLSCF: unlike
            %   Welch it introduces no window-induced artificial damping.
            arguments
                obj
                mLags (1,1) double {mustBeInteger, mustBePositive}
                opts.nSegments double = []
                opts.refsOnly (1,1) logical = true
                opts.verbose  (1,1) logical = true
            end

            N = obj.totalTimeSteps;
            [mLags, nSeg, nBlock] = obj.resolveCorrBTParams(mLags, opts.nSegments, N);

            % ---- cache hit? ----
            if obj.corrBTCacheValid(mLags, nSeg, opts.refsOnly)
                obj.lastMethod = 'blackman-tukey';
                corrMatrix = obj.corrMatrixBT(:, :, 1:mLags);
                return
            end

            if opts.refsOnly
                refCh = obj.refChannels;
            else
                refCh = (1:obj.numAnalisedChannels).';
            end
            nL = obj.numAnalisedChannels;
            nR = numel(refCh);

            y = obj.signals;
            corrMatrices = zeros(nSeg, nL, nR, mLags);

            pb = oma.util.progressBar(nSeg * mLags, ...
                sprintf('Correlations (BT, %d lags, %d segments)', mLags, nSeg), opts.verbose);
            for b = 1:nSeg
                blk = y((b-1)*nBlock + 1 : b*nBlock, :);
                for lag = 0:mLags-1
                    pb.step();
                    yr = blk(1:nBlock-lag, refCh);      % (nBlock-lag) x nR
                    ya = blk(1+lag:nBlock, :);          % (nBlock-lag) x nL
                    corrMatrices(b, :, :, lag+1) = (ya.' * yr) / (nBlock - lag);
                end
            end
            pb.done();

            corrMatrix = reshape(mean(corrMatrices, 1), [nL, nR, mLags]);

            obj.corrMatrixBT   = corrMatrix;
            obj.corrMatricesBT = corrMatrices;
            if nSeg > 1
                obj.varCorrBT = reshape(var(corrMatrices, 1, 1), [nL, nR, mLags]);
            else
                obj.varCorrBT = zeros(nL, nR, mLags);
            end
            obj.mLagsBT     = mLags;
            obj.nSegmentsBT = nSeg;
            obj.psdMatrixBT = [];
            obj.sValsPsd    = [];
            obj.lastMethod  = 'blackman-tukey';
        end

        function psdMatrix = psdWelch(obj, nLines, opts)
            %PSDWELCH Cross power spectral density matrix by Welch's method.
            %
            %   S = PREP.psdWelch(NLINES) returns an
            %   (nChannels x nRefChannels x NLINES/2+1) complex tensor of
            %   one-sided cross spectra.
            %
            %   S = PREP.psdWelch(NLINES, 'nSegments', NB, 'window', 'hamming')
            %   controls the segmentation and taper. Segments do not overlap.
            %
            %   Scaling follows pyOMA exactly: SciPy's 'density' scaling is
            %   reverted (multiplied by fs), the one-sided doubling and the
            %   zero-padding are compensated, and the result is multiplied by
            %   NLINES so short segments do not lose energy. The outcome is a
            %   spectrum whose inverse FFT gives correlation values on the same
            %   scale as CORRBLACKMANTUKEY.
            arguments
                obj
                nLines double = []
                opts.nSegments double = []
                opts.refsOnly (1,1) logical = true
                opts.window   char   = 'hamming'
                opts.verbose  (1,1) logical = true
            end

            N = obj.totalTimeSteps;
            [nLines, nSeg, nSegment, nSegEff] = obj.resolvePsdWelchParams(nLines, opts.nSegments, N);

            if obj.psdWLCacheValid(nLines, nSeg, opts.refsOnly)
                obj.lastMethod = 'welch';
                psdMatrix = obj.psdMatrixWL;
                return
            end

            fs = obj.samplingRate;
            if opts.refsOnly
                refCh = obj.refChannels;
            else
                refCh = (1:obj.numAnalisedChannels).';
            end
            nL = obj.numAnalisedChannels;
            nR = numel(refCh);
            nF = floor(nLines/2) + 1;

            win = obj.getWindow(opts.window, nSegment);
            y   = obj.signals;

            psdMatrices = zeros(nSegEff, nL, nR, nF);
            pb = oma.util.progressBar(nSegEff * nL * nR, ...
                sprintf('PSD (Welch, %d lines, %d segments)', nLines, nSegEff), opts.verbose);

            for s = 1:nSegEff
                blk = y((s-1)*nSegment + 1 : s*nSegment, :);
                for i = 1:nL
                    for j = 1:nR
                        pb.step();
                        [~, Pxy] = oma.util.crossPSD(blk(:, i), blk(:, refCh(j)), ...
                            fs, win, nLines, 0, 'constant');
                        if i == refCh(j)
                            Pxy = real(Pxy);   % auto-spectrum must be real
                        end
                        % --- pyOMA scaling chain (see doc comment) ---
                        Pxy = Pxy * nSegEff;   % undo averaging over segments
                        Pxy = Pxy * fs;        % undo 1/Hz of scaling='density'
                        Pxy = Pxy / 2;         % undo one-sided doubling
                        Pxy = Pxy / 2;         % undo zero-padding
                        Pxy = Pxy * nLines;    % undo energy loss of short segments
                        psdMatrices(s, i, j, :) = Pxy;
                    end
                end
            end
            pb.done();

            psdMatrix = reshape(mean(psdMatrices, 1), [nL, nR, nF]);

            obj.psdMatrixWL   = psdMatrix;
            obj.psdMatricesWL = psdMatrices;
            if nSegEff > 1
                obj.varPsdWL = reshape(var(psdMatrices, 1, 1), [nL, nR, nF]);
            else
                obj.varPsdWL = zeros(nL, nR, nF);
            end
            obj.nLinesWL    = nLines;
            obj.nSegmentsWL = nSeg;
            obj.sValsPsd    = [];
            obj.lastMethod  = 'welch';
        end

        function corrMatrix = corrWelch(obj, mLags, opts)
            %CORRWELCH Correlation functions from the inverse FFT of Welch PSDs.
            %
            %   R = PREP.corrWelch(MLAGS) estimates the PSD by Welch's method
            %   (see PSDWELCH) and inverse-transforms it to correlations,
            %   truncated to MLAGS lags.
            %
            %   NOT recommended for SSI/pLSCF: the segment taper introduces
            %   artificial damping that cannot be corrected afterwards. Use
            %   CORRBLACKMANTUKEY instead. Provided for parity with pyOMA.
            arguments
                obj
                mLags double = []
                opts.nSegments double = []
                opts.refsOnly (1,1) logical = true
                opts.window   char   = 'hamming'
                opts.verbose  (1,1) logical = true
            end

            N = obj.totalTimeSteps;
            if isempty(mLags) && isempty(opts.nSegments)
                nLines = 2^nextpow2(N / 8);
                mLags  = nLines / 2;
            elseif isempty(mLags)
                mLags = floor(N / opts.nSegments / 2);
            end
            nLines = mLags * 2;

            obj.psdWelch(nLines, 'nSegments', opts.nSegments, 'refsOnly', opts.refsOnly, ...
                'window', opts.window, 'verbose', opts.verbose);

            psdMats = obj.psdMatricesWL;
            nSegEff = size(psdMats, 1);
            [~, nL, nR, ~] = size(psdMats);

            corrMatrices = zeros(nSegEff, nL, nR, mLags);
            for s = 1:nSegEff
                for i = 1:nL
                    for j = 1:nR
                        thisPsd  = squeeze(psdMats(s, i, j, :));
                        thisCorr = oma.util.irfft(thisPsd, nLines);
                        thisCorr = thisCorr(1:mLags) / ((mLags - 1) * 2);
                        corrMatrices(s, i, j, :) = thisCorr;
                    end
                end
            end

            corrMatrix = reshape(mean(corrMatrices, 1), [nL, nR, mLags]);

            obj.corrMatrixWL   = corrMatrix;
            obj.corrMatricesWL = corrMatrices;
            if nSegEff > 1
                obj.varCorrWL = reshape(var(corrMatrices, 1, 1), [nL, nR, mLags]);
            else
                obj.varCorrWL = zeros(nL, nR, mLags);
            end
            obj.mLagsWL    = mLags;
            obj.lastMethod = 'welch';
        end

        function psdMatrix = psdBlackmanTukey(obj, nLines, opts)
            %PSDBLACKMANTUKEY PSD as the Fourier transform of BT correlations.
            %
            %   S = PREP.psdBlackmanTukey(NLINES) windows the correlation
            %   functions (default Hamming lag window, which guarantees a
            %   non-negative-definite spectrum) and transforms them.
            arguments
                obj
                nLines double = []
                opts.refsOnly (1,1) logical = true
                opts.window   char   = 'hamming'
                opts.verbose  (1,1) logical = true
            end

            if isempty(nLines)
                if ~isempty(obj.mLagsBT)
                    nLines = (obj.mLagsBT - 1) * 2;
                else
                    nLines = 2^nextpow2(obj.totalTimeSteps / 8);
                end
            end
            mLags = floor(nLines / 2) + 1;

            R = obj.corrBlackmanTukey(mLags, 'refsOnly', opts.refsOnly, 'verbose', opts.verbose);

            % two-sided symmetric extension of the (real) correlation sequence
            win = obj.getWindow(opts.window, 2*mLags - 1);
            win = win(mLags:end);                       % causal half, (mLags x 1)
            Rw  = R .* reshape(win, 1, 1, []);

            nF = floor(nLines/2) + 1;
            psdMatrix = 2 * real(fft(Rw, nLines, 3));
            psdMatrix = psdMatrix(:, :, 1:nF) - Rw(:, :, 1);

            obj.psdMatrixBT = psdMatrix;
            obj.nLinesBT    = nLines;
            obj.sValsPsd    = [];
            obj.lastMethod  = 'blackman-tukey';
        end

        function R = correlation(obj, mLags, method, varargin)
            %CORRELATION Correlation functions using the default or given method.
            %
            %   R = PREP.correlation(MLAGS) uses the last-used estimator, or
            %   Blackman-Tukey if none was used yet.
            %   R = PREP.correlation(MLAGS, 'welch') forces Welch.
            if nargin < 3 || isempty(method)
                if isempty(obj.lastMethod); method = 'blackman-tukey';
                else;                       method = obj.lastMethod; end
            end
            switch lower(method)
                case 'welch'
                    R = obj.corrWelch(mLags, varargin{:});
                case {'blackman-tukey', 'bt'}
                    R = obj.corrBlackmanTukey(mLags, varargin{:});
                otherwise
                    error('oma:PreProcessSignals:badMethod', 'Unknown method ''%s''.', method);
            end
        end

        function S = psd(obj, nLines, method, varargin)
            %PSD Power spectral densities using the default or given method.
            if nargin < 3 || isempty(method)
                if isempty(obj.lastMethod); method = 'welch';
                else;                       method = obj.lastMethod; end
            end
            switch lower(method)
                case 'welch'
                    S = obj.psdWelch(nLines, varargin{:});
                case {'blackman-tukey', 'bt'}
                    S = obj.psdBlackmanTukey(nLines, varargin{:});
                otherwise
                    error('oma:PreProcessSignals:badMethod', 'Unknown method ''%s''.', method);
            end
        end

        function sVals = svPSD(obj, nLines, varargin)
            %SVPSD Singular values of the PSD matrix at every frequency line.
            %
            %   SV = PREP.svPSD(NLINES) returns (min(n_l,n_r) x nFreq). Peaks in
            %   the first singular value locate the modes -- this is the
            %   Frequency Domain Decomposition (FDD) picture and the quickest
            %   sanity check that a record contains identifiable modes.
            if nargin < 2; nLines = []; end
            if ~isempty(obj.sValsPsd) && (isempty(nLines) || size(obj.sValsPsd, 2) == floor(nLines/2)+1)
                sVals = obj.sValsPsd; return
            end
            S = obj.psd(nLines, varargin{:});
            nSigma = min(size(S, 1), size(S, 2));
            nF = size(S, 3);
            sVals = zeros(nSigma, nF);
            for k = 1:nF
                sVals(:, k) = svd(S(:, :, k));
            end
            obj.sValsPsd = sVals;
        end

        % ============ channel/DOF bookkeeping =============================
        function setRefChannels(obj, refChannels)
            %SETREFCHANNELS Change the reference channels and drop stale spectra.
            obj.validateChannels(refChannels(:), 'refChannels');
            obj.refChannels = sort(refChannels(:));
            obj.clearSpectralValues();
        end

        function addChanDofs(obj, chanDofs)
            %ADDCHANDOFS Set the [channel node azimuth elevation] mapping.
            if size(chanDofs, 2) < 4
                error('oma:PreProcessSignals:badChanDofs', ...
                    'chanDofs must have 4 columns: [channel, node, azimuth, elevation].');
            end
            obj.validateChannels(chanDofs(:,1), 'chanDofs channel column');
            obj.chanDofs = chanDofs;
        end

        function deleteChannels(obj, channels)
            %DELETECHANNELS Remove channels and re-index all channel lists.
            channels = sort(channels(:));
            obj.validateChannels(channels, 'channels');
            obj.saveUndoSnapshot();

            keep = setdiff((1:obj.numAnalisedChannels).', channels);
            remap = nan(obj.numAnalisedChannels, 1);
            remap(keep) = (1:numel(keep)).';

            obj.signals        = obj.signals(:, keep);
            obj.channelHeaders = obj.channelHeaders(keep);
            obj.refChannels    = reindex(obj.refChannels,   remap);
            obj.accelChannels  = reindex(obj.accelChannels, remap);
            obj.veloChannels   = reindex(obj.veloChannels,  remap);
            obj.dispChannels   = reindex(obj.dispChannels,  remap);
            if ~isempty(obj.chanDofs)
                cd = obj.chanDofs;
                cd = cd(~ismember(cd(:,1), channels), :);
                cd(:,1) = remap(cd(:,1));
                obj.chanDofs = cd;
            end
            obj.clearSpectralValues();

            function out = reindex(lst, map)
                out = map(lst);
                out = sort(out(~isnan(out)));
            end
        end

        function s = summary(obj)
            %SUMMARY One-line description of the record; prints if no output.
            str = sprintf(['PreProcessSignals "%s": %d channels (%d refs), ', ...
                '%d samples @ %.4g Hz = %.1f s'], obj.setupName, ...
                obj.numAnalisedChannels, obj.numRefChannels, ...
                obj.totalTimeSteps, obj.samplingRate, obj.duration);
            if nargout > 0; s = str; else; disp(str); end
        end
    end

    % =====================================================================
    methods (Access = protected)
        function clearSpectralValues(obj)
            %CLEARSPECTRALVALUES Invalidate every cached spectral estimate.
            obj.corrMatrixBT = []; obj.corrMatricesBT = []; obj.varCorrBT = [];
            obj.mLagsBT = []; obj.nSegmentsBT = [];
            obj.psdMatrixWL = []; obj.psdMatricesWL = []; obj.varPsdWL = [];
            obj.nLinesWL = []; obj.nSegmentsWL = [];
            obj.corrMatrixWL = []; obj.corrMatricesWL = []; obj.varCorrWL = [];
            obj.mLagsWL = [];
            obj.psdMatrixBT = []; obj.nLinesBT = [];
            obj.sValsPsd = [];
        end

        function saveUndoSnapshot(obj)
            obj.undoStack{end+1} = struct('signals', obj.signals, ...
                'samplingRate', obj.samplingRate, 'F', obj.F);
            if numel(obj.undoStack) > 5
                obj.undoStack(1) = [];
            end
        end

        function validateChannels(obj, channels, name)
            if isempty(channels); return; end
            nCh = size(obj.signals, 2);
            if any(channels < 1) || any(channels > nCh) || any(mod(channels, 1) ~= 0)
                error('oma:PreProcessSignals:badChannel', ...
                    '%s must contain 1-based integer indices in [1, %d].', name, nCh);
            end
        end

        function tf = corrBTCacheValid(obj, mLags, nSeg, refsOnly)
            tf = ~isempty(obj.corrMatrixBT) ...
                && obj.mLagsBT >= mLags ...
                && isequal(obj.nSegmentsBT, nSeg) ...
                && ((size(obj.corrMatrixBT, 2) == obj.numRefChannels) == refsOnly);
        end

        function tf = psdWLCacheValid(obj, nLines, nSeg, refsOnly)
            tf = ~isempty(obj.psdMatrixWL) ...
                && isequal(obj.nLinesWL, nLines) ...
                && (isempty(nSeg) || isequal(obj.nSegmentsWL, nSeg)) ...
                && ((size(obj.psdMatrixWL, 2) == obj.numRefChannels) == refsOnly);
        end

        function [mLags, nSeg, nBlock] = resolveCorrBTParams(obj, mLags, nSeg, N)
            % Mirrors pyOMA._corr_bt_resolve_params.
            if isempty(nSeg)
                if isempty(obj.nSegmentsBT)
                    nBlock = N; nSeg = 1;
                else
                    nSeg = obj.nSegmentsBT;
                    nBlock = floor(N / nSeg);
                    if nBlock < mLags
                        nSeg = 1; nBlock = N;
                    end
                end
            elseif isempty(mLags)
                mLags  = floor(N / nSeg);
                nBlock = mLags;
            else
                nBlock = floor(N / nSeg);
                if nBlock < mLags
                    error('oma:PreProcessSignals:segTooShort', ...
                        'Segment length %d must not be shorter than the number of lags %d.', ...
                        nBlock, mLags);
                end
            end
        end

        function [nLines, nSeg, nSegment, nSegEff] = resolvePsdWelchParams(obj, nLines, nSeg, N) %#ok<INUSL>
            % Mirrors pyOMA._resolve_psd_welch_params / _welch_resolve_cases.
            if isempty(nLines) && isempty(nSeg)
                nLines = 2^nextpow2(N / 8);
            end
            if isempty(nSeg)
                nSegment = nLines;
                nSegEff  = floor(N / nSegment);
            elseif isempty(nLines)
                nSegment = floor(N / nSeg);
                nLines   = nSegment;
                nSegEff  = nSeg;
            else
                nSegment = min(floor(N / nSeg), nLines);
                nSegEff  = nSeg;
            end

            if mod(nLines, 2); nLines = nLines + 1; end
            if nSegment > nLines
                error('oma:PreProcessSignals:segTooLong', ...
                    'Segment length %d must not be larger than the number of frequency lines %d.', ...
                    nSegment, nLines);
            end
            if nSegment < nLines / 2
                warning('oma:PreProcessSignals:heavyZeroPad', ...
                    'Segment length %d is much smaller than %d frequency lines (heavy zero-padding).', ...
                    nSegment, nLines);
            end
            if nSegEff < 1
                error('oma:PreProcessSignals:noSegments', ...
                    'Record too short for the requested segmentation.');
            end
        end
    end

    methods (Static, Access = protected)
        function [btype, wn] = resolveBtypeFreqs(lowpass, highpass, nyq)
            if ~isempty(lowpass) && ~isempty(highpass)
                btype = 'bandpass'; wn = [highpass, lowpass] / nyq;
            elseif ~isempty(lowpass)
                btype = 'low';      wn = lowpass / nyq;
            elseif ~isempty(highpass)
                btype = 'high';     wn = highpass / nyq;
            else
                error('oma:PreProcessSignals:noCorner', ...
                    'Provide at least one of ''lowpass'' or ''highpass''.');
            end
            if any(wn <= 0) || any(wn >= 1)
                error('oma:PreProcessSignals:cornerOutOfRange', ...
                    'Corner frequencies must lie strictly between 0 and the Nyquist frequency (%g Hz).', nyq);
            end
        end

        function w = getWindow(name, n)
            % Periodic ("fftbins") windows, matching scipy.signal.get_window.
            k = (0:n-1).';
            switch lower(name)
                case {'hamming', 'hamm'}
                    w = 0.54 - 0.46 * cos(2*pi*k/n);
                case {'hann', 'hanning'}
                    w = 0.5 - 0.5 * cos(2*pi*k/n);
                case {'blackman'}
                    w = 0.42 - 0.5*cos(2*pi*k/n) + 0.08*cos(4*pi*k/n);
                case {'boxcar', 'rect', 'rectangular', 'none'}
                    w = ones(n, 1);
                case {'bartlett', 'triang'}
                    w = 1 - abs((k - (n-1)/2) / ((n)/2));
                otherwise
                    error('oma:PreProcessSignals:badWindow', 'Unknown window ''%s''.', name);
            end
        end
    end
end
