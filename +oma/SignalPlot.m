classdef SignalPlot < handle
%SIGNALPLOT Standard diagnostic plots for a PreProcessSignals object.
%
%   SP = oma.SignalPlot(PREP) then
%       SP.plotTimeseries()      raw signals, one subplot per channel
%       SP.plotPSD()             cross/auto power spectral densities
%       SP.plotCorrelation()     correlation functions
%       SP.plotSVDSpectrum()     singular values of the PSD matrix (FDD view)
%       SP.plotOverview()        time + spectrum side by side
%
%   The SVD spectrum is the single most useful pre-identification plot: each
%   peak in the first singular value is a mode, and the number of singular
%   values that rise together at a peak tells you the multiplicity.
%
%   Port of pyOMA.core.PreProcessingTools.SignalPlot.
%
%   See also OMA.PREPROCESSSIGNALS, OMA.STABILCALC.

%   SPDX-License-Identifier: GPL-3.0-or-later

    properties
        prepSignals
    end

    methods
        function obj = SignalPlot(prepSignals)
            if ~isa(prepSignals, 'oma.PreProcessSignals')
                error('oma:SignalPlot:badInput', 'Expected an oma.PreProcessSignals.');
            end
            obj.prepSignals = prepSignals;
        end

        function ax = plotTimeseries(obj, channels, opts)
            %PLOTTIMESERIES Time histories, one subplot per channel.
            arguments
                obj
                channels double = []
                opts.maxSamples (1,1) double = 50000
            end
            p = obj.prepSignals;
            if isempty(channels); channels = 1:p.numAnalisedChannels; end

            n = numel(channels);
            step = max(1, ceil(p.totalTimeSteps / opts.maxSamples));
            t = p.t(1:step:end);

            figure('Name', 'Signals', 'Color', 'w');
            ax = gobjects(n, 1);
            for k = 1:n
                ax(k) = subplot(n, 1, k);
                plot(t, p.signals(1:step:end, channels(k)), 'LineWidth', 0.5);
                ylabel(p.channelHeaders{channels(k)}, 'Interpreter', 'none');
                grid on;
                if k < n; set(gca, 'XTickLabel', []); end
            end
            xlabel(ax(end), 'Time [s]');
            sgtitle(sprintf('%s -- %.4g Hz, %.1f s', p.setupName, p.samplingRate, p.duration));
        end

        function ax = plotPSD(obj, nLines, channels, opts)
            %PLOTPSD Auto-spectra of the selected channels, in dB.
            arguments
                obj
                nLines double = []
                channels double = []
                opts.axes = []
                opts.scale char = 'db'
            end
            p = obj.prepSignals;
            S = p.psd(nLines);
            f = p.freqs;
            if isempty(channels); channels = 1:min(p.numAnalisedChannels, 8); end

            if isempty(opts.axes)
                figure('Name', 'PSD', 'Color', 'w'); ax = axes();
            else
                ax = opts.axes;
            end
            hold(ax, 'on');
            for c = channels
                refIdx = find(p.refChannels == c, 1);
                if isempty(refIdx); refIdx = 1; end
                y = abs(squeeze(S(c, refIdx, :)));
                if strcmpi(opts.scale, 'db')
                    y = 20 * log10(y / max(y));
                end
                plot(ax, f, y, 'DisplayName', p.channelHeaders{c});
            end
            xlabel(ax, 'Frequency [Hz]');
            if strcmpi(opts.scale, 'db')
                ylabel(ax, 'Magnitude [dB re max]');
            else
                ylabel(ax, 'PSD');
                set(ax, 'YScale', 'log');
            end
            grid(ax, 'on'); legend(ax, 'Location', 'best', 'Interpreter', 'none');
            title(ax, 'Power spectral densities');
            hold(ax, 'off');
        end

        function ax = plotCorrelation(obj, mLags, channels, opts)
            %PLOTCORRELATION Auto/cross correlation functions vs. time lag.
            arguments
                obj
                mLags double = []
                channels double = []
                opts.axes = []
                opts.normalize (1,1) logical = true
            end
            p = obj.prepSignals;
            R = p.correlation(mLags);
            lags = (0:size(R,3)-1).' * p.dt;
            if isempty(channels); channels = 1:min(p.numAnalisedChannels, 6); end

            if isempty(opts.axes)
                figure('Name', 'Correlations', 'Color', 'w'); ax = axes();
            else
                ax = opts.axes;
            end
            hold(ax, 'on');
            for c = channels
                refIdx = find(p.refChannels == c, 1);
                if isempty(refIdx); refIdx = 1; end
                y = squeeze(R(c, refIdx, :));
                if opts.normalize; y = y / max(abs(y)); end
                plot(ax, lags, y, 'DisplayName', p.channelHeaders{c});
            end
            xlabel(ax, 'Time lag [s]'); ylabel(ax, 'Correlation');
            grid(ax, 'on'); legend(ax, 'Location', 'best', 'Interpreter', 'none');
            title(ax, 'Correlation functions');
            hold(ax, 'off');
        end

        function ax = plotSVDSpectrum(obj, nLines, opts)
            %PLOTSVDSPECTRUM Singular values of the PSD matrix (FDD view).
            %
            %   Peaks in the first singular value locate the modes. Closely
            %   spaced or repeated modes show as two singular values rising
            %   together at the same frequency.
            arguments
                obj
                nLines double = []
                opts.axes = []
                opts.numSV double = []
            end
            p = obj.prepSignals;
            sv = p.svPSD(nLines);
            f = p.freqs;

            nSV = opts.numSV;
            if isempty(nSV); nSV = min(size(sv, 1), 4); end

            if isempty(opts.axes)
                figure('Name', 'SVD spectrum', 'Color', 'w'); ax = axes();
            else
                ax = opts.axes;
            end
            hold(ax, 'on');
            ref = max(sv(1, :));
            for k = 1:nSV
                plot(ax, f, 20*log10(sv(k, :) / ref), 'LineWidth', 1, ...
                    'DisplayName', sprintf('\\sigma_{%d}', k));
            end
            xlabel(ax, 'Frequency [Hz]'); ylabel(ax, 'Singular value [dB re \sigma_1^{max}]');
            grid(ax, 'on'); legend(ax, 'Location', 'best');
            title(ax, 'Singular values of the PSD matrix');
            hold(ax, 'off');
        end

        function plotOverview(obj, nLines)
            %PLOTOVERVIEW Time histories and SVD spectrum side by side.
            if nargin < 2; nLines = []; end
            figure('Name', 'Signal overview', 'Color', 'w', 'Position', [100 100 1100 450]);
            a1 = subplot(1, 2, 1);
            p = obj.prepSignals;
            step = max(1, ceil(p.totalTimeSteps / 20000));
            plot(a1, p.t(1:step:end), p.signals(1:step:end, :), 'LineWidth', 0.4);
            xlabel(a1, 'Time [s]'); ylabel(a1, 'Response'); grid(a1, 'on');
            title(a1, sprintf('%s (%d channels)', p.setupName, p.numAnalisedChannels));

            a2 = subplot(1, 2, 2);
            obj.plotSVDSpectrum(nLines, 'axes', a2);
        end
    end
end
