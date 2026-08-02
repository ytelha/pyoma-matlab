classdef ModeShapePlot < handle
%MODESHAPEPLOT Animated 3-D mode shapes referenced to the structural geometry.
%
%   MP = oma.ModeShapePlot(GEOMETRY, PREP, F, D, PHI) where
%     GEOMETRY  oma.GeometryProcessor
%     PREP      oma.PreProcessSignals (supplies chanDofs)
%     F, D      frequency [Hz] and damping [%] vectors of the selected modes
%     PHI       (nChannels x nModes) complex mode shapes
%
%   Methods
%     MP.draw(k)              static deformed shape of mode k
%     MP.animate(k)           animate mode k through one full cycle
%     MP.saveAnimation(k, f)  write an animated GIF
%     MP.macMatrix()          MAC between all identified modes (auto-MAC)
%
%   CHANNEL-TO-DOF MAPPING
%   ----------------------
%   Each channel measures along ONE direction at ONE node, given in
%   PREP.chanDofs as [channel, node, azimuth_deg, elevation_deg]. The
%   modal displacement of a node is assembled by summing the contribution
%   of every channel attached to it, projected onto the global axes:
%
%       u_node = sum_c  Re(phi_c) * [cos(az)cos(el), sin(az)cos(el), sin(el)]
%
%   Obliquely mounted sensors therefore resolve correctly without any
%   manual pre-rotation -- which is the main reason chanDofs stores angles
%   rather than axis labels.
%
%   Nodes with no channel are moved via the geometry's parentChilds slaving
%   rules, so uninstrumented parts of the model still animate.
%
%   Port of pyOMA.core.PlotMSH.ModeShapePlot (matplotlib backend).
%
%   See also OMA.GEOMETRYPROCESSOR, OMA.STABILCALC, OMA.UTIL.CALCULATEMAC.

%   SPDX-License-Identifier: GPL-3.0-or-later
%   Copyright (C) 2015-2025  Simon Marwitz, Volkmar Zabel et al. (original Python)

    properties
        geometry
        prepSignals
        frequencies double = []
        damping     double = []
        modeShapes  double = []
        scaleFactor (1,1) double = 1
        amplitude   (1,1) double = 1   % fraction of the model size
    end

    methods
        function obj = ModeShapePlot(geometry, prepSignals, f, d, phi)
            arguments
                geometry    (1,1) oma.GeometryProcessor
                prepSignals (1,1) oma.PreProcessSignals
                f double
                d double
                phi double
            end
            obj.geometry    = geometry;
            obj.prepSignals = prepSignals;
            obj.frequencies = f(:);
            obj.damping     = d(:);
            obj.modeShapes  = phi;

            if isempty(prepSignals.chanDofs)
                error('oma:ModeShapePlot:noChanDofs', ...
                    ['Mode shape plotting needs the channel-to-DOF mapping. ', ...
                     'Set it with prepSignals.addChanDofs([ch node az elev; ...]).']);
            end

            obj.scaleFactor = obj.defaultScale();
        end

        function U = nodalDisplacements(obj, modeIdx, phase)
            %NODALDISPLACEMENTS Global (x,y,z) displacement of every node.
            %
            %   U = MP.nodalDisplacements(K) returns a containers.Map from node
            %   name to a 1x3 real displacement vector for mode K at phase 0.
            %   U = MP.nodalDisplacements(K, PHASE) evaluates at the given
            %   phase angle [rad], which is what the animation sweeps.
            if nargin < 3; phase = 0; end

            phi = obj.modeShapes(:, modeIdx);
            cd  = obj.prepSignals.chanDofs;

            U = containers.Map('KeyType', 'char', 'ValueType', 'any');
            names = obj.geometry.nodeNames;
            for i = 1:numel(names)
                U(names{i}) = [0 0 0];
            end

            for r = 1:size(cd, 1)
                ch   = cd(r, 1);
                node = num2str(cd(r, 2));
                az   = cd(r, 3);
                el   = cd(r, 4);
                if ~U.isKey(node); continue; end

                dirVec = oma.GeometryProcessor.calcXYZ(az, el, 1);
                amp = real(phi(ch) * exp(1i * phase));
                U(node) = U(node) + amp * dirVec;
            end

            % propagate to slaved nodes
            pc = obj.geometry.parentChilds;
            for r = 1:size(pc, 1)
                parent = pc{r, 1}; child = pc{r, 2};
                pDir = pc{r, 3};   cDir = pc{r, 4};  factor = pc{r, 5};
                if ~U.isKey(parent) || ~U.isKey(child); continue; end
                pVec = oma.GeometryProcessor.calcXYZ(pDir(1), pDir(2), 1);
                cVec = oma.GeometryProcessor.calcXYZ(cDir(1), cDir(2), 1);
                mag = dot(U(parent), pVec) * factor;
                U(child) = U(child) + mag * cVec;
            end
        end

        function ax = draw(obj, modeIdx, opts)
            %DRAW Static plot of the deformed shape overlaid on the undeformed model.
            arguments
                obj
                modeIdx (1,1) double
                opts.axes  = []
                opts.phase (1,1) double = 0
                opts.showUndeformed (1,1) logical = true
            end

            if isempty(opts.axes)
                figure('Name', sprintf('Mode %d', modeIdx), 'Color', 'w');
                ax = axes();
            else
                ax = opts.axes;
                cla(ax);
            end
            hold(ax, 'on');

            g = obj.geometry;
            U = obj.nodalDisplacements(modeIdx, opts.phase);
            s = obj.scaleFactor;

            if opts.showUndeformed
                for i = 1:size(g.lines, 1)
                    a = g.nodeCoords(g.lines{i,1});
                    b = g.nodeCoords(g.lines{i,2});
                    plot3(ax, [a(1) b(1)], [a(2) b(2)], [a(3) b(3)], '-', ...
                        'Color', [0.8 0.8 0.8], 'LineWidth', 1);
                end
            end

            for i = 1:size(g.lines, 1)
                na = g.lines{i,1}; nb = g.lines{i,2};
                a = g.nodeCoords(na) + s * U(na);
                b = g.nodeCoords(nb) + s * U(nb);
                plot3(ax, [a(1) b(1)], [a(2) b(2)], [a(3) b(3)], 'b-', 'LineWidth', 2);
            end

            names = g.nodeNames;
            P = zeros(numel(names), 3);
            for i = 1:numel(names)
                P(i, :) = g.nodeCoords(names{i}) + s * U(names{i});
            end
            plot3(ax, P(:,1), P(:,2), P(:,3), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 4);

            axis(ax, 'equal'); grid(ax, 'on'); view(ax, 3);
            xlabel(ax, 'x'); ylabel(ax, 'y'); zlabel(ax, 'z');
            title(ax, sprintf('Mode %d:  f = %.3f Hz,  \\zeta = %.2f %%', ...
                modeIdx, obj.frequencies(modeIdx), obj.damping(modeIdx)));
            hold(ax, 'off');
        end

        function animate(obj, modeIdx, opts)
            %ANIMATE Sweep the phase through one full cycle.
            arguments
                obj
                modeIdx (1,1) double
                opts.nFrames (1,1) double = 40
                opts.nCycles (1,1) double = 3
                opts.pause   (1,1) double = 0.04
            end
            figure('Name', sprintf('Mode %d (animated)', modeIdx), 'Color', 'w');
            ax = axes();
            lim = obj.axisLimits();
            for c = 1:opts.nCycles
                for k = 0:opts.nFrames-1
                    ph = 2*pi*k/opts.nFrames;
                    obj.draw(modeIdx, 'axes', ax, 'phase', ph);
                    xlim(ax, lim(1,:)); ylim(ax, lim(2,:)); zlim(ax, lim(3,:));
                    drawnow limitrate;
                    pause(opts.pause);
                end
            end
        end

        function saveAnimation(obj, modeIdx, fname, opts)
            %SAVEANIMATION Write one cycle of mode MODEIDX to an animated GIF.
            arguments
                obj
                modeIdx (1,1) double
                fname char
                opts.nFrames (1,1) double = 30
                opts.delay   (1,1) double = 0.05
            end
            fig = figure('Name', 'Saving animation', 'Color', 'w', 'Visible', 'off');
            ax = axes(fig);
            lim = obj.axisLimits();
            for k = 0:opts.nFrames-1
                obj.draw(modeIdx, 'axes', ax, 'phase', 2*pi*k/opts.nFrames);
                xlim(ax, lim(1,:)); ylim(ax, lim(2,:)); zlim(ax, lim(3,:));
                frame = getframe(fig);
                [A, map] = rgb2ind(frame2im(frame), 256);
                if k == 0
                    imwrite(A, map, fname, 'gif', 'LoopCount', inf, 'DelayTime', opts.delay);
                else
                    imwrite(A, map, fname, 'gif', 'WriteMode', 'append', 'DelayTime', opts.delay);
                end
            end
            close(fig);
            fprintf('Animation written to %s\n', fname);
        end

        function [M, ax] = macMatrix(obj, doPlot)
            %MACMATRIX Auto-MAC between all identified modes.
            %
            %   Off-diagonal values close to 1 mean two "modes" are really the
            %   same shape -- a sign of over-selection or of a mode split
            %   across two clusters.
            if nargin < 2; doPlot = true; end
            M = oma.util.calculateMAC(obj.modeShapes, obj.modeShapes);
            ax = [];
            if doPlot
                figure('Name', 'Auto-MAC', 'Color', 'w');
                ax = axes();
                imagesc(ax, M, [0 1]); axis(ax, 'image');
                colormap(ax, flipud(parula)); colorbar(ax);
                lbl = compose('%.2f Hz', obj.frequencies);
                xticks(ax, 1:numel(obj.frequencies)); yticks(ax, 1:numel(obj.frequencies));
                xticklabels(ax, lbl); yticklabels(ax, lbl); xtickangle(ax, 90);
                title(ax, 'Auto-MAC of the identified modes');
            end
        end
    end

    % =====================================================================
    methods (Access = private)
        function s = defaultScale(obj)
            % Scale so the largest modal displacement is ~10 % of the model size.
            names = obj.geometry.nodeNames;
            P = zeros(numel(names), 3);
            for i = 1:numel(names); P(i, :) = obj.geometry.nodeCoords(names{i}); end
            extent = max(max(P, [], 1) - min(P, [], 1));
            if extent == 0; extent = 1; end
            maxPhi = max(abs(obj.modeShapes(:)));
            if maxPhi == 0; maxPhi = 1; end
            s = 0.1 * extent / maxPhi;
        end

        function lim = axisLimits(obj)
            names = obj.geometry.nodeNames;
            P = zeros(numel(names), 3);
            for i = 1:numel(names); P(i, :) = obj.geometry.nodeCoords(names{i}); end
            lo = min(P, [], 1); hi = max(P, [], 1);
            pad = 0.25 * max(hi - lo);
            if pad == 0; pad = 1; end
            lim = [lo(:) - pad, hi(:) + pad];
        end
    end
end
