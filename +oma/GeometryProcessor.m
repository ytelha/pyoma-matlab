classdef GeometryProcessor < handle
%GEOMETRYPROCESSOR Structural geometry (nodes, lines, surfaces, slaving) for mode plots.
%
%   G = oma.GeometryProcessor() creates an empty geometry.
%   G = oma.GeometryProcessor('nodes', N, 'lines', L) builds one directly.
%
%   DATA MODEL
%     nodes         containers.Map: nodeName -> [x y z]
%     lines         (nLines x 2) cell/array of node name pairs
%     surfaces      (nSurf x 3) node name triples
%     parentChilds  slaving rules, each row
%                   {parentNode, childNode, [pAz pElev], [cAz cElev], factor}
%                   used to animate unmeasured DOFs from measured ones
%
%   FILE I/O (pyOMA text formats)
%     G = oma.GeometryProcessor.loadGeometry(nodeFile, lineFile, ...)
%     G.saveGeometry(nodeFile, lineFile, ...)
%
%   The node file has one node per line: NAME  X  Y  Z
%   The line file has one line per row:  NODE_A  NODE_B
%
%   Port of pyOMA.core.PreProcessingTools.GeometryProcessor.
%
%   See also OMA.MODESHAPEPLOT, OMA.PREPROCESSSIGNALS.

%   SPDX-License-Identifier: GPL-3.0-or-later
%   Copyright (C) 2015-2025  Simon Marwitz, Volkmar Zabel et al. (original Python)

    properties
        nodes        containers.Map = containers.Map('KeyType', 'char', 'ValueType', 'any')
        lines        cell = {}
        surfaces     cell = {}
        parentChilds cell = {}
    end

    properties (Dependent, SetAccess = private)
        nodeNames
        numNodes
    end

    methods
        function obj = GeometryProcessor(opts)
            arguments
                opts.nodes        = []
                opts.lines        cell = {}
                opts.surfaces     cell = {}
                opts.parentChilds cell = {}
            end
            if ~isempty(opts.nodes)
                obj.addNodes(opts.nodes);
            end
            obj.lines        = opts.lines;
            obj.surfaces     = opts.surfaces;
            obj.parentChilds = opts.parentChilds;
        end

        function v = get.nodeNames(obj); v = obj.nodes.keys; end
        function v = get.numNodes(obj);  v = obj.nodes.Count; end

        function addNodes(obj, nodes)
            %ADDNODES Add nodes from a containers.Map or an (n x 4) numeric array.
            %   Numeric input is [nodeNumber, x, y, z] per row.
            if isa(nodes, 'containers.Map')
                k = nodes.keys;
                for i = 1:numel(k)
                    obj.addNode(k{i}, nodes(k{i}));
                end
            elseif isnumeric(nodes)
                for i = 1:size(nodes, 1)
                    obj.addNode(num2str(nodes(i, 1)), nodes(i, 2:4));
                end
            else
                error('oma:GeometryProcessor:badNodes', ...
                    'nodes must be a containers.Map or an (n x 4) numeric array.');
            end
        end

        function addNode(obj, name, coords)
            %ADDNODE Add or overwrite one node.
            coords = coords(:).';
            if numel(coords) ~= 3
                error('oma:GeometryProcessor:badCoords', ...
                    'Node "%s": expected 3 coordinates, got %d.', name, numel(coords));
            end
            obj.nodes(char(name)) = coords;
        end

        function c = nodeCoords(obj, name)
            %NODECOORDS Coordinates [x y z] of one node.
            name = char(name);
            if ~obj.nodes.isKey(name)
                error('oma:GeometryProcessor:noNode', 'Unknown node "%s".', name);
            end
            c = obj.nodes(name);
        end

        function takeNode(obj, name)
            %TAKENODE Remove a node and every line/surface/slaving that uses it.
            name = char(name);
            if obj.nodes.isKey(name); obj.nodes.remove(name); end
            obj.lines    = obj.filterRows(obj.lines, name);
            obj.surfaces = obj.filterRows(obj.surfaces, name);
            keep = true(size(obj.parentChilds, 1), 1);
            for i = 1:size(obj.parentChilds, 1)
                pc = obj.parentChilds(i, :);
                if strcmp(pc{1}, name) || strcmp(pc{2}, name); keep(i) = false; end
            end
            obj.parentChilds = obj.parentChilds(keep, :);
        end

        function addLine(obj, nodeA, nodeB)
            %ADDLINE Connect two existing nodes with a line element.
            obj.assertNode(nodeA); obj.assertNode(nodeB);
            obj.lines(end+1, :) = {char(nodeA), char(nodeB)};
        end

        function addSurface(obj, a, b, c)
            %ADDSURFACE Add a triangular face between three existing nodes.
            obj.assertNode(a); obj.assertNode(b); obj.assertNode(c);
            obj.surfaces(end+1, :) = {char(a), char(b), char(c)};
        end

        function addParentChild(obj, parent, child, pDir, cDir, factor)
            %ADDPARENTCHILD Slave an unmeasured DOF to a measured one.
            %
            %   G.addParentChild(P, C, [pAz pElev], [cAz cElev], FACTOR) makes
            %   the displacement of node C along direction cDir follow that of
            %   node P along pDir, scaled by FACTOR. Used to animate parts of
            %   the structure that were never instrumented (e.g. a rigid deck
            %   slab moving with its measured edge).
            obj.assertNode(parent); obj.assertNode(child);
            obj.parentChilds(end+1, :) = {char(parent), char(child), pDir(:).', cDir(:).', factor};
        end

        function rescaleGeometry(obj, factor)
            %RESCALEGEOMETRY Multiply every node coordinate by FACTOR.
            k = obj.nodes.keys;
            for i = 1:numel(k)
                obj.nodes(k{i}) = obj.nodes(k{i}) * factor;
            end
        end

        function saveGeometry(obj, nodeFile, lineFile, surfaceFile, pcFile)
            %SAVEGEOMETRY Write the geometry to pyOMA-compatible text files.
            if nargin >= 2 && ~isempty(nodeFile); obj.writeNodes(nodeFile); end
            if nargin >= 3 && ~isempty(lineFile); obj.writeRows(lineFile, obj.lines); end
            if nargin >= 4 && ~isempty(surfaceFile); obj.writeRows(surfaceFile, obj.surfaces); end
            if nargin >= 5 && ~isempty(pcFile); obj.writeParentChilds(pcFile); end
        end

        function ax = plot(obj, ax)
            %PLOT Draw the undeformed geometry.
            if nargin < 2 || isempty(ax)
                figure('Name', 'Geometry', 'Color', 'w'); ax = axes();
            end
            hold(ax, 'on');
            k = obj.nodes.keys;
            P = cell2mat(cellfun(@(n) obj.nodes(n), k(:), 'UniformOutput', false));
            plot3(ax, P(:,1), P(:,2), P(:,3), 'ko', 'MarkerFaceColor', 'w');
            for i = 1:size(obj.lines, 1)
                a = obj.nodes(obj.lines{i,1}); b = obj.nodes(obj.lines{i,2});
                plot3(ax, [a(1) b(1)], [a(2) b(2)], [a(3) b(3)], 'k-', 'LineWidth', 1);
            end
            axis(ax, 'equal'); grid(ax, 'on'); view(ax, 3);
            xlabel(ax, 'x'); ylabel(ax, 'y'); zlabel(ax, 'z');
            hold(ax, 'off');
        end
    end

    % =====================================================================
    methods (Access = private)
        function assertNode(obj, name)
            if ~obj.nodes.isKey(char(name))
                error('oma:GeometryProcessor:noNode', ...
                    'Node "%s" does not exist -- add it before referencing it.', char(name));
            end
        end

        function writeNodes(obj, fname)
            fid = fopen(fname, 'w'); c = onCleanup(@() fclose(fid));
            k = obj.nodes.keys;
            for i = 1:numel(k)
                p = obj.nodes(k{i});
                fprintf(fid, '%s\t%f\t%f\t%f\n', k{i}, p(1), p(2), p(3));
            end
        end

        function writeParentChilds(obj, fname)
            fid = fopen(fname, 'w'); c = onCleanup(@() fclose(fid));
            for i = 1:size(obj.parentChilds, 1)
                pc = obj.parentChilds(i, :);
                fprintf(fid, '%s\t%g\t%g\t%s\t%g\t%g\t%g\n', ...
                    pc{1}, pc{3}(1), pc{3}(2), pc{2}, pc{4}(1), pc{4}(2), pc{5});
            end
        end
    end

    methods (Static, Access = private)
        function rows = filterRows(rows, name)
            if isempty(rows); return; end
            keep = true(size(rows, 1), 1);
            for i = 1:size(rows, 1)
                if any(strcmp(rows(i, :), name)); keep(i) = false; end
            end
            rows = rows(keep, :);
        end

        function writeRows(fname, rows)
            fid = fopen(fname, 'w'); c = onCleanup(@() fclose(fid));
            for i = 1:size(rows, 1)
                fprintf(fid, '%s\n', strjoin(rows(i, :), sprintf('\t')));
            end
        end
    end

    % =====================================================================
    methods (Static)
        function obj = loadGeometry(nodeFile, lineFile, surfaceFile, pcFile)
            %LOADGEOMETRY Read the pyOMA text geometry files.
            obj = oma.GeometryProcessor();
            if nargin >= 1 && ~isempty(nodeFile)
                fid = fopen(nodeFile, 'r');
                if fid < 0; error('oma:GeometryProcessor:noFile', 'Cannot read %s.', nodeFile); end
                c = onCleanup(@() fclose(fid));
                while ~feof(fid)
                    ln = strtrim(fgetl(fid));
                    if isempty(ln) || startsWith(ln, '#'); continue; end
                    parts = strsplit(ln);
                    obj.addNode(parts{1}, str2double(parts(2:4)));
                end
                clear c
            end
            if nargin >= 2 && ~isempty(lineFile)
                obj.lines = oma.GeometryProcessor.readRows(lineFile, 2);
            end
            if nargin >= 3 && ~isempty(surfaceFile)
                obj.surfaces = oma.GeometryProcessor.readRows(surfaceFile, 3);
            end
            if nargin >= 4 && ~isempty(pcFile)
                raw = oma.GeometryProcessor.readRows(pcFile, 7);
                pc = cell(size(raw, 1), 5);
                for i = 1:size(raw, 1)
                    pc(i, :) = {raw{i,1}, raw{i,4}, ...
                        [str2double(raw{i,2}), str2double(raw{i,3})], ...
                        [str2double(raw{i,5}), str2double(raw{i,6})], ...
                        str2double(raw{i,7})};
                end
                obj.parentChilds = pc;
            end
        end

        function rows = readRows(fname, nCols)
            fid = fopen(fname, 'r');
            if fid < 0; error('oma:GeometryProcessor:noFile', 'Cannot read %s.', fname); end
            c = onCleanup(@() fclose(fid));
            rows = {};
            while ~feof(fid)
                ln = strtrim(fgetl(fid));
                if isempty(ln) || startsWith(ln, '#'); continue; end
                parts = strsplit(ln);
                rows(end+1, 1:nCols) = parts(1:nCols); %#ok<AGROW>
            end
        end

        function xyz = calcXYZ(az, elev, r)
            %CALCXYZ Unit direction vector from azimuth and elevation in degrees.
            %
            %   Sensor orientations in chanDofs are stored as (azimuth,
            %   elevation) pairs; this converts them into the Cartesian
            %   direction along which the channel measures, so obliquely
            %   mounted sensors can be projected onto the global axes.
            if nargin < 3 || isempty(r); r = 1; end
            a = deg2rad(az); e = deg2rad(elev);
            xyz = [r * cos(a) * cos(e), r * sin(a) * cos(e), r * sin(e)];
        end
    end
end
