function [mdlPath, cfg] = omaBuildOnlineModel(opts)
%OMABUILDONLINEMODEL Build the end-to-end online-OMA Simulink model.
%
%   MDLPATH = omaBuildOnlineModel() creates omaOnlineDemo.slx: a shear-frame
%   structure driven by ambient noise, with a streaming SSI identification
%   and mode tracker attached to its outputs.
%
%   [MDLPATH, CFG] = omaBuildOnlineModel(Name, Value, ...) also returns the
%   configuration struct (including the ground-truth modal parameters) that
%   was written into the model workspace.
%
%   OPTIONS
%     'name'           model name, default 'omaOnlineDemo'
%     'outDir'         output folder, default this file's folder
%     'nDof'           storeys in the shear frame, default 6
%     'samplingRate'   [Hz], default 100
%     'stopTime'       [s], default 900
%     'windowSeconds'  identification window, default 120
%     'updateSeconds'  re-identification interval, default 15
%     'order'          SSI model order, default 24
%     'mLags'          correlation lags, default 60
%     'refChannels'    reference channels, default [1 nDof]
%     'maxModes'       output vector width, default 12
%     'open'           open the model after building, default true
%
%   BLOCK DIAGRAM
%
%     [Ambient Excitation] --> [Structure Model] --+--> [Online SSI] --> [Mode Tracker] --> scopes
%                                                  |                          |
%                                                  +--> response scope        +--> To Workspace
%
%   The ground-truth frequencies are printed and stored in CFG.trueFreqs, so
%   the tracked traces can be compared against them directly.
%
%   Example
%       addpath(genpath(fullfile(pwd,'matlab')));
%       [mdl, cfg] = omaBuildOnlineModel('nDof', 6, 'stopTime', 1200);
%       sim(cfg.name);
%
%   See also OMABUILDLIBRARY, OMABUILDSTRUCTUREMODEL, OMA.ONLINE.SSISTEP.

%   SPDX-License-Identifier: GPL-3.0-or-later

arguments
    opts.name          char   = 'omaOnlineDemo'
    opts.outDir        char   = ''
    opts.nDof          (1,1) double = 6
    opts.samplingRate  (1,1) double = 100
    opts.stopTime      (1,1) double = 900
    opts.windowSeconds (1,1) double = 120
    opts.updateSeconds (1,1) double = 15
    opts.order         (1,1) double = 24
    opts.mLags         (1,1) double = 60
    opts.refChannels         double = []
    opts.maxModes      (1,1) double = 12
    opts.forceStd      (1,1) double = 100
    opts.open          (1,1) logical = true
end

outDir = opts.outDir;
if isempty(outDir); outDir = fileparts(mfilename('fullpath')); end

mdl = opts.name;
mdlPath = fullfile(outDir, [mdl '.slx']);

% ---- physical model and ground truth ---------------------------------
sys = oma.sim.shearFrame('nDof', opts.nDof);
fs  = opts.samplingRate;
Ts  = 1 / fs;

refChannels = opts.refChannels;
if isempty(refChannels); refChannels = [1, opts.nDof]; end

cfg = struct();
cfg.name          = mdl;
cfg.sys           = sys;
cfg.Ts            = Ts;
cfg.fs            = fs;
cfg.nDof          = opts.nDof;
cfg.nChannels     = size(sys.Cout, 1);
cfg.forceStd      = opts.forceStd;
cfg.seed          = 0;
cfg.windowSamples = round(opts.windowSeconds * fs);
cfg.updateSamples = round(opts.updateSeconds * fs);
cfg.mLags         = opts.mLags;
cfg.order         = opts.order;
cfg.refChannels   = refChannels(:);
cfg.maxModes      = opts.maxModes;
cfg.fMinMax       = [0.1, 0.45 * fs];
cfg.zetaMinMax    = [0.05, 15];
cfg.nTracks       = opts.maxModes;
cfg.freqTol       = 0.03;
cfg.stopTime      = opts.stopTime;
cfg.trueFreqs     = sys.freqs;
cfg.trueDamping   = sys.dampingRatios;

fprintf('Ground-truth modes of the %d-DOF shear frame:\n', opts.nDof);
for k = 1:numel(sys.freqs)
    fprintf('  mode %d: f = %7.4f Hz, zeta = %6.3f %%\n', k, sys.freqs(k), sys.dampingRatios(k));
end
if cfg.windowSamples < 200 / min(sys.freqs) * fs / 100
    warning('oma:online:shortWindow', ...
        ['The window (%g s) is short relative to the lowest mode (%.3f Hz). ', ...
         'Damping estimates will be noisy.'], opts.windowSeconds, min(sys.freqs));
end

% ---- build the model --------------------------------------------------
close_system(mdl, 0); %#ok<*NASGU>
if exist(mdlPath, 'file'); delete(mdlPath); end
new_system(mdl);
open_system(mdl);

hw = get_param(mdl, 'ModelWorkspace');
fn = fieldnames(cfg);
for k = 1:numel(fn)
    assignin(hw, fn{k}, cfg.(fn{k}));
end

x0 = 40;
add_block('built-in/S-Function', [mdl '/Ambient Excitation'], ...
    'FunctionName', 'omaAmbientSFcn', ...
    'Parameters',   'nDof, forceStd, Ts, seed', ...
    'Position',     [x0 100 x0+120 160]);

add_block('built-in/S-Function', [mdl '/Structure'], ...
    'FunctionName', 'omaStructureSFcn', ...
    'Parameters',   'sys, Ts', ...
    'Position',     [x0+200 100 x0+320 160]);

add_block('built-in/S-Function', [mdl '/Online SSI'], ...
    'FunctionName', 'omaOnlineSSISFcn', ...
    'Parameters', ['nChannels, windowSamples, updateSamples, mLags, order, ' ...
                   'refChannels, maxModes, fMinMax, zetaMinMax, Ts'], ...
    'Position',   [x0+400 80 x0+540 200]);

add_block('built-in/S-Function', [mdl '/Mode Tracker'], ...
    'FunctionName', 'omaModeTrackerSFcn', ...
    'Parameters',   'maxModes, nTracks, freqTol, Ts', ...
    'Position',     [x0+620 80 x0+760 200]);

add_block('simulink/Sinks/Scope', [mdl '/Response'], ...
    'Position', [x0+400 260 x0+440 300]);
add_block('simulink/Sinks/Scope', [mdl '/Tracked Frequencies'], ...
    'Position', [x0+840 80 x0+880 120]);
add_block('simulink/Sinks/Scope', [mdl '/Tracked Damping'], ...
    'Position', [x0+840 150 x0+880 190]);

add_block('simulink/Sinks/To Workspace', [mdl '/logFreq'], ...
    'VariableName', 'trackFreq', 'SaveFormat', 'Structure With Time', ...
    'Position', [x0+840 220 x0+920 250]);
add_block('simulink/Sinks/To Workspace', [mdl '/logZeta'], ...
    'VariableName', 'trackZeta', 'SaveFormat', 'Structure With Time', ...
    'Position', [x0+840 270 x0+920 300]);
add_block('simulink/Sinks/To Workspace', [mdl '/logResponse'], ...
    'VariableName', 'response', 'SaveFormat', 'Structure With Time', ...
    'Position', [x0+400 330 x0+480 360]);

% ---- wiring -----------------------------------------------------------
add_line(mdl, 'Ambient Excitation/1', 'Structure/1',  'autorouting', 'on');
add_line(mdl, 'Structure/1',          'Online SSI/1', 'autorouting', 'on');
add_line(mdl, 'Structure/1',          'Response/1',   'autorouting', 'on');
add_line(mdl, 'Structure/1',          'logResponse/1','autorouting', 'on');

add_line(mdl, 'Online SSI/1', 'Mode Tracker/1', 'autorouting', 'on');
add_line(mdl, 'Online SSI/2', 'Mode Tracker/2', 'autorouting', 'on');
add_line(mdl, 'Online SSI/3', 'Mode Tracker/3', 'autorouting', 'on');

add_line(mdl, 'Mode Tracker/1', 'Tracked Frequencies/1', 'autorouting', 'on');
add_line(mdl, 'Mode Tracker/2', 'Tracked Damping/1',     'autorouting', 'on');
add_line(mdl, 'Mode Tracker/1', 'logFreq/1',             'autorouting', 'on');
add_line(mdl, 'Mode Tracker/2', 'logZeta/1',             'autorouting', 'on');

% ---- solver configuration --------------------------------------------
% Everything is discrete at Ts, so a fixed-step discrete solver is both
% exact and the fastest option. A variable-step solver here would only
% add overhead and interpolation error.
set_param(mdl, 'SolverType', 'Fixed-step');
set_param(mdl, 'Solver', 'FixedStepDiscrete');
set_param(mdl, 'FixedStep', 'Ts');
set_param(mdl, 'StopTime', 'stopTime');
set_param(mdl, 'SaveOutput', 'off');

add_block('built-in/Note', [mdl '/note'], ...
    'Position', [x0 380], ...
    'Text', sprintf(['pyOMA online OMA demo\\n' ...
        '%d-DOF shear frame, fs = %g Hz\\n' ...
        'window %g s, update every %g s, order %d\\n' ...
        'Ground truth: %s Hz'], ...
        opts.nDof, fs, opts.windowSeconds, opts.updateSeconds, opts.order, ...
        strjoin(compose('%.3f', sys.freqs.'), ', ')));

save_system(mdl, mdlPath);
if ~opts.open
    close_system(mdl, 0);
end

fprintf('\nModel written to %s\n', mdlPath);
fprintf('Run it with:  sim(''%s'')\n', mdl);
end
