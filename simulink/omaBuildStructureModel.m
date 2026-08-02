function [mdlPath, cfg] = omaBuildStructureModel(opts)
%OMABUILDSTRUCTUREMODEL Build the standalone structure-simulator Simulink model.
%
%   MDLPATH = omaBuildStructureModel() creates omaStructureDemo.slx: an
%   ambient-excited shear frame whose response is logged to the workspace,
%   ready to feed the BATCH toolbox (oma.PreProcessSignals -> oma.BRSSICovRef).
%
%   [MDLPATH, CFG] = omaBuildStructureModel(Name, Value, ...) returns the
%   configuration, including the ground-truth modal parameters.
%
%   OPTIONS
%     'name'          model name, default 'omaStructureDemo'
%     'outDir'        output folder, default this file's folder
%     'nDof'          storeys, default 6
%     'samplingRate'  [Hz], default 100
%     'stopTime'      [s], default 600
%     'forceStd'      excitation std. dev. [N], default 100
%     'noiseLevel'    measurement noise as a fraction of response RMS, default 0.02
%     'outputType'    'acc' | 'vel' | 'disp', default 'acc'
%     'open'          open after building, default true
%
%   AFTER SIMULATING
%       out  = sim('omaStructureDemo');
%       y    = out.response.signals.values;
%       prep = oma.PreProcessSignals(y, cfg.fs, 'refChannels', [1 6]);
%       ssi  = oma.BRSSICovRef(prep);
%       prep.corrBlackmanTukey(120);
%       ssi.buildToeplitzCov('numBlockColumns', 60);
%       ssi.computeModalParams(60);
%
%   This split -- Simulink generates data, MATLAB identifies it -- mirrors
%   how OMA is actually used: acquisition is a streaming process, whereas
%   identification is inherently a batch operation over a finite record.
%
%   See also OMABUILDONLINEMODEL, OMA.SIM.SHEARFRAME, OMA.BRSSICOVREF.

%   SPDX-License-Identifier: GPL-3.0-or-later

arguments
    opts.name         char   = 'omaStructureDemo'
    opts.outDir       char   = ''
    opts.nDof         (1,1) double = 6
    opts.samplingRate (1,1) double = 100
    opts.stopTime     (1,1) double = 600
    opts.forceStd     (1,1) double = 100
    opts.noiseLevel   (1,1) double = 0.02
    opts.outputType   char   = 'acc'
    opts.open         (1,1) logical = true
end

outDir = opts.outDir;
if isempty(outDir); outDir = fileparts(mfilename('fullpath')); end

mdl = opts.name;
mdlPath = fullfile(outDir, [mdl '.slx']);

sys = oma.sim.shearFrame('nDof', opts.nDof, 'outputType', opts.outputType);
fs = opts.samplingRate;
Ts = 1 / fs;

cfg = struct('name', mdl, 'sys', sys, 'Ts', Ts, 'fs', fs, ...
    'nDof', opts.nDof, 'nChannels', size(sys.Cout, 1), ...
    'forceStd', opts.forceStd, 'seed', 0, ...
    'noiseStd', opts.noiseLevel, 'stopTime', opts.stopTime, ...
    'trueFreqs', sys.freqs, 'trueDamping', sys.dampingRatios);

fprintf('Ground-truth modes of the %d-DOF shear frame:\n', opts.nDof);
for k = 1:numel(sys.freqs)
    fprintf('  mode %d: f = %7.4f Hz, zeta = %6.3f %%\n', k, sys.freqs(k), sys.dampingRatios(k));
end

close_system(mdl, 0); %#ok<*NASGU>
if exist(mdlPath, 'file'); delete(mdlPath); end
new_system(mdl);
open_system(mdl);

hw = get_param(mdl, 'ModelWorkspace');
fn = fieldnames(cfg);
for k = 1:numel(fn)
    assignin(hw, fn{k}, cfg.(fn{k}));
end

add_block('built-in/S-Function', [mdl '/Ambient Excitation'], ...
    'FunctionName', 'omaAmbientSFcn', ...
    'Parameters',   'nDof, forceStd, Ts, seed', ...
    'Position',     [60 100 180 160]);

add_block('built-in/S-Function', [mdl '/Structure'], ...
    'FunctionName', 'omaStructureSFcn', ...
    'Parameters',   'sys, Ts', ...
    'Position',     [260 100 380 160]);

% Measurement noise: a scaled band-unlimited Gaussian added to the response.
add_block('simulink/Sources/Random Number', [mdl '/Measurement Noise'], ...
    'Mean', '0', 'Variance', '1', 'Seed', '12345', 'SampleTime', 'Ts', ...
    'Position', [260 220 320 260]);
add_block('simulink/Math Operations/Gain', [mdl '/Noise Gain'], ...
    'Gain', 'noiseStd', 'Multiplication', 'Element-wise(K.*u)', ...
    'Position', [360 225 400 255]);
add_block('simulink/Math Operations/Add', [mdl '/Add Noise'], ...
    'Inputs', '++', 'Position', [450 115 480 155]);

add_block('simulink/Sinks/Scope', [mdl '/Response'], ...
    'Position', [560 100 600 140]);
add_block('simulink/Sinks/To Workspace', [mdl '/logResponse'], ...
    'VariableName', 'response', 'SaveFormat', 'Structure With Time', ...
    'Position', [560 170 640 200]);
add_block('simulink/Sinks/To Workspace', [mdl '/logForce'], ...
    'VariableName', 'force', 'SaveFormat', 'Structure With Time', ...
    'Position', [260 320 340 350]);

add_line(mdl, 'Ambient Excitation/1', 'Structure/1',  'autorouting', 'on');
add_line(mdl, 'Ambient Excitation/1', 'logForce/1',   'autorouting', 'on');
add_line(mdl, 'Structure/1',          'Add Noise/1',  'autorouting', 'on');
add_line(mdl, 'Measurement Noise/1',  'Noise Gain/1', 'autorouting', 'on');
add_line(mdl, 'Noise Gain/1',         'Add Noise/2',  'autorouting', 'on');
add_line(mdl, 'Add Noise/1',          'Response/1',   'autorouting', 'on');
add_line(mdl, 'Add Noise/1',          'logResponse/1','autorouting', 'on');

set_param([mdl '/Measurement Noise'], 'VectorParams1D', 'on');

set_param(mdl, 'SolverType', 'Fixed-step');
set_param(mdl, 'Solver', 'FixedStepDiscrete');
set_param(mdl, 'FixedStep', 'Ts');
set_param(mdl, 'StopTime', 'stopTime');
set_param(mdl, 'SaveOutput', 'off');

save_system(mdl, mdlPath);
if ~opts.open
    close_system(mdl, 0);
end

fprintf('\nModel written to %s\n', mdlPath);
fprintf('Run it with:  out = sim(''%s'');\n', mdl);
end
