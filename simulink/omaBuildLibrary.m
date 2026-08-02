function libPath = omaBuildLibrary(outDir)
%OMABUILDLIBRARY Create the omalib Simulink block library.
%
%   LIBPATH = omaBuildLibrary() writes omalib.slx next to this file.
%   LIBPATH = omaBuildLibrary(OUTDIR) writes it to OUTDIR.
%
%   The library is generated programmatically rather than shipped as a
%   binary, so it is diffable, reviewable in a pull request, and always in
%   sync with the S-function sources it wraps.
%
%   BLOCKS
%     Structure Model     MDOF structural plant (omaStructureSFcn)
%     Ambient Excitation  band-limited white-noise force generator
%     Online SSI          streaming SSI-cov identification (omaOnlineSSISFcn)
%     Mode Tracker        associates modes across windows (omaModeTrackerSFcn)
%     Mode Display        scope-friendly formatting of the mode vectors
%
%   After building, add the containing folder to the MATLAB path and the
%   blocks appear under "pyOMA Toolbox" in the Simulink Library Browser
%   (the slblocks.m in this folder registers them).
%
%   Example
%       addpath(genpath(fullfile(pwd, 'matlab')));
%       omaBuildLibrary();
%       omalib      % opens the library
%
%   See also OMABUILDSTRUCTUREMODEL, OMABUILDONLINEMODEL.

%   SPDX-License-Identifier: GPL-3.0-or-later

if nargin < 1 || isempty(outDir)
    outDir = fileparts(mfilename('fullpath'));
end

libName = 'omalib';
libPath = fullfile(outDir, [libName '.slx']);

% start clean
close_system(libName, 0);                                       %#ok<*NASGU>
if exist(libPath, 'file'); delete(libPath); end

new_system(libName, 'Library');
open_system(libName);
set_param(libName, 'Lock', 'off');

y = 40; dy = 90;

% -- Structure Model ---------------------------------------------------
b = [libName '/Structure' newline 'Model'];
add_block('built-in/S-Function', b, ...
    'FunctionName', 'omaStructureSFcn', ...
    'Parameters',   'sys, Ts', ...
    'Position',     [60 y 200 y+50]);
setDescription(b, [ ...
    'Discrete-time MDOF structural plant.' newline newline ...
    'Input : excitation force vector (nDof x 1)' newline ...
    'Output: measured response (nOut x 1)' newline newline ...
    'Parameters:' newline ...
    '  sys - struct from oma.sim.shearFrame' newline ...
    '  Ts  - sample time [s]']);
y = y + dy;

% -- Ambient Excitation ------------------------------------------------
b = [libName '/Ambient' newline 'Excitation'];
add_block('built-in/S-Function', b, ...
    'FunctionName', 'omaAmbientSFcn', ...
    'Parameters',   'nDof, forceStd, Ts, seed', ...
    'Position',     [60 y 200 y+50]);
setDescription(b, [ ...
    'Gaussian white-noise excitation, one independent channel per DOF.' newline newline ...
    'Output: force vector (nDof x 1)' newline newline ...
    'Parameters:' newline ...
    '  nDof     - number of DOFs' newline ...
    '  forceStd - standard deviation [N]' newline ...
    '  Ts       - sample time [s]' newline ...
    '  seed     - RNG seed (reproducibility)']);
y = y + dy;

% -- Online SSI --------------------------------------------------------
b = [libName '/Online SSI'];
add_block('built-in/S-Function', b, ...
    'FunctionName', 'omaOnlineSSISFcn', ...
    'Parameters', ['nChannels, windowSamples, updateSamples, mLags, order, ' ...
                   'refChannels, maxModes, fMinMax, zetaMinMax, Ts'], ...
    'Position',   [60 y 200 y+70]);
setDescription(b, [ ...
    'Streaming covariance-driven SSI identification.' newline newline ...
    'Buffers the response and re-identifies every updateSamples steps.' newline newline ...
    'Input : response sample (nChannels x 1)' newline ...
    'Output: [freq; zeta; valid; nModes]' newline newline ...
    'See help omaOnlineSSISFcn for all parameters.']);
y = y + dy;

% -- Mode Tracker ------------------------------------------------------
b = [libName '/Mode' newline 'Tracker'];
add_block('built-in/S-Function', b, ...
    'FunctionName', 'omaModeTrackerSFcn', ...
    'Parameters',   'maxModes, nTracks, freqTol, Ts', ...
    'Position',     [60 y 200 y+60]);
setDescription(b, [ ...
    'Associates the modes of successive identification windows into' newline ...
    'persistent tracks, so a scope shows continuous frequency traces' newline ...
    'instead of a jumping unordered list.' newline newline ...
    'Inputs : freq, zeta, valid (each maxModes x 1)' newline ...
    'Outputs: trackFreq, trackZeta (each nTracks x 1)']);

set_param(libName, 'Lock', 'on');
save_system(libName, libPath);
close_system(libName, 0);

fprintf('Block library written to %s\n', libPath);
end

% ---------------------------------------------------------------------------
function setDescription(blk, txt)
try
    set_param(blk, 'AttributesFormatString', '');
    set_param(blk, 'Description', txt);
catch
    % Description is cosmetic; never fail the build over it.
end
end
