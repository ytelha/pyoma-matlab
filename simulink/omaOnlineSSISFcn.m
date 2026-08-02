function omaOnlineSSISFcn(block)
%OMAONLINESSISFCN Level-2 MATLAB S-Function: streaming SSI-cov identification.
%
%   A Simulink block that buffers incoming response samples and re-runs a
%   covariance-driven SSI identification every UPDATESAMPLES steps, emitting
%   the current natural frequencies, damping ratios and a validity flag.
%
%   PORTS
%     Input  1  y        (nChannels x 1) response sample
%     Output 1  freq     (maxModes x 1) natural frequencies [Hz], 0-padded
%     Output 2  zeta     (maxModes x 1) damping ratios [%], 0-padded
%     Output 3  valid    (maxModes x 1) 1 where the entry is meaningful
%     Output 4  nModes   (1 x 1) number of valid modes
%
%   DIALOG PARAMETERS (in order)
%     1  nChannels      number of input channels
%     2  windowSamples  ring-buffer length (the identification window)
%     3  updateSamples  samples between identifications
%     4  mLags          correlation lags
%     5  order          model order
%     6  refChannels    1-based reference channel vector
%     7  maxModes       output vector width
%     8  fMinMax        [fMin fMax] accepted band [Hz]
%     9  zetaMinMax     [zMin zMax] accepted damping band [%]
%    10  sampleTime     block sample time [s]
%
%   WHY A LEVEL-2 S-FUNCTION RATHER THAN A MATLAB FUNCTION BLOCK
%   ------------------------------------------------------------
%   S-functions execute interpreted, so the block can call the full toolbox
%   (SVD-based identification with data-dependent branching) without the
%   fixed-size and language-subset restrictions that MATLAB Coder imposes.
%   The trade-off is that this block cannot be compiled for deployment; for
%   that, use the code-generation-ready kernel OMA.ONLINE.SSISTEP inside a
%   MATLAB Function block with all sizes fixed.
%
%   The block does no work on most time steps -- it only appends to the ring
%   buffer -- so the average cost is (identification cost / updateSamples).
%
%   See also OMA.ONLINE.SSISTEP, OMABUILDONLINEMODEL, OMAMODETRACKERSFCN.

%   SPDX-License-Identifier: GPL-3.0-or-later

setup(block);
end

% ===========================================================================
function setup(block)

block.NumDialogPrms  = 10;
block.DialogPrmsTunable = repmat({'Nontunable'}, 1, 10);

nChannels = block.DialogPrm(1).Data;
maxModes  = block.DialogPrm(7).Data;
Ts        = block.DialogPrm(10).Data;

block.NumInputPorts  = 1;
block.NumOutputPorts = 4;

block.SetPreCompInpPortInfoToDynamic;
block.SetPreCompOutPortInfoToDynamic;

block.InputPort(1).Dimensions        = nChannels;
block.InputPort(1).DatatypeID        = 0;      % double
block.InputPort(1).Complexity        = 'Real';
block.InputPort(1).DirectFeedthrough = true;

block.OutputPort(1).Dimensions = maxModes;   % freq
block.OutputPort(2).Dimensions = maxModes;   % zeta
block.OutputPort(3).Dimensions = maxModes;   % valid
block.OutputPort(4).Dimensions = 1;          % nModes
for k = 1:4
    block.OutputPort(k).DatatypeID = 0;
    block.OutputPort(k).Complexity = 'Real';
    block.OutputPort(k).SamplingMode = 'Sample';
end

block.SampleTimes = [Ts 0];
block.SimStateCompliance = 'HasNoSimState';

block.RegBlockMethod('PostPropagationSetup', @doPostPropSetup);
block.RegBlockMethod('InitializeConditions', @initConditions);
block.RegBlockMethod('Outputs',              @outputs);
block.RegBlockMethod('Update',               @update);
end

% ===========================================================================
function doPostPropSetup(block)
nChannels     = block.DialogPrm(1).Data;
windowSamples = block.DialogPrm(2).Data;
maxModes      = block.DialogPrm(7).Data;

block.NumDworks = 6;

% 1: ring buffer (windowSamples x nChannels), stored flat
block.Dwork(1).Name            = 'buffer';
block.Dwork(1).Dimensions      = windowSamples * nChannels;
block.Dwork(1).DatatypeID      = 0;
block.Dwork(1).Complexity      = 'Real';
block.Dwork(1).UsedAsDiscState = true;

% 2: write pointer (1-based index of the NEXT slot)
block.Dwork(2).Name            = 'ptr';
block.Dwork(2).Dimensions      = 1;
block.Dwork(2).DatatypeID      = 0;
block.Dwork(2).Complexity      = 'Real';
block.Dwork(2).UsedAsDiscState = true;

% 3: number of samples written so far (saturates at windowSamples)
block.Dwork(3).Name            = 'filled';
block.Dwork(3).Dimensions      = 1;
block.Dwork(3).DatatypeID      = 0;
block.Dwork(3).Complexity      = 'Real';
block.Dwork(3).UsedAsDiscState = true;

% 4-6: last identification result, held between updates
block.Dwork(4).Name            = 'lastFreq';
block.Dwork(4).Dimensions      = maxModes;
block.Dwork(4).DatatypeID      = 0;
block.Dwork(4).Complexity      = 'Real';
block.Dwork(4).UsedAsDiscState = true;

block.Dwork(5).Name            = 'lastZeta';
block.Dwork(5).Dimensions      = maxModes;
block.Dwork(5).DatatypeID      = 0;
block.Dwork(5).Complexity      = 'Real';
block.Dwork(5).UsedAsDiscState = true;

block.Dwork(6).Name            = 'lastN';
block.Dwork(6).Dimensions      = 1;
block.Dwork(6).DatatypeID      = 0;
block.Dwork(6).Complexity      = 'Real';
block.Dwork(6).UsedAsDiscState = true;
end

% ===========================================================================
function initConditions(block)
for k = 1:6
    block.Dwork(k).Data = zeros(size(block.Dwork(k).Data));
end
block.Dwork(2).Data = 1;   % write pointer starts at slot 1
end

% ===========================================================================
function outputs(block)
maxModes = block.DialogPrm(7).Data;

f = block.Dwork(4).Data;
z = block.Dwork(5).Data;
n = block.Dwork(6).Data;

valid = zeros(maxModes, 1);
if n > 0
    valid(1:min(n, maxModes)) = 1;
end

block.OutputPort(1).Data = f;
block.OutputPort(2).Data = z;
block.OutputPort(3).Data = valid;
block.OutputPort(4).Data = n;
end

% ===========================================================================
function update(block)

nChannels     = block.DialogPrm(1).Data;
windowSamples = block.DialogPrm(2).Data;
updateSamples = block.DialogPrm(3).Data;
mLags         = block.DialogPrm(4).Data;
order         = block.DialogPrm(5).Data;
refChannels   = block.DialogPrm(6).Data;
maxModes      = block.DialogPrm(7).Data;
fMinMax       = block.DialogPrm(8).Data;
zetaMinMax    = block.DialogPrm(9).Data;
Ts            = block.DialogPrm(10).Data;

% ---- append the new sample to the ring buffer ------------------------
buf = reshape(block.Dwork(1).Data, windowSamples, nChannels);
ptr = block.Dwork(2).Data;
filled = block.Dwork(3).Data;

buf(ptr, :) = block.InputPort(1).Data(:).';

ptr = ptr + 1;
if ptr > windowSamples; ptr = 1; end
filled = min(filled + 1, windowSamples);

block.Dwork(1).Data = buf(:);
block.Dwork(2).Data = ptr;
block.Dwork(3).Data = filled;

% ---- only identify once the buffer is full and it is time ------------
if filled < windowSamples
    return
end

sampleCount = round(block.CurrentTime / Ts);
if mod(sampleCount, updateSamples) ~= 0
    return
end

% unwrap the ring buffer into chronological order
if ptr == 1
    window = buf;
else
    window = [buf(ptr:end, :); buf(1:ptr-1, :)];
end

p = struct( ...
    'mLags',          mLags, ...
    'order',          order, ...
    'refChannels',    refChannels(:), ...
    'maxModes',       maxModes, ...
    'fMin',           fMinMax(1), ...
    'fMax',           fMinMax(2), ...
    'zetaMin',        zetaMinMax(1), ...
    'zetaMax',        zetaMinMax(2), ...
    'detrend',        true, ...
    'integrateAccel', true);

fs = 1 / Ts;

try
    [f, z, ~, n] = oma.online.ssiStep(window, fs, p);
catch err
    % A streaming block must never abort the simulation.
    warning('oma:online:ssiStepFailed', ...
        'SSI step failed at t = %g s: %s', block.CurrentTime, err.message);
    f = zeros(maxModes, 1); z = zeros(maxModes, 1); n = 0;
end

block.Dwork(4).Data = f;
block.Dwork(5).Data = z;
block.Dwork(6).Data = n;
end
