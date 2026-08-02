function omaModeTrackerSFcn(block)
%OMAMODETRACKERSFCN Level-2 MATLAB S-Function: continuous mode tracking.
%
%   The Online SSI block emits an unordered, variable-length list of modes
%   that changes from window to window. Plotting that directly gives a mess
%   of jumping traces. This block assigns each newly identified mode to a
%   persistent SLOT, so slot 1 always carries the same physical mode and a
%   scope shows smooth frequency and damping histories -- which is what a
%   long-term monitoring system actually needs.
%
%   PORTS
%     Input  1  freq       (maxModes x 1)
%     Input  2  zeta       (maxModes x 1)
%     Input  3  valid      (maxModes x 1)
%     Output 1  trackFreq  (nTracks x 1)  NaN where the slot is empty
%     Output 2  trackZeta  (nTracks x 1)
%     Output 3  trackAge   (nTracks x 1)  windows since the slot was updated
%
%   DIALOG PARAMETERS
%     1  maxModes    width of the input vectors
%     2  nTracks     number of persistent slots
%     3  freqTol     relative frequency tolerance for a match (e.g. 0.03)
%     4  sampleTime  [s]
%
%   NOTE: this block matches on FREQUENCY only, because mode shapes are not
%   carried on the signal lines. For shape-aware tracking (which is what you
%   want when two modes are close together) run OMA.ONLINE.TRACKMODES on the
%   logged results after the simulation, or extend the Online SSI block to
%   output the shapes as well.
%
%   See also OMA.ONLINE.TRACKMODES, OMAONLINESSISFCN.

%   SPDX-License-Identifier: GPL-3.0-or-later

setup(block);
end

% ===========================================================================
function setup(block)

block.NumDialogPrms = 4;
block.DialogPrmsTunable = repmat({'Nontunable'}, 1, 4);

maxModes = block.DialogPrm(1).Data;
nTracks  = block.DialogPrm(2).Data;
Ts       = block.DialogPrm(4).Data;

block.NumInputPorts  = 3;
block.NumOutputPorts = 3;

block.SetPreCompInpPortInfoToDynamic;
block.SetPreCompOutPortInfoToDynamic;

for k = 1:3
    block.InputPort(k).Dimensions        = maxModes;
    block.InputPort(k).DatatypeID        = 0;
    block.InputPort(k).Complexity        = 'Real';
    block.InputPort(k).DirectFeedthrough = true;
end
for k = 1:3
    block.OutputPort(k).Dimensions   = nTracks;
    block.OutputPort(k).DatatypeID   = 0;
    block.OutputPort(k).Complexity   = 'Real';
    block.OutputPort(k).SamplingMode = 'Sample';
end

block.SampleTimes = [Ts 0];
block.SimStateCompliance = 'HasNoSimState';

block.RegBlockMethod('PostPropagationSetup', @doPostPropSetup);
block.RegBlockMethod('InitializeConditions', @initConditions);
block.RegBlockMethod('Outputs',              @outputs);
block.RegBlockMethod('Update',               @update);
end

function doPostPropSetup(block)
nTracks = block.DialogPrm(2).Data;
block.NumDworks = 3;
names = {'trackFreq', 'trackZeta', 'trackAge'};
for k = 1:3
    block.Dwork(k).Name            = names{k};
    block.Dwork(k).Dimensions      = nTracks;
    block.Dwork(k).DatatypeID      = 0;
    block.Dwork(k).Complexity      = 'Real';
    block.Dwork(k).UsedAsDiscState = true;
end
end

function initConditions(block)
nTracks = block.DialogPrm(2).Data;
block.Dwork(1).Data = nan(nTracks, 1);
block.Dwork(2).Data = nan(nTracks, 1);
block.Dwork(3).Data = zeros(nTracks, 1);
end

function outputs(block)
block.OutputPort(1).Data = block.Dwork(1).Data;
block.OutputPort(2).Data = block.Dwork(2).Data;
block.OutputPort(3).Data = block.Dwork(3).Data;
end

function update(block)
nTracks = block.DialogPrm(2).Data;
freqTol = block.DialogPrm(3).Data;

f     = block.InputPort(1).Data(:);
z     = block.InputPort(2).Data(:);
valid = block.InputPort(3).Data(:) > 0.5;

newF = f(valid);
newZ = z(valid);

tF = block.Dwork(1).Data;
tZ = block.Dwork(2).Data;
tA = block.Dwork(3).Data;

if isempty(newF)
    block.Dwork(3).Data = tA + 1;
    return
end

usedTrack = false(nTracks, 1);
usedNew   = false(numel(newF), 1);

% --- greedy nearest-frequency assignment, closest first ---------------
occupied = find(~isnan(tF));
if ~isempty(occupied)
    D = abs(newF - tF(occupied).') ./ max(tF(occupied).', eps);
    D(D >= freqTol) = inf;
    while true
        [best, lin] = min(D(:));
        if ~isfinite(best); break; end
        [i, jj] = ind2sub(size(D), lin);
        j = occupied(jj);

        tF(j) = newF(i);
        tZ(j) = newZ(i);
        tA(j) = 0;
        usedTrack(j) = true;
        usedNew(i)   = true;

        D(i, :)  = inf;
        D(:, jj) = inf;
    end
end

% --- unmatched modes claim free slots, lowest frequency first ---------
freeSlots = find(isnan(tF) | (~usedTrack & tA > 10));
leftovers = find(~usedNew);
[~, ord] = sort(newF(leftovers));
leftovers = leftovers(ord);

for k = 1:min(numel(freeSlots), numel(leftovers))
    j = freeSlots(k);
    i = leftovers(k);
    tF(j) = newF(i);
    tZ(j) = newZ(i);
    tA(j) = 0;
    usedTrack(j) = true;
end

% --- age the slots that were not refreshed ----------------------------
tA(~usedTrack) = tA(~usedTrack) + 1;

block.Dwork(1).Data = tF;
block.Dwork(2).Data = tZ;
block.Dwork(3).Data = tA;
end
