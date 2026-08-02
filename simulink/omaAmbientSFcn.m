function omaAmbientSFcn(block)
%OMAAMBIENTSFCN Level-2 MATLAB S-Function: white-noise ambient excitation.
%
%   Generates an independent zero-mean Gaussian force at every DOF, which is
%   the standard idealisation of ambient loading (wind, traffic,
%   microtremors) in OMA. The white-noise assumption matters: SSI identifies
%   the correct modal parameters only when the excitation is broadband
%   relative to the modes of interest. Narrow-band excitation shows up as
%   spurious "modes" at the excitation frequency.
%
%   PORTS
%     Output 1  f  (nDof x 1)  force vector
%
%   DIALOG PARAMETERS
%     1  nDof      number of DOFs
%     2  forceStd  standard deviation [N]
%     3  sampleTime [s]
%     4  seed      RNG seed, for reproducible runs
%
%   See also OMASTRUCTURESFCN, OMA.SIM.SIMULATEAMBIENT.

%   SPDX-License-Identifier: GPL-3.0-or-later

setup(block);
end

% ===========================================================================
function setup(block)

block.NumDialogPrms = 4;
block.DialogPrmsTunable = repmat({'Nontunable'}, 1, 4);

nDof = block.DialogPrm(1).Data;
Ts   = block.DialogPrm(3).Data;

block.NumInputPorts  = 0;
block.NumOutputPorts = 1;

block.SetPreCompOutPortInfoToDynamic;
block.OutputPort(1).Dimensions   = nDof;
block.OutputPort(1).DatatypeID   = 0;
block.OutputPort(1).Complexity   = 'Real';
block.OutputPort(1).SamplingMode = 'Sample';

block.SampleTimes = [Ts 0];
block.SimStateCompliance = 'HasNoSimState';

block.RegBlockMethod('PostPropagationSetup', @doPostPropSetup);
block.RegBlockMethod('InitializeConditions', @initConditions);
block.RegBlockMethod('Outputs',              @outputs);
block.RegBlockMethod('Update',               @update);
end

function doPostPropSetup(block)
nDof = block.DialogPrm(1).Data;
block.NumDworks = 1;
block.Dwork(1).Name            = 'f';
block.Dwork(1).Dimensions      = nDof;
block.Dwork(1).DatatypeID      = 0;
block.Dwork(1).Complexity      = 'Real';
block.Dwork(1).UsedAsDiscState = true;
end

function initConditions(block)
seed = block.DialogPrm(4).Data;
rng(seed);
nDof     = block.DialogPrm(1).Data;
forceStd = block.DialogPrm(2).Data;
block.Dwork(1).Data = forceStd * randn(nDof, 1);
end

function outputs(block)
block.OutputPort(1).Data = block.Dwork(1).Data;
end

function update(block)
nDof     = block.DialogPrm(1).Data;
forceStd = block.DialogPrm(2).Data;
block.Dwork(1).Data = forceStd * randn(nDof, 1);
end
