function omaStructureSFcn(block)
%OMASTRUCTURESFCN Level-2 MATLAB S-Function: discrete-time structural model.
%
%   Simulates a linear MDOF structure  x[k+1] = Ad x[k] + Bd f[k],
%   y[k] = C x[k] + D f[k], where Ad and Bd are the EXACT zero-order-hold
%   discretisation of the continuous model produced by OMA.SIM.SHEARFRAME.
%
%   PORTS
%     Input  1  f  (nDof x 1)    excitation force at every DOF
%     Output 1  y  (nOut x 1)    measured response (acc/vel/disp)
%
%   DIALOG PARAMETERS
%     1  sys         struct from OMA.SIM.SHEARFRAME
%     2  sampleTime  [s]
%
%   Because the excitation is a sampled sequence held constant over each
%   step, the ZOH discretisation is exact rather than approximate -- no
%   solver-induced numerical damping contaminates the identified damping
%   ratios, which is precisely what would happen with a variable-step solver.
%
%   See also OMA.SIM.SHEARFRAME, OMABUILDSTRUCTUREMODEL.

%   SPDX-License-Identifier: GPL-3.0-or-later

setup(block);
end

% ===========================================================================
function setup(block)

block.NumDialogPrms = 2;
block.DialogPrmsTunable = {'Nontunable', 'Nontunable'};

sys = block.DialogPrm(1).Data;
Ts  = block.DialogPrm(2).Data;

nDof = sys.nDof;
nOut = size(sys.Cout, 1);

block.NumInputPorts  = 1;
block.NumOutputPorts = 1;

block.SetPreCompInpPortInfoToDynamic;
block.SetPreCompOutPortInfoToDynamic;

block.InputPort(1).Dimensions        = nDof;
block.InputPort(1).DatatypeID        = 0;
block.InputPort(1).Complexity        = 'Real';
block.InputPort(1).DirectFeedthrough = true;   % D is non-zero for 'acc'

block.OutputPort(1).Dimensions   = nOut;
block.OutputPort(1).DatatypeID   = 0;
block.OutputPort(1).Complexity   = 'Real';
block.OutputPort(1).SamplingMode = 'Sample';

block.SampleTimes = [Ts 0];
block.SimStateCompliance = 'DefaultSimState';

block.RegBlockMethod('PostPropagationSetup', @doPostPropSetup);
block.RegBlockMethod('InitializeConditions', @initConditions);
block.RegBlockMethod('Outputs',              @outputs);
block.RegBlockMethod('Update',               @update);
end

% ===========================================================================
function doPostPropSetup(block)
sys = block.DialogPrm(1).Data;
nx = size(sys.A, 1);

block.NumDworks = 1;
block.Dwork(1).Name            = 'x';
block.Dwork(1).Dimensions      = nx;
block.Dwork(1).DatatypeID      = 0;
block.Dwork(1).Complexity      = 'Real';
block.Dwork(1).UsedAsDiscState = true;
end

% ===========================================================================
function initConditions(block)
block.Dwork(1).Data = zeros(size(block.Dwork(1).Data));
end

% ===========================================================================
function outputs(block)
sys = block.DialogPrm(1).Data;
x = block.Dwork(1).Data;
f = block.InputPort(1).Data(:);
block.OutputPort(1).Data = sys.Cout * x + sys.D * f;
end

% ===========================================================================
function update(block)
sys = block.DialogPrm(1).Data;
Ts  = block.DialogPrm(2).Data;

persistent AdCache BdCache keyCache
key = [Ts, sys.nDof, sum(sys.A(:)), sum(sys.B(:))];
if isempty(keyCache) || ~isequal(key, keyCache)
    nx   = size(sys.A, 1);
    nDof = sys.nDof;
    % Van Loan block-matrix exponential gives the exact ZOH pair
    Eaug = expm([sys.A, sys.B; zeros(nDof, nx + nDof)] * Ts);
    AdCache = Eaug(1:nx, 1:nx);
    BdCache = Eaug(1:nx, nx+1:end);
    keyCache = key;
end

x = block.Dwork(1).Data;
f = block.InputPort(1).Data(:);
block.Dwork(1).Data = AdCache * x + BdCache * f;
end
