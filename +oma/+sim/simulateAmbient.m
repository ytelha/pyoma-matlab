function [y, t, f] = simulateAmbient(sys, opts)
%SIMULATEAMBIENT Ambient (output-only) response of a structural model.
%
%   [Y, T] = oma.sim.simulateAmbient(SYS) excites the model returned by
%   OMA.SIM.SHEARFRAME with band-limited Gaussian white noise at every DOF
%   and integrates the response with an exact zero-order-hold discretisation.
%
%   [Y, T, F] = oma.sim.simulateAmbient(SYS, Name, Value, ...) also returns
%   the excitation. Options:
%     'samplingRate'  [Hz], default 100
%     'duration'      [s],  default 600
%     'forceStd'      excitation standard deviation [N], default 100
%     'forceDofs'     which DOFs are excited, default all
%     'noiseLevel'    additive measurement noise as a fraction of the
%                     response RMS, default 0.02 (2 %)
%     'seed'          RNG seed for reproducibility, default 0
%     'burnIn'        seconds discarded so the response is stationary,
%                     default 20
%
%   WHY ZERO-ORDER HOLD RATHER THAN ode45
%   -------------------------------------
%   The excitation is a sampled white-noise sequence held constant over each
%   step, so the ZOH discretisation
%
%       Ad = expm(A*dt),   Bd = A \ (Ad - I) * B
%
%   is EXACT for this input, not an approximation. A variable-step ODE solver
%   would both be slower and introduce numerical damping that biases the
%   very quantity OMA is trying to identify.
%
%   The returned Y is (nSamples x nOutputs) -- exactly the layout that
%   OMA.PREPROCESSSIGNALS expects.
%
%   Example
%       sys = oma.sim.shearFrame('nDof', 6);
%       [y, t] = oma.sim.simulateAmbient(sys, 'duration', 900);
%       prep = oma.PreProcessSignals(y, 100, 'refChannels', [1 4]);
%
%   See also OMA.SIM.SHEARFRAME, OMA.PREPROCESSSIGNALS.

%   SPDX-License-Identifier: GPL-3.0-or-later

arguments
    sys struct
    opts.samplingRate (1,1) double {mustBePositive} = 100
    opts.duration     (1,1) double {mustBePositive} = 600
    opts.forceStd     (1,1) double = 100
    opts.forceDofs          double = []
    opts.noiseLevel   (1,1) double = 0.02
    opts.seed         (1,1) double = 0
    opts.burnIn       (1,1) double = 20
end

fs = opts.samplingRate;
dt = 1 / fs;

nyq = fs / 2;
if max(sys.freqs) > 0.8 * nyq
    warning('oma:sim:simulateAmbient:aliasing', ...
        ['The highest mode (%.2f Hz) is above 80 %% of Nyquist (%.2f Hz). ', ...
         'Increase samplingRate or the top modes will be poorly identified.'], ...
        max(sys.freqs), nyq);
end

nBurn  = round(opts.burnIn * fs);
nKeep  = round(opts.duration * fs);
nTotal = nBurn + nKeep;

nDof = sys.nDof;
forceDofs = opts.forceDofs;
if isempty(forceDofs); forceDofs = 1:nDof; end

rng(opts.seed);

% ---- excitation ----------------------------------------------------------
f = zeros(nTotal, nDof);
f(:, forceDofs) = opts.forceStd * randn(nTotal, numel(forceDofs));

% ---- exact zero-order-hold discretisation --------------------------------
A = sys.A; B = sys.B;
nx = size(A, 1);

% Van Loan: expm([A B; 0 0]*dt) = [Ad Bd; 0 I]
Maug = [A, B; zeros(nDof, nx + nDof)] * dt;
Eaug = expm(Maug);
Ad = Eaug(1:nx, 1:nx);
Bd = Eaug(1:nx, nx+1:end);

% ---- time stepping -------------------------------------------------------
x = zeros(nx, 1);
nOut = size(sys.Cout, 1);
y = zeros(nTotal, nOut);

Cout = sys.Cout; D = sys.D;
for k = 1:nTotal
    y(k, :) = (Cout * x + D * f(k, :).').';
    x = Ad * x + Bd * f(k, :).';
end

% ---- drop the burn-in and add measurement noise --------------------------
y = y(nBurn+1:end, :);
f = f(nBurn+1:end, :);
t = (0:nKeep-1).' * dt;

if opts.noiseLevel > 0
    rmsY = sqrt(mean(y.^2, 1));
    y = y + opts.noiseLevel * rmsY .* randn(size(y));
end
end
