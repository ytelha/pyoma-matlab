function sys = shearFrame(opts)
%SHEARFRAME N-storey shear-frame model with known analytic modal properties.
%
%   SYS = oma.sim.shearFrame() builds a default 6-storey frame.
%   SYS = oma.sim.shearFrame('nDof', 8, 'mass', 1000, 'stiffness', 4e6, ...
%                            'dampingRatios', [0.01 0.015]) customises it.
%
%   Returns a struct with
%     M, K, C          (n x n) mass, stiffness and damping matrices
%     A, B, Cout, D    continuous state-space matrices (see below)
%     freqs            undamped natural frequencies [Hz]        (ground truth)
%     dampingRatios    modal damping ratios [% of critical]     (ground truth)
%     modeShapes       (n x n) mass-normalised real mode shapes (ground truth)
%     nDof             number of degrees of freedom
%
%   MODEL
%   -----
%   A lumped-mass shear frame: each storey has mass m and is connected to the
%   next by a shear spring k. Mass is diagonal; stiffness is tridiagonal with
%   2k on the interior diagonal, k on the top storey, and -k off-diagonal.
%   This is the canonical OMA test structure -- the modes are well separated,
%   real, and known in closed form, so any identification error is
%   unambiguous.
%
%   DAMPING
%   -------
%   Rayleigh damping C = alpha*M + beta*K is fitted to the two target modal
%   damping ratios in 'dampingRatios' at the first and last mode. If a single
%   value is given, mass-proportional damping is used. Rayleigh damping is
%   classical, so the damped mode shapes stay real and the ground-truth
%   damping of every mode is computable exactly (returned in the struct).
%
%   STATE-SPACE FORM (continuous time)
%     x = [q; qdot]
%     xdot = A x + B f      A = [0 I; -M\K, -M\C],   B = [0; inv(M)]
%     y    = Cout x + D f
%
%   The output matrix is built from 'outputType':
%     'acc'  (default) accelerations   Cout = [-M\K, -M\C],  D = inv(M)
%     'vel'  velocities                Cout = [0, I],        D = 0
%     'disp' displacements             Cout = [I, 0],        D = 0
%
%   Use OMA.SIM.SIMULATEAMBIENT to excite this system with band-limited noise
%   and produce a synthetic measurement record.
%
%   Example
%       sys = oma.sim.shearFrame('nDof', 6);
%       disp(sys.freqs.')       % 1.03  3.05  4.90  6.50  7.78  8.67 Hz
%
%   See also OMA.SIM.SIMULATEAMBIENT, OMA.SIM.BUILDSTRUCTUREMODEL.

%   SPDX-License-Identifier: GPL-3.0-or-later

arguments
    opts.nDof          (1,1) double {mustBeInteger, mustBePositive} = 6
    opts.mass                double = 1000        % [kg] scalar or (n x 1)
    opts.stiffness           double = 4e6         % [N/m] scalar or (n x 1)
    opts.dampingRatios       double = [0.01 0.02] % fractions, not percent
    opts.outputType          char   = 'acc'
    opts.outputDofs          double = []          % default: all DOFs
end

n = opts.nDof;

% ---- mass matrix ---------------------------------------------------------
m = opts.mass;
if isscalar(m); m = repmat(m, n, 1); end
M = diag(m(:));

% ---- stiffness matrix (tridiagonal shear frame) --------------------------
k = opts.stiffness;
if isscalar(k); k = repmat(k, n, 1); end
k = k(:);

K = zeros(n);
for i = 1:n
    K(i, i) = K(i, i) + k(i);
    if i < n
        K(i, i)     = K(i, i) + k(i+1);
        K(i, i+1)   = -k(i+1);
        K(i+1, i)   = -k(i+1);
    end
end

% ---- undamped modal analysis (ground truth) ------------------------------
[Phi, Lam] = eig(K, M);
omega = sqrt(diag(Lam));
[omega, srt] = sort(omega);
Phi = Phi(:, srt);

% mass-normalise:  Phi' M Phi = I
for j = 1:n
    Phi(:, j) = Phi(:, j) / sqrt(Phi(:, j).' * M * Phi(:, j));
end
% sign convention: make the largest component positive
for j = 1:n
    [~, imax] = max(abs(Phi(:, j)));
    if Phi(imax, j) < 0; Phi(:, j) = -Phi(:, j); end
end

freqs = omega / (2*pi);

% ---- Rayleigh damping fitted to the target ratios ------------------------
zr = opts.dampingRatios(:);
if isscalar(zr)
    alpha = 2 * zr * omega(1);
    beta  = 0;
else
    w1 = omega(1); w2 = omega(end);
    z1 = zr(1);    z2 = zr(min(2, numel(zr)));
    % [1/(2w1)  w1/2; 1/(2w2)  w2/2] * [alpha; beta] = [z1; z2]
    Amat = [1/(2*w1), w1/2; 1/(2*w2), w2/2];
    ab = Amat \ [z1; z2];
    alpha = ab(1); beta = ab(2);
end
C = alpha * M + beta * K;

% exact modal damping of every mode under this Rayleigh model
zeta = 0.5 * (alpha ./ omega + beta * omega);

% ---- continuous state-space ---------------------------------------------
Minv = inv(M);
Z = zeros(n); I = eye(n);

A = [Z, I; -(M\K), -(M\C)];
B = [Z; Minv];

outDofs = opts.outputDofs;
if isempty(outDofs); outDofs = 1:n; end
Sel = I(outDofs, :);

switch lower(opts.outputType)
    case 'acc'
        Cout = [-Sel*(M\K), -Sel*(M\C)];
        D    = Sel * Minv;
    case 'vel'
        Cout = [zeros(numel(outDofs), n), Sel];
        D    = zeros(numel(outDofs), n);
    case 'disp'
        Cout = [Sel, zeros(numel(outDofs), n)];
        D    = zeros(numel(outDofs), n);
    otherwise
        error('oma:sim:shearFrame:badOutput', ...
            'outputType must be ''acc'', ''vel'' or ''disp''.');
end

sys = struct( ...
    'nDof',           n, ...
    'M',              M, ...
    'K',              K, ...
    'C',              C, ...
    'A',              A, ...
    'B',              B, ...
    'Cout',           Cout, ...
    'D',              D, ...
    'freqs',          freqs, ...
    'omega',          omega, ...
    'dampingRatios',  zeta * 100, ...   % [%] to match the toolbox convention
    'modeShapes',     Phi, ...
    'rayleigh',       [alpha, beta], ...
    'outputType',     opts.outputType, ...
    'outputDofs',     outDofs(:).');
end
