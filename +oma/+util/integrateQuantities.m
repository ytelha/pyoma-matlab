function vec = integrateQuantities(vec, accelChannels, veloChannels, omega)
%INTEGRATEQUANTITIES Convert mixed accel/velo/disp mode shape to displacements.
%
%   PHI = oma.util.integrateQuantities(PHI, ACCELCH, VELOCH, OMEGA) rescales the
%   modal coordinates measured by accelerometers and velocimeters to modal
%   displacements, at the circular frequency OMEGA = 2*pi*f of the mode:
%
%       acceleration channels:  phi_i <- phi_i * (-1 / omega^2)   (phase +180 deg)
%       velocity channels:      phi_i <- phi_i * (1i / omega)     (phase  +90 deg)
%       displacement channels:  unchanged
%
%   ACCELCH and VELOCH are 1-based channel indices (logical masks are also
%   accepted). This makes shapes from heterogeneous sensor sets directly
%   comparable and is applied automatically inside every modalAnalysis method.
%
%   Port of pyOMA.core.ModalBase.ModalBase.integrate_quantities. NOTE that
%   pyOMA passes 0-based channel indices; oma.PreProcessSignals stores 1-based
%   indices, so no offset is required here.

%   SPDX-License-Identifier: GPL-3.0-or-later

if ~isempty(accelChannels)
    vec(accelChannels) = vec(accelChannels) * (-1 / omega^2);
end
if ~isempty(veloChannels)
    vec(veloChannels) = vec(veloChannels) * (1i / omega);
end
end
