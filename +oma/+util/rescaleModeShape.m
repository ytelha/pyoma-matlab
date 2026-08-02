function modeshape = rescaleModeShape(modeshape, rotateOnly)
%RESCALEMODESHAPE Normalise / rotate a complex mode shape in the complex plane.
%
%   PHI = oma.util.rescaleModeShape(PHI) divides the mode shape by its
%   largest-magnitude component, so that component becomes exactly 1+0i (unit
%   modal displacement). This both rotates and rescales.
%
%   PHI = oma.util.rescaleModeShape(PHI, true) rotates only: the shape is
%   multiplied by exp(-1i*alpha) where alpha is the phase angle of the
%   largest-magnitude component (Doehler 2013, Appendix C2). Magnitudes are
%   preserved.
%
%   The absolute scale of OMA mode shapes is arbitrary, so this is purely a
%   convention that makes shapes from different orders/methods comparable.
%
%   Port of pyOMA.core.ModalBase.ModalBase.rescale_mode_shape.

%   SPDX-License-Identifier: GPL-3.0-or-later

if nargin < 2 || isempty(rotateOnly); rotateOnly = false; end

[~, k] = max(abs(modeshape));

if rotateOnly
    alpha = angle(modeshape(k));
    modeshape = modeshape * exp(-1i * alpha);
else
    modeshape = modeshape / modeshape(k);
end
end
