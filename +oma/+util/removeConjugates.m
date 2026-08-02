function varargout = removeConjugates(eigval, eigvecR, eigvecL, indsOnly)
%REMOVECONJUGATES Keep one pole per complex-conjugate pair; drop non-physical poles.
%
%   IDX = oma.util.removeConjugates(LAMBDA, [], [], true) returns the (sorted,
%   1-based) indices of the physical poles in LAMBDA.
%
%   [LAM, PHI] = oma.util.removeConjugates(LAMBDA, PHI) returns the reduced
%   eigenvalues and right eigenvectors (columns).
%
%   [LAM, PHIL, PHIR] = oma.util.removeConjugates(LAMBDA, PHIR, PHIL) also
%   reduces the left eigenvectors.
%
%   Three kinds of poles are discarded:
%     * overdamped / purely real poles      Im(lambda) == 0
%     * unstable / negatively damped poles  |lambda| > 1   (discrete time)
%     * the FIRST member of each conjugate pair; the second occurrence (which
%       for LAPACK output normally carries the negative imaginary part) is kept
%
%   Port of pyOMA.core.ModalBase.ModalBase.remove_conjugates. The comparison
%   uses a tolerance (ISCLOSE-equivalent) rather than exact equality so that
%   tiny floating-point imaginary residuals from different LAPACK builds are
%   handled identically.
%
%   See also OMA.MODALBASE.

%   SPDX-License-Identifier: GPL-3.0-or-later

if nargin < 2; eigvecR  = [];    end
if nargin < 3; eigvecL  = [];    end
if nargin < 4; indsOnly = false; end

eigval = eigval(:);
numVal = numel(eigval);

% numpy.isclose defaults
rtol = 1e-5;
atol = 1e-8;

drop = false(numVal, 1);

for i = 1:numVal
    thisVal     = eigval(i);
    thisConjVal = conj(thisVal);

    if abs(imag(thisVal)) <= atol + rtol * abs(0)          % isclose(imag, 0.0)
        drop(i) = true;                                    % overdamped, real pole
    elseif abs(thisVal) > 1
        drop(i) = true;                                    % unstable pole
    end

    % find the partner of the conjugate pair (searching forward only, as in pyOMA)
    for j = i+1:numVal
        if abs(eigval(j) - thisConjVal) <= atol + rtol * abs(thisConjVal)
            drop(j) = true;
            break
        end
    end
end

conjIndices = find(~drop);      % ascending, 1-based

if indsOnly
    varargout{1} = conjIndices;
    return
end

if isempty(eigvecL)
    varargout{1} = eigval(conjIndices);
    if ~isempty(eigvecR)
        varargout{2} = eigvecR(:, conjIndices);
    else
        varargout{2} = [];
    end
else
    varargout{1} = eigval(conjIndices);
    varargout{2} = eigvecL(:, conjIndices);
    varargout{3} = eigvecR(:, conjIndices);
end
end
