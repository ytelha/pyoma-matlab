function blkStruct = slblocks
%SLBLOCKS Register the pyOMA block library with the Simulink Library Browser.
%
%   Placing this file on the MATLAB path makes the omalib blocks appear
%   under "pyOMA Toolbox" in the Library Browser. Build the library first:
%
%       omaBuildLibrary();
%
%   See also OMABUILDLIBRARY.

%   SPDX-License-Identifier: GPL-3.0-or-later

Browser.Library = 'omalib';
Browser.Name    = 'pyOMA Toolbox';
Browser.IsFlat  = 0;

blkStruct.Browser = Browser;
end
