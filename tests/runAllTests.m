function results = runAllTests(varargin)
%RUNALLTESTS Run the full MATLAB test suite for the pyOMA port.
%
%   RESULTS = runAllTests() runs every test and prints a summary.
%   RESULTS = runAllTests('verbose') prints per-test detail.
%   RESULTS = runAllTests('filter', 'ssiCov') runs only matching tests.
%
%   The suite has two layers:
%     tHelpers          unit tests of the numerical helpers, mostly against
%                       analytic values (MAC of orthogonal shapes is 0, a
%                       real mode has zero MPD, LQ reconstructs the matrix)
%     tIdentification   end-to-end tests: each method is run on a synthetic
%                       shear frame whose modal parameters are known exactly,
%                       and the identified modes are paired and compared
%
%   Runtime is roughly 1-3 minutes, dominated by the multi-order
%   identifications in tIdentification.
%
%   See also RUNTESTS, MATLAB.UNITTEST.TESTSUITE.

%   SPDX-License-Identifier: GPL-3.0-or-later

thisDir = fileparts(mfilename('fullpath'));
rootDir = fileparts(thisDir);
addpath(genpath(rootDir));

p = inputParser;
p.addOptional('mode', '', @(s) ischar(s) || isstring(s));
p.addParameter('filter', '', @(s) ischar(s) || isstring(s));
p.parse(varargin{:});

import matlab.unittest.TestSuite
import matlab.unittest.TestRunner
import matlab.unittest.plugins.TestReportPlugin

suite = TestSuite.fromFolder(thisDir);

if ~isempty(p.Results.filter)
    keep = contains({suite.Name}, p.Results.filter, 'IgnoreCase', true);
    suite = suite(keep);
    fprintf('Filtered to %d tests matching "%s".\n', numel(suite), p.Results.filter);
end

if strcmpi(p.Results.mode, 'verbose')
    runner = TestRunner.withTextOutput('OutputDetail', 'Detailed');
else
    runner = TestRunner.withTextOutput();
end

fprintf('\nRunning %d tests...\n\n', numel(suite));
tStart = tic;
results = runner.run(suite);
elapsed = toc(tStart);

nPass = nnz([results.Passed]);
nFail = nnz([results.Failed]);
nSkip = nnz([results.Incomplete]);

fprintf('\n%s\n', repmat('=', 1, 70));
fprintf('  %d passed, %d failed, %d skipped   (%.1f s)\n', nPass, nFail, nSkip, elapsed);
fprintf('%s\n', repmat('=', 1, 70));

if nFail > 0
    fprintf('\nFailed tests:\n');
    for k = find([results.Failed])
        fprintf('  - %s\n', results(k).Name);
    end
end

if nargout == 0
    clear results
end
end
