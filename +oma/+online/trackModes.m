function [tracks, state] = trackModes(f, zeta, phi, nModes, state, opts)
%TRACKMODES Associate newly identified modes with existing mode tracks.
%
%   [TRACKS, STATE] = oma.online.trackModes(F, ZETA, PHI, NMODES, STATE)
%   matches the modes just identified on one window against the tracks
%   accumulated so far, and returns the updated track table.
%
%   STATE is the persistent tracker state; pass [] on the first call.
%
%   MATCHING RULE
%   -------------
%   A new mode joins an existing track when BOTH
%       |f_new - f_track| / f_track  <  freqTol   (default 3 %)
%       MAC(phi_new, phi_track)      >  macTol    (default 0.8)
%   Candidates are resolved greedily by highest MAC. Unmatched new modes open
%   a new track; tracks not seen for 'maxMissed' consecutive windows are
%   retired.
%
%   Requiring shape agreement as well as frequency proximity is what keeps
%   two closely spaced modes from swapping tracks when one drifts -- a
%   frequency-only tracker will cross them over and silently corrupt a
%   long-term monitoring series.
%
%   TRACKS is a struct array with fields
%     id          integer track identifier
%     freq        latest frequency [Hz]
%     zeta        latest damping ratio [%]
%     shape       latest mode shape
%     freqHist    vector of all frequencies observed
%     zetaHist    vector of all damping ratios observed
%     timeHist    vector of update indices
%     nSeen       number of windows the track has appeared in
%     missed      consecutive windows since last seen
%     active      logical
%
%   See also OMA.ONLINE.SSISTEP, OMA.UTIL.CALCULATEMAC.

%   SPDX-License-Identifier: GPL-3.0-or-later

arguments
    f      double
    zeta   double
    phi    double
    nModes (1,1) double
    state
    opts.freqTol   (1,1) double = 0.03
    opts.macTol    (1,1) double = 0.80
    opts.maxMissed (1,1) double = 5
end

if isempty(state)
    state = struct('tracks', emptyTrack(), 'nextId', 1, 'step', 0);
end
state.step = state.step + 1;

tracksIn = state.tracks;
nT = numel(tracksIn);

matchedTrack = false(nT, 1);
matchedNew   = false(nModes, 1);

if nT > 0 && nModes > 0
    % --- build the candidate score matrix ---
    score = -inf(nModes, nT);
    for i = 1:nModes
        for j = 1:nT
            df = abs(f(i) - tracksIn(j).freq) / max(tracksIn(j).freq, eps);
            if df >= opts.freqTol; continue; end
            mac = oma.util.calculateMAC(phi(:, i), tracksIn(j).shape);
            if mac <= opts.macTol; continue; end
            score(i, j) = mac;
        end
    end

    % --- greedy assignment, best MAC first ---
    while true
        [best, lin] = max(score(:));
        if ~isfinite(best); break; end
        [i, j] = ind2sub(size(score), lin);

        tracksIn(j).freq  = f(i);
        tracksIn(j).zeta  = zeta(i);
        tracksIn(j).shape = phi(:, i);
        tracksIn(j).freqHist(end+1) = f(i);
        tracksIn(j).zetaHist(end+1) = zeta(i);
        tracksIn(j).timeHist(end+1) = state.step;
        tracksIn(j).nSeen  = tracksIn(j).nSeen + 1;
        tracksIn(j).missed = 0;
        tracksIn(j).active = true;

        matchedTrack(j) = true;
        matchedNew(i)   = true;

        score(i, :) = -inf;
        score(:, j) = -inf;
    end
end

% --- unmatched tracks age ---
for j = 1:nT
    if ~matchedTrack(j)
        tracksIn(j).missed = tracksIn(j).missed + 1;
        if tracksIn(j).missed > opts.maxMissed
            tracksIn(j).active = false;
        end
    end
end

% --- unmatched new modes open a track ---
for i = 1:nModes
    if matchedNew(i); continue; end
    t = struct( ...
        'id',       state.nextId, ...
        'freq',     f(i), ...
        'zeta',     zeta(i), ...
        'shape',    phi(:, i), ...
        'freqHist', f(i), ...
        'zetaHist', zeta(i), ...
        'timeHist', state.step, ...
        'nSeen',    1, ...
        'missed',   0, ...
        'active',   true);
    state.nextId = state.nextId + 1;

    if isempty(tracksIn); tracksIn = t; else; tracksIn(end+1) = t; end %#ok<AGROW>
end

% --- order by frequency for a stable display ---
if ~isempty(tracksIn)
    [~, srt] = sort([tracksIn.freq]);
    tracksIn = tracksIn(srt);
end

state.tracks = tracksIn;
tracks = tracksIn;
end

% ---------------------------------------------------------------------------
function t = emptyTrack()
%EMPTYTRACK 0x0 struct array carrying the track fields.
t = struct('id', {}, 'freq', {}, 'zeta', {}, 'shape', {}, ...
    'freqHist', {}, 'zetaHist', {}, 'timeHist', {}, ...
    'nSeen', {}, 'missed', {}, 'active', {});
end
