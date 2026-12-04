function [connected_episodes, conepisocc] = sBOSC_connect_episodes(cfg, epis)
%% sBOSC_connect_episodes
% Connects adjacent oscillatory episodes that overlap in time and frequency.
%
% Description:
% This function iteratively merges previously identified oscillatory episodes 
% that are contiguous or overlapping. Upon merging, frequency and power are
% recalculated.
%
% Input Arguments:
% - cfg  : [struct]     Configuration structure with fields:
%       cfg.frex    : [vector] Frequencies of interest in Hz.
%       cfg.fsample : [scalar] Sampling rate in Hz.
%       cfg.time    : [scalar] Total number of time points per trial.
%       cfg.frex_window : [scalar] (Optional) Number of cycles used in sBOSC_timefreq
%                          Used to correct temporal smearing. Must match the value
%                          used in sBOSC_timefreq.
%                          The correction of each episode depends on its peak_ratio,
%                          from the rise of the Hanning window. Empty: no correction.
%                          (Default: 3)
%       cfg.min_cycles   : [scalar] (Optional) Minimum episode duration in
%                          cycles. Episodes shorter than this threshold are discarded.
%                          (Default: 3)
% - epis : [cell array] {nTrials, nVox} array of structs containing
%                       descriptives (freq, dur_sec, dur_cyc, timeps, power, peak_ratio)
%                       for each original episode.
%
% Output Arguments:
% - connected_episodes : [cell array] {nTrials, nVox} array of structs containing
%                        descriptives (freq, dur_sec, dur_cyc, timeps, power, power_ratio, peak_ratio).
%       .freq        : dominant frequency in Hz
%       .dur_sec     : duration in seconds
%       .dur_cyc     : duration in cycles
%       .timeps      : [vector] active sample indices
%       .power       : mean power during the episode
%       .power_ratio : mean power / aperiodic threshold.
%       .peak_ratio  : maximum power / aperiodic threshold.
%
% - conepisocc        : [4D logical] Boolean mask of connected episode occurrences 
%                        with dimensions [nTrials x nVox x nFrex x nTp].

fsample = cfg.fsample;
if isfield(cfg, 'frex_window')
    frex_window = cfg.frex_window;
else
    frex_window = 3;
end
if isfield(cfg, 'min_cycles')
    min_cycles = cfg.min_cycles;
else
    min_cycles = 3;
end
nFrex = length(cfg.frex);
[nTrials, nVox] = size(epis);
nTp = cfg.time;

connected_episodes = cell(size(epis));
conepisocc = false(nTrials, nVox, nFrex, nTp);

security_dist = ceil(fsample / min(cfg.frex)) + 5;
offset  = double(cfg.time) + security_dist;
maxHalf = 0.5 * fsample / min(cfg.frex);   % largest half-cycle tolerance (samples)

% Amplitude rise of the Hanning window at an event edge (x: distance to the edge in windows)
x = linspace(-0.5, 0.5, 10001);
c = 0.5 + x + sin(2*pi*x) / (2*pi);

for v = 1:nVox
    %% Concatenate trials
    E = [];
    for trl = 1:nTrials
        if isempty(epis{trl, v}); continue; end
        curr_ep = epis{trl, v};
        for ep = 1:length(curr_ep)
            curr_ep(ep).timeps = double(curr_ep(ep).timeps) + ((trl - 1) * offset);
            curr_ep(ep).trl_id = trl;
        end
        if isempty(E)
            E = curr_ep;
        else
            E = [E, curr_ep];
        end
    end
    if isempty(E); continue; end
    E = E(~arrayfun(@(e) isempty(e.timeps), E));
    if isempty(E); continue; end

    %% Sort by onset
    on = arrayfun(@(e) e.timeps(1), E);
    [~, ord] = sort(on);
    E = E(ord);

    %% Merge until no further merge is possible
    changed = true;
    while changed
        changed = false;
        i = 1;
        while i < numel(E)
            merged = false;
            fi   = double(E(i).freq);
            endI = E(i).timeps(end) + 0.5 * fsample / fi;        % + 1/2 cycle
            loI  = round(0.9 * fi, 1);
            hiI  = round(1.1 * fi, 1);
            for j = i+1:numel(E)
                if E(j).timeps(1) - maxHalf > endI, break; end   
                fj     = double(E(j).freq);
                startJ = E(j).timeps(1) - 0.5 * fsample / fj;    % - 1/2 cycle
                if startJ > endI, continue; end                  % no temporal overlap
                loJ = round(0.9 * fj, 1);
                hiJ = round(1.1 * fj, 1);
                if max(loI, loJ) > min(hiI, hiJ) + 1e-6, continue; end   % no frequency overlap

                % Merge j into i
                nI = numel(E(i).timeps);
                nJ = numel(E(j).timeps);
                wI = nI / (nI + nJ);
                wJ = nJ / (nI + nJ);
                E(i).freq        = wI * fi + wJ * fj;
                E(i).power       = wI * double(E(i).power)       + wJ * double(E(j).power);
                E(i).power_ratio = wI * double(E(i).power_ratio) + wJ * double(E(j).power_ratio);
                E(i).peak_ratio  = max(E(i).peak_ratio, E(j).peak_ratio);
                E(i).timeps      = min(E(i).timeps(1), E(j).timeps(1)) : max(E(i).timeps(end), E(j).timeps(end));
                E(i).dur_sec     = numel(E(i).timeps) / fsample;
                E(i).dur_cyc     = E(i).freq * E(i).dur_sec;
                E(j) = [];
                merged  = true;
                changed = true;
                break
            end
            if ~merged
                i = i + 1;
            end
        end
    end

    %% Temporal leak FFT correction
    if ~isempty(frex_window)
        keep = true(1, numel(E));
        for ep = 1:numel(E)
            f_ep     = double(E(ep).freq);
            q        = max(double(E(ep).peak_ratio), 1);                  % peak power / threshold
            L        = frex_window * max(-interp1(c, x, 1/sqrt(q)), 0);   % leak per side (cycles)
            T_trim   = round(L / f_ep * fsample);
            tps      = E(ep).timeps;
            tps_trim = tps(tps >= tps(1) + T_trim & tps <= tps(end) - T_trim);
            if isempty(tps_trim)
                keep(ep) = false;
            else
                E(ep).timeps  = tps_trim;
                E(ep).dur_sec = length(tps_trim) / fsample;
                E(ep).dur_cyc = f_ep * E(ep).dur_sec;
            end
        end
        E = E(keep);
    end

    %% Minimum duration filter
    if ~isempty(min_cycles) && ~isempty(E)
        E = E([E.dur_cyc] >= min_cycles);
    end

    %% Recover trials
    for ep = 1:numel(E)
        trl = E(ep).trl_id;
        E(ep).timeps = E(ep).timeps - ((trl - 1) * offset);
        valid_t = E(ep).timeps >= 1 & E(ep).timeps <= cfg.time;
        E(ep).timeps = E(ep).timeps(valid_t);
        if isempty(E(ep).timeps)
            continue;
        end
        temptrl = rmfield(E(ep), 'trl_id');
        if isempty(connected_episodes{trl, v})
            connected_episodes{trl, v} = temptrl;
        else
            connected_episodes{trl, v}(end+1) = temptrl;
        end
        [~, f_idx] = min(abs(cfg.frex - temptrl.freq));
        conepisocc(trl, v, f_idx, temptrl.timeps) = true;
    end
end

end