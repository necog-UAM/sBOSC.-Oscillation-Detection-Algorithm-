function [conepis, cut] = sBOSC_fdr(cfg, conepis, data, aperiodic, thshld)

%% sBOSC_fdr
% Estimates the proportion of false episodes (false discovery rate, FDR) from a control signal
% without oscillations, and adds it to each episode.
%
% Description:
%   1- A control signal is generated with sBOSC_aperiodic: random-phase aperiodic background of
%      the data, with the same spectrum and without oscillations. Every episode found in it is
%      false.
%   2- The control is analysed exactly like the data: same normalisation (RMS of the aperiodic
%      signal), same sampling rate and time-frequency analysis, and the same threshold (thshld
%      from sBOSC_timefreq, not recalculated). Then sBOSC_spatialpeaks, sBOSC_episodes and
%      sBOSC_connect_episodes.
%   3- For each height h (peak_ratio = peak power / threshold), the FDR is the rate of control
%      episodes at or above h divided by the rate of data episodes at or above h (episodes per
%      second). The FDR of an episode is the largest FDR among the heights at or above its own,
%      so that it never decreases when the height decreases.
%   4- The cut is the lowest height whose FDR does not exceed cfg.fdr: above it, at most that
%      proportion of episodes is expected to be of the kind produced by the background alone.
%
%   The control only contains background, so the FDR does not include beamformer leakage: an
%   episode produced by the leakage of a real oscillation counts as real. The FDR is estimated
%   for the recording as a whole (all voxels, frequencies and trials together), not per episode.
%
% Input Arguments:
% - cfg       : [struct] Configuration structure with fields:
%
%        cfg.fdr            : [scalar] Accepted proportion of false episodes, used to compute
%                             the cut. The .fdr of each episode can be used afterwards with any
%                             other value. [Default: 0.05].
%
%        cfg.control_length : [scalar or 'all'] Duration (s) of the control signal analysed.
%                             'all': the duration of the data. For trials, whole trials are
%                             taken until this duration is reached. A shorter control is faster,
%                             but the cut is less stable when the data have few oscillations.
%                             [Default: 'all'].
%
%        cfg.frex           : [vector] Frequencies of interest. Same as in sBOSC_timefreq.
%        cfg.frex_window    : [scalar] Same as in sBOSC_timefreq. [Default: 3].
%        cfg.resamplefs     : [scalar] Same as in sBOSC_timefreq, if it was used.
%                             The analysis of the control must match the data: these three
%                             fields must have the values used in sBOSC_timefreq, otherwise the
%                             FDR is wrong and no error is raised.
%
%        cfg.min_cycles     : [scalar] Minimum duration (cycles) of the episodes, data and
%                             control, used to estimate the FDR. Shorter episodes get .fdr = NaN.
%                             [Default: 3].
%
% - conepis   : [cell array] {nTrials, nVox} episodes of the data, from sBOSC_connect_episodes.
% - data      : [struct] Source-reconstructed data in FieldTrip format, as passed to
%               sBOSC_aperiodic.
% - aperiodic : [struct] Output of sBOSC_aperiodic, as passed to sBOSC_timefreq. Its .cfg is used
%               to generate the control (always with random phase), and its .fit, if present,
%               avoids fitting specparam again (outputs saved by older versions have no .fit;
%               then specparam is fitted again, with the same result, and in parallel if
%               .cfg.parallel was set).
% - thshld    : [2D matrix] Threshold [nVox x nFrex] from sBOSC_timefreq.
%
% Output Arguments:
% - conepis   : the same episodes, each with a new field:
%       .fdr  : estimated proportion of false episodes if the cut were set at the height of this
%               episode. Keep the reliable ones with, for example, epis([epis.fdr] <= 0.05).
%               NaN for episodes shorter than cfg.min_cycles.
% - cut       : [scalar] lowest height (peak_ratio) whose FDR does not exceed cfg.fdr. NaN if no
%               height reaches it.
%
% The control uses random numbers (sBOSC_aperiodic): set rng before the call for reproducible
% results.

% -------------------------------------------------------- %
% 1. Defaults
% -------------------------------------------------------- %
if ~isfield(cfg, 'frex'), error('sBOSC:MissingConfig', 'cfg.frex must be provided (same as in sBOSC_timefreq).'); end
if ~isfield(cfg, 'fdr') || isempty(cfg.fdr), cfg.fdr = 0.05; end
if ~isfield(cfg, 'control_length') || isempty(cfg.control_length), cfg.control_length = 'all'; end
if ~isfield(cfg, 'frex_window') || isempty(cfg.frex_window), cfg.frex_window = 3; end
if ~isfield(cfg, 'resamplefs'), cfg.resamplefs = []; end
if ~isfield(cfg, 'min_cycles') || isempty(cfg.min_cycles), cfg.min_cycles = 3; end
if ischar(cfg.control_length) && ~strcmp(cfg.control_length, 'all')
    error('sBOSC:InvalidInput', 'cfg.control_length must be ''all'' or a duration in seconds.');
end
if ~isfield(aperiodic, 'cfg')
    error('sBOSC:InvalidInput', 'aperiodic must be the output of sBOSC_aperiodic (field .cfg).');
end

fs      = data.fsample;
nTrials = numel(data.trial);
nTime   = size(data.trial{1}, 2);
data_seconds = nTrials * nTime / fs;

% -------------------------------------------------------- %
% 2. Control signal: random-phase aperiodic background
% -------------------------------------------------------- %
cfgap = aperiodic.cfg;
cfgap.keep_phase = false;
if isfield(aperiodic, 'fit')
    cfgap.fit = aperiodic.fit;     % same aperiodic spectrum: specparam is not fitted again
end
control = sBOSC_aperiodic(data, cfgap);

% Duration analysed
if ischar(cfg.control_length)
    keep = 1:nTrials;
    nKeep = nTime;
elseif nTrials == 1
    keep  = 1;
    nKeep = min(nTime, max(1, round(cfg.control_length * fs)));
else
    keep  = 1:min(nTrials, max(1, ceil(cfg.control_length / (nTime / fs))));
    nKeep = nTime;
end

% Same normalisation as sBOSC_timefreq: RMS of the aperiodic signal of each trial (whole trial)
ctrl = [];
ctrl.label   = control.label;
ctrl.fsample = fs;
ctrl.trial   = cell(1, numel(keep));
ctrl.time    = cell(1, numel(keep));
for k = 1:numel(keep)
    trl = keep(k);
    rms_aperiodic = rms(aperiodic.trial{trl}, 2);
    ctrl.trial{k} = control.trial{trl}(:, 1:nKeep) ./ rms_aperiodic;
    ctrl.time{k}  = control.time{trl}(1:nKeep);
end
clear control
control_seconds = numel(keep) * nKeep / fs;

% Same sampling rate as sBOSC_timefreq
if ~isempty(cfg.resamplefs) && ctrl.fsample > cfg.resamplefs
    tmp = [];
    tmp.resamplefs = cfg.resamplefs;
    ctrl = ft_resampledata(tmp, ctrl);
end
fsc = ctrl.fsample;

% -------------------------------------------------------- %
% 3. Time-frequency analysis of the control (as in sBOSC_timefreq)
% -------------------------------------------------------- %
nTr  = numel(ctrl.trial);
nVox = size(ctrl.trial{1}, 1);
nTc  = numel(ctrl.time{1});
st   = (0:nTr-1)' * nTc + 1;
ctrl.sampleinfo = [st, st + nTc - 1];

Frex = cfg.frex;
nFrex = numel(Frex);
if ~isequal(size(thshld), [nVox, nFrex])
    error('sBOSC:DimError', 'thshld must be [nVox x nFrex], with the frequencies of cfg.frex.');
end
powctrl = zeros(nTr, nVox, nFrex, nTc, 'single');
frexc   = zeros(1, nFrex);
for fx = 1:nFrex
    tmp            = [];
    tmp.method     = 'mtmconvol';
    tmp.taper      = 'hanning';
    tmp.output     = 'pow';
    tmp.foi        = Frex(fx);
    tmp.toi        = 'all';
    tmp.t_ftimwin  = cfg.frex_window ./ Frex(fx);
    tmp.pad        = 'nextpow2';
    tmp.keeptrials = 'yes';
    freq = ft_freqanalysis(tmp, ctrl);
    powctrl(:, :, fx, :) = single(freq.powspctrm);
    frexc(fx) = freq.freq;
    clear freq
end
clear ctrl

% -------------------------------------------------------- %
% 4. Episodes of the control, with the threshold of the data
% -------------------------------------------------------- %
spk = sBOSC_spatialpeaks(powctrl, thshld);

tmp = [];
tmp.frex    = frexc;
tmp.fsample = fsc;
epc = sBOSC_episodes(spk, powctrl, thshld, tmp);
clear powctrl

tmp = [];
tmp.fsample     = fsc;
tmp.frex        = frexc;
tmp.time        = size(spk, 4);
tmp.frex_window = cfg.frex_window;
tmp.min_cycles  = cfg.min_cycles;
conctrl = sBOSC_connect_episodes(tmp, epc);
clear spk epc

% -------------------------------------------------------- %
% 5. FDR of each height and cut
% -------------------------------------------------------- %
hc = heights(conctrl, cfg.min_cycles);
[hd, where] = heights(conepis, cfg.min_cycles);

cut = NaN;
q   = zeros(0, 1);
if ~isempty(hd)
    [h, order] = sort(hd);
    nd = numel(h) - count_below(h, h);                    % data episodes at or above each height
    nc = numel(hc) - count_below(sort(hc), h);            % control episodes at or above each height
    F  = (nc / control_seconds) ./ (nd / data_seconds);
    qs = flipud(cummax(flipud(F)));                       % largest FDR among the heights above
    qs = min(qs, 1);
    q  = zeros(size(qs));
    q(order) = qs;
    i = find(qs <= cfg.fdr, 1);
    if ~isempty(i), cut = h(i); end
end

% Add .fdr to every episode (NaN if shorter than cfg.min_cycles)
for c = 1:numel(conepis)
    E = conepis{c};
    if isempty(E), continue; end
    [E.fdr] = deal(NaN);
    conepis{c} = E;
end
for k = 1:numel(q)
    conepis{where(k, 1)}(where(k, 2)).fdr = q(k);
end

fprintf('sBOSC_fdr: %.0f s of control, %d episodes in the data and %d in the control (>= %g cycles). Cut for FDR %g: %.2f\n', ...
    control_seconds, numel(hd), numel(hc), cfg.min_cycles, cfg.fdr, cut);

end

% -------------------------------------------------------- %
% Local functions
% -------------------------------------------------------- %
function [h, where] = heights(epis, min_cycles)
% Heights (peak_ratio) of the episodes of at least min_cycles, and their position [cell, episode]
h = zeros(0, 1);
where = zeros(0, 2);
for c = 1:numel(epis)
    E = epis{c};
    if isempty(E), continue; end
    ok = find([E.dur_cyc] >= min_cycles);
    h = [h; double([E(ok).peak_ratio])']; %#ok<AGROW>
    where = [where; repmat(c, numel(ok), 1), ok(:)]; %#ok<AGROW>
end
end

function n = count_below(sorted_values, h)
% Number of sorted_values strictly below each h
n = zeros(size(h));
if isempty(sorted_values), return; end
[hu, ~, j] = unique(h(:));
counts = histcounts(sorted_values, [-Inf; hu; Inf]);
cl = cumsum(counts);
n = reshape(cl(j), size(h));
end
