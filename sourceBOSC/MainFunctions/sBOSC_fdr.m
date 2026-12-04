function [conepis, cut] = sBOSC_fdr(cfg, conepis, data, aperiodic, thshld)

%% sBOSC_fdr
% Estimates the proportion of false episodes from a control signal
% without oscillations.
%
% Description:
%   1. A control signal is generated with sBOSC_aperiodic: random-phase aperiodic background of
%      the data, with the same spectrum and without oscillations.
%   2. The same functions applied to the signal are applied to the control
%   signal. False oscillatory episodes are identified in the control
%   signal.
%   3. The height (h) of an episode is its peak_ratio: how far the peak rises
%   above the threshold: h = (peak power / threshold). Genuine oscillatory
%   episodes tend to be higher than false episodes.
%   4. For each frequency (f), the episodes of f in the signal across space
%   and time are taken together. The same procedure is repeated in the
%   control signal.
%   5.  The FDR of each episode of the signal is the number of control
%   episodes with height >= h divided by the number of signal episodes with
%   height >= h.
%   FDR = control episodes with height >= h / signal episodes with height >= h
%   6. The cut of each frequency is the lowest height with FDR <= cfg.fdr.
%
% Input Arguments:
% - cfg       : [struct] Configuration structure with fields:
%
%        cfg.fdr            : [scalar] Accepted proportion of false episodes (Default: 0.05)
%
%        cfg.control_length : [scalar or 'all'] Duration (s) of the control signal analysed.
%                             'all': the duration of the data. For trials, whole trials are
%                             taken until this duration is reached. (Default: 'all')
%
%        cfg.frex           : [vector] Frequencies of interest. Same as in sBOSC_timefreq.
%        cfg.frex_window    : [scalar] Same as in sBOSC_timefreq. (Default: 3)
%        cfg.resamplefs     : [scalar] Same as in sBOSC_timefreq, if it was used.
%                             The analysis of the control must match the data: these three
%
%        cfg.min_cycles     : [scalar] Minimum duration (cycles) of the episodes used to estimate the FDR.
%                             Use the same value as in sBOSC_connect_episodes (Default: 3)
%        cfg.resolution     : (Optional) [nVox x nVox] Resolution matrix used to remove the
%                             leakage from the control, as in sBOSC_spatialpeaks.
%                             (Default: data.resolution)
%        cfg.leakage        : (Optional) As in sBOSC_spatialpeaks. (Default: 'yes')
%        cfg.leakage_df    : (Optional) As in sBOSC_spatialpeaks. (Default: 2)
%        cfg.storage        : (Optional) 'memory' or 'disk', where the coefficients of the control
%                             are kept, as in sBOSC_timefreq. (Default: 'memory')
%        cfg.tfdir          : (Optional) Only with storage = 'disk'. Folder on a local disk; the
%                             control goes to its subfolder 'control', deleted at the end.
%                             (Default: fullfile(tempdir, 'sBOSC_tf'))
%        cfg.parallel       : (Optional) As in sBOSC_spatialpeaks, for the control.
%                             (Default: 'no')
%
%
% - conepis   : [cell array] {nTrials, nVox} episodes of the data, from sBOSC_connect_episodes.
% - data      : [struct] Source-reconstructed data in FieldTrip format, as passed to
%               sBOSC_aperiodic.
% - aperiodic : [struct] Output of sBOSC_aperiodic, as passed to sBOSC_timefreq. Its .cfg is used
%               to generate the control, and its .fit, if present,
%               avoids fitting specparam again (without .fit, specparam is fitted again).
% - thshld    : [2D matrix] Threshold [nVox x nFrex] from sBOSC_timefreq.
%
% Output Arguments:
% - conepis   : the same episodes, each with a new field:
%       .fdr  : estimated proportion of false episodes if the cut were set at the height of this
%               episode.
% - cut       : [1 x nFrex] for each frequency of cfg.frex, the lowest height (peak_ratio) whose
%               FDR does not exceed cfg.fdr.
%

% 1. Defaults
if ~isfield(cfg, 'frex'), error('sBOSC:MissingConfig', 'cfg.frex must be provided (same as in sBOSC_timefreq).'); end
if ~isfield(cfg, 'resolution') || isempty(cfg.resolution)
    if ~isfield(data, 'resolution') || isempty(data.resolution)
        error('sBOSC:MissingConfig', ['data has no .resolution (from sBOSC_beamforming or ' ...
            'sBOSC_SimulateBeamformer): provide cfg.resolution.']);
    end
    cfg.resolution = data.resolution;
end
if ~isfield(cfg, 'fdr') || isempty(cfg.fdr), cfg.fdr = 0.05; end
if ~isfield(cfg, 'control_length') || isempty(cfg.control_length), cfg.control_length = 'all'; end
if ~isfield(cfg, 'frex_window') || isempty(cfg.frex_window), cfg.frex_window = 3; end
if ~isfield(cfg, 'resamplefs'), cfg.resamplefs = []; end
if ~isfield(cfg, 'min_cycles') || isempty(cfg.min_cycles), cfg.min_cycles = 3; end
[ondisk, cfg] = sBOSC_storage(cfg);
if ischar(cfg.control_length) && ~strcmp(cfg.control_length, 'all')
    error('sBOSC:InvalidInput', 'cfg.control_length must be ''all'' or a duration in seconds.');
end
if ~isfield(aperiodic, 'cfg')
    error('sBOSC:InvalidInput', 'aperiodic must be the output of sBOSC_aperiodic (field .cfg).');
end
% Episodes shorter than cfg.min_cycles are kept but get no FDR
dc = cellfun(@(E) min([E.dur_cyc, Inf]), conepis(~cellfun(@isempty, conepis)));
if any(dc < cfg.min_cycles)
    warning('sBOSC:MinCycles', ['Some episodes are shorter than cfg.min_cycles (%g cycles): they get ' ...
        '.fdr = NaN. Use the same cfg.min_cycles as in sBOSC_connect_episodes (shortest episode: %.2g cycles).'], ...
        cfg.min_cycles, min(dc));
end

fs      = data.fsample;
nTrials = numel(data.trial);
nTime   = size(data.trial{1}, 2);
data_seconds = nTrials * nTime / fs;

% 2. Control signal: random-phase aperiodic background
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
sigma_ctrl = zeros(size(control.trial{1}, 1), numel(keep));
for k = 1:numel(keep)
    trl = keep(k);
    if isfield(aperiodic, 'sigma')
        sigma_ctrl(:, k) = aperiodic.sigma(:, trl);
    else
        sigma_ctrl(:, k) = rms(aperiodic.trial{trl}, 2);       % aperiodic without .sigma
    end
    ctrl.trial{k} = control.trial{trl}(:, 1:nKeep) ./ sigma_ctrl(:, k);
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

% 3. Time-frequency analysis of the control (as in sBOSC_timefreq)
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
if ~ondisk
    fctrl = zeros(nTr, nVox, nFrex, nTc, 'like', complex(single(0)));   % complex single
else
    fctrl = sBOSC_tfdisk('create', fullfile(cfg.tfdir, 'control'), nVox, nFrex, nTc, nTr);
end
frexc = zeros(1, nFrex);
for fx = 1:nFrex
    tmp            = [];
    tmp.method     = 'mtmconvol';
    tmp.taper      = 'hanning';
    tmp.output     = 'fourier';
    tmp.foi        = Frex(fx);
    tmp.toi        = 'all';
    tmp.t_ftimwin  = cfg.frex_window ./ Frex(fx);
    tmp.pad        = 'nextpow2';
    tmp.keeptrials = 'yes';
    freq = ft_freqanalysis(tmp, ctrl);
    if ~ondisk
        fctrl(:, :, fx, :) = single(freq.fourierspctrm);
    else
        X = permute(reshape(single(freq.fourierspctrm), [nTr, nVox, nTc]), [2 3 1]);   % trials one after the other
        sBOSC_tfdisk('write', fctrl, fx, reshape(X, [nVox, nTc * nTr]));
        clear X
    end
    frexc(fx) = freq.freq;
    clear freq
end
clear ctrl

% 4. Episodes of the control, with the threshold of the data
tmp = [];
tmp.resolution  = cfg.resolution;
tmp.sigma       = sigma_ctrl;
tmp.frex        = frexc;
tmp.fsample     = fsc;
tmp.frex_window = cfg.frex_window;
if isfield(cfg, 'leakage'),        tmp.leakage        = cfg.leakage;        end
if isfield(cfg, 'leakage_df'),     tmp.leakage_df     = cfg.leakage_df;     end
if isfield(cfg, 'parallel'),       tmp.parallel       = cfg.parallel;       end 
[spk, ~, fctrl] = sBOSC_spatialpeaks(fctrl, thshld, tmp);
clear tmp

tmp = [];
tmp.frex    = frexc;
tmp.fsample = fsc;
epc = sBOSC_episodes(spk, fctrl, thshld, tmp);
if ondisk, sBOSC_tfdisk('delete', fctrl); end
clear fctrl

tmp = [];
tmp.fsample     = fsc;
tmp.frex        = frexc;
tmp.time        = size(spk, 4);
tmp.frex_window = cfg.frex_window;
tmp.min_cycles  = cfg.min_cycles;
conctrl = sBOSC_connect_episodes(tmp, epc);
clear spk epc

% 5. FDR of each height and cut
[hc, ~, fc]    = heights(conctrl, cfg.min_cycles, frexc);
[hd, where, fd] = heights(conepis, cfg.min_cycles, frexc);
hall = sort(hc);

cut = nan(1, nFrex);
q   = nan(size(hd));
for fx = 1:nFrex
    own = fd == fx;
    if ~any(own), continue; end
    win = abs(cfg.frex / cfg.frex(fx) - 1) <= 0.15;        % frequencies within +-15 % of f
    hw  = hd(win(fd));                                    % data episodes in the window
    [h, order] = sort(hw);
    nd = numel(h) - count_below(h, h);                    % data episodes at or above each height
    above = (numel(hall) - count_below(hall, h)) / max(numel(hall), 1);   % fraction of the control at or above each height
    nc = nnz(win(fc)) * above;                            % control episodes of the window at or above each height
    F  = (nc / control_seconds) ./ (nd / data_seconds);
    qs = flipud(cummax(flipud(F)));                       % largest FDR among the heights above
    qs = min(qs, 1);
    qw = zeros(size(qs));
    qw(order) = qs;
    q(own) = qw(fd(win(fd)) == fx);                       % FDR of the episodes of this frequency
    i = find(qs <= cfg.fdr, 1);
    if ~isempty(i), cut(fx) = h(i); end
end

% Add .fdr to every episode
for c = 1:numel(conepis)
    E = conepis{c};
    if isempty(E), continue; end
    [E.fdr] = deal(NaN);
    conepis{c} = E;
end
for k = 1:numel(q)
    conepis{where(k, 1)}(where(k, 2)).fdr = q(k);
end

end



% Local functions
function [h, where, f] = heights(epis, min_cycles, frex)
% Heights (peak_ratio) of the episodes of at least min_cycles, their position [cell, episode]
% and the index of the closest frequency in frex
h = zeros(0, 1);
where = zeros(0, 2);
fr = zeros(0, 1);
for c = 1:numel(epis)
    E = epis{c};
    if isempty(E), continue; end
    ok = find([E.dur_cyc] >= min_cycles);
    h = [h; double([E(ok).peak_ratio])'];
    fr = [fr; double([E(ok).freq])'];
    where = [where; repmat(c, numel(ok), 1), ok(:)];
end
[~, f] = min(abs(fr - frex(:)'), [], 2);
f = reshape(f, [], 1);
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
