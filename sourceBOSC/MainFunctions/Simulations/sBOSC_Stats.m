function stats = sBOSC_Stats(predictedepisodes, simdata, powspctm, fsample, frex, figflag)
%% sBOSC_Stats
% Evaluates detected episodes against the simulated ground truth.
% Stats for the whole brain, a neighbour voxel and a distant voxel.
%
% Input Arguments:
% - predictedepisodes : [4D logical] conepisocc from sBOSC_connect_episodes
%                       [1 x nVoxIN x nFrex x nTp].
% - simdata           : [struct] Output of sBOSC_SimulateBeamformer (with .sim).
% - powspctm          : [4D matrix] Power spectrum from sBOSC_timefreq.
% - fsample           : [scalar] Sampling rate of powspctm.
% - frex              : [vector] Frequencies of powspctm.
% - figflag           : [logical] (Optional) Plot prediction vs simulation. Default: 0.
%
% Output:
% - stats.simvoxel  : whole-brain stats (all voxels, frequencies and time points).
% - stats.nbvoxel   : stats of the neighbour voxel with most detections during the event.
% - stats.distvoxel : stats of the non-neighbour voxel with most detections during the event.
%   Neighbour and distant stats are computed at the event frequency, across time,
%   against the simulated episode. With several events, nbvoxel and distvoxel
%   are cell arrays with one table per event.
% - stats.tolerant  : detection of each event with spatial and frequency tolerance.
%   An event point counts as detected if there is an episode at <= 1.5 cm from the
%   simulated voxel and within +-20% of the event frequency. The recall is split into
%   exact hits, hits in the simulated voxel at a neighbouring frequency and hits in
%   neighbouring voxels only. With several events, it is a cell array with one table per event.
%
% Rates (%): true positive and false negative over simulated points,
% false positive and true negative over non-simulated points.
% Precision = TP / (TP + FP), computed from counts.

if nargin < 6
    figflag = 0;
end

% Squeeze the trials dimension (only 1 trial in simulations)
predictedepisodes = squeeze(predictedepisodes);
powspctm = squeeze(powspctm);
nTp = size(powspctm, 3);

nEvents    = length(simdata.sim.events);
dipolevox  = [simdata.sim.events.voxel];
dipolefrex = [simdata.sim.events.freq];
dwnsmpl    = simdata.sim.fsample ./ fsample;

% Simulated episodes
simepisodes = false(size(powspctm));
dipolefbin  = zeros(1, nEvents);
dipolepnts  = cell(1, nEvents);
for ev = 1:nEvents
    ep_start = simdata.sim.osctimepoints{ev}(1);
    ep_end   = simdata.sim.osctimepoints{ev}(end);
    dipolepnts{ev} = max(1, round(ep_start / dwnsmpl)) : min(nTp, round(ep_end / dwnsmpl));
    dipolefbin(ev) = dsearchn(frex', dipolefrex(ev));
    simepisodes(dipolevox(ev), dipolefbin(ev), dipolepnts{ev}) = true;
end

load source_template_10mm_1925.mat
source1925.inside = find(source.inverse.inside);
load source_template_10mm_3423.mat
source3423.inside = find(source.inverse.inside);
voxin = find(ismember(source3423.inside, source1925.inside)); % The 1925 voxels inside the 3423
positions = source.inverse.pos(source3423.inside,:);
distance = 1.5; % 19 neighbours
freqtol  = 0.2; % Frequency tolerance of stats.tolerant (proportion of the event frequency)

% Find connectivity matrix of voxels
connmat     = pdist2(positions, positions) <= distance;
connmat1925 = connmat(voxin, voxin);

simulatedepisodes = simepisodes(voxin,:,:);
dipolevoxIN = zeros(1, nEvents);
for ev = 1:nEvents
    idx = find(voxin == dipolevox(ev)); % Voxel with oscillation in the 1925 inside voxels
    if isempty(idx)
        error('sBOSC:InvalidInput', 'Event %d: voxel %d is not among the 1925 cortical voxels.', ev, dipolevox(ev));
    end
    dipolevoxIN(ev) = idx;
end

% Figure: Model prediction
if figflag
    cmp = [1 1 1; [0 9 255]./255];
    for v = unique(dipolevoxIN)
        figure, imagesc(squeeze(predictedepisodes(v,:,:))), axis xy, axis off
        colormap(cmp)
        figure, imagesc(squeeze(simulatedepisodes(v,:,:))), axis xy, axis off
        colormap(cmp)
    end
end

%% Whole brain
stats.simvoxel = stats_table(predictedepisodes, simulatedepisodes, 'Simulated voxel:', dipolevoxIN);

%% Neighbour and distant voxels with maximum number of predicted episodes during each event
nbstats   = cell(1, nEvents);
diststats = cell(1, nEvents);
tolstats  = cell(1, nEvents);
for ev = 1:nEvents
    v   = dipolevoxIN(ev);
    f   = dipolefbin(ev);
    tps = dipolepnts{ev};
    sim_v = squeeze(simulatedepisodes(v, f, :));

    nbs     = find(connmat1925(v,:));
    nbs     = nbs(nbs ~= v);
    non_nbs = find(~connmat1925(v,:));

    % Neighbour voxel
    hits = sum(predictedepisodes(nbs, f, tps), 3);
    if any(hits > 0)
        [~, imax] = max(hits);
        altvx = nbs(imax);
        nbstats{ev} = stats_table(squeeze(predictedepisodes(altvx, f, :)), sim_v, 'Alternative voxel:', altvx);
    end

    % Distant voxel
    hits = sum(predictedepisodes(non_nbs, f, tps), 3);
    if any(hits > 0)
        [~, imax] = max(hits);
        distvx = non_nbs(imax);
        diststats{ev} = stats_table(squeeze(predictedepisodes(distvx, f, :)), sim_v, 'Distant voxel:', distvx);
    end

    % Tolerant detection
    fbins = find(abs(frex - dipolefrex(ev)) / dipolefrex(ev) < freqtol);
    tolstats{ev} = tolerant_table(predictedepisodes, v, f, find(connmat1925(v,:)), fbins, tps);
end

if nEvents == 1
    nbstats   = nbstats{1};
    diststats = diststats{1};
    tolstats  = tolstats{1};
end
if ~isempty(nbstats),   stats.nbvoxel   = nbstats;   end
if ~isempty(diststats), stats.distvoxel = diststats; end
stats.tolerant = tolstats;

end

%% Detection of an event with spatial and frequency tolerance
function tbl = tolerant_table(pred, v, f, nbs, fbins, tps)

exact  = reshape(pred(v, f, tps), 1, []);                   % simulated voxel, event frequency
samev  = reshape(any(pred(v, fbins, tps), 2), 1, []);       % simulated voxel, within tolerance
anyvox = reshape(any(any(pred(nbs, fbins, tps), 1), 2), 1, []); % any voxel within tolerance

n = numel(tps);
detected = {'No', 'Yes'};
tbl = {'Detected:'                           detected{any(anyvox) + 1};
       'Recall:'                             num2str(nnz(anyvox) / n * 100);
       'Exact voxel and frequency:'          num2str(nnz(exact) / n * 100);
       'Exact voxel, neighbouring frequency:' num2str(nnz(samev & ~exact) / n * 100);
       'Neighbouring voxels only:'           num2str(nnz(anyvox & ~samev) / n * 100)};
end

%% Confusion-matrix rates
function tbl = stats_table(pred, sim, voxlabel, vox)

pred = logical(pred);
sim  = logical(sim);

TP = nnz( pred &  sim);
FN = nnz(~pred &  sim);
FP = nnz( pred & ~sim);
TN = nnz(~pred & ~sim);

truepositive  = TP / (TP + FN) * 100;
falsenegative = FN / (TP + FN) * 100;
falsepositive = FP / (FP + TN) * 100;
truenegative  = TN / (FP + TN) * 100;
precision     = TP / (TP + FP) * 100;
recall        = truepositive;
f1score       = 2 * (precision * recall) / (precision + recall);

tbl = {'True negative:'  num2str(truenegative);
       'False positive:' num2str(falsepositive);
       'False negative:' num2str(falsenegative);
       'True positive:'  num2str(truepositive);
       'Precision:'      num2str(precision);
       'Recall:'         num2str(recall);
       'F1 score:'       num2str(f1score);
       voxlabel          num2str(vox)};
end
