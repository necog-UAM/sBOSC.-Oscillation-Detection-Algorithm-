function stats = sBOSC_Stats(predictedepisodes, simdata, powspctm, fsample, frex, frex_window)
%% sBOSC_Stats
% Evaluates detected episodes against the simulated ground truth, with spatial, frequency and
% time tolerance: a detection counts as correct if it is at <= 1.5 cm from the simulated voxel
% (19 neighbours), within +-20% of the event frequency and during the event, extended by half the
% time-frequency window (frex_window/2 cycles of the event frequency) on each side.
%
% Input Arguments:
% - predictedepisodes : [4D logical] conepisocc from sBOSC_connect_episodes
%                       [1 x nVoxIN x nFrex x nTp].
% - simdata           : [struct] Output of sBOSC_SimulateSignalSource.
% - powspctm          : [4D matrix] fourierspctrm from sBOSC_timefreq (or the power); only its
%                       size is used.
% - fsample           : [scalar] Sampling rate of sBOSC_timefreq.
% - frex              : [vector] Frequencies of sBOSC_timefreq.
% - frex_window       : [scalar] (Optional) Window of sBOSC_timefreq, in cycles. (Default: 3)
%
% Output:
% - stats.summary : the whole brain and all events.
%       recall         : % of the simulated time points with a detection within tolerance.
%       precision      : % of the detected points within tolerance of an event.
%       f1             : single score combining precision and recall.
%       fp_pct         : % of the detected points that are false positives (100 - precision).

% - stats.events  :simulated events.
%       voxel_1925, voxel_3423, freq_Hz : the simulated event.
%       detected          : true if any time point of the event is detected.
%       recall            : of the simulated time points with a detection within tolerance.

if nargin < 6 || isempty(frex_window)
    frex_window = 3;
end

predictedepisodes = logical(squeeze(predictedepisodes));
powspctm = squeeze(powspctm);
nTp = size(powspctm, 3);

nEvents    = length(simdata.sim.events);
dipolevox  = [simdata.sim.events.voxel];
dipolefrex = [simdata.sim.events.freq];
dwnsmpl    = simdata.sim.fsample ./ fsample;

load source_template_10mm_1925.mat
source1925.inside = find(source.inverse.inside);
load source_template_10mm_3423.mat
source3423.inside = find(source.inverse.inside);
voxin = find(ismember(source3423.inside, source1925.inside)); % The 1925 voxels inside the 3423
positions = source.inverse.pos(source3423.inside,:);
positions = positions(voxin,:);
distance = 1.5; % spatial tolerance: 19 neighbours
freqtol  = 0.2; % Frequency tolerance: +-20%

dipolevoxIN = zeros(1, nEvents);
dipolepnts  = cell(1, nEvents);
for ev = 1:nEvents
    idx = find(voxin == dipolevox(ev)); % Voxel with oscillation in the 1925 inside voxels
    if isempty(idx)
        error('sBOSC:InvalidInput', 'Event %d: voxel %d is not among the 1925 cortical voxels.', ev, dipolevox(ev));
    end
    dipolevoxIN(ev) = idx;
    ep_start = simdata.sim.osctimepoints{ev}(1);
    ep_end   = simdata.sim.osctimepoints{ev}(end);
    dipolepnts{ev} = max(1, round(ep_start / dwnsmpl)) : min(nTp, round(ep_end / dwnsmpl));
end

%% Each event: tolerance zone and recall
zone  = false(size(predictedepisodes)); 
rec   = zeros(nEvents, 1);
hitpnts = 0;
simpnts = 0;
for ev = 1:nEvents
    v   = dipolevoxIN(ev);
    tps = dipolepnts{ev};
    dist  = sqrt(sum((positions - positions(v,:)).^2, 2));
    nbs   = find(dist <= distance);
    fbins = find(abs(frex - dipolefrex(ev)) / dipolefrex(ev) < freqtol);
    halfwin = round(frex_window / 2 / dipolefrex(ev) * fsample);   % time tolerance (samples)
    tpsz  = max(1, tps(1) - halfwin) : min(nTp, tps(end) + halfwin);
    zone(nbs, fbins, tpsz) = true;

    anyvox = reshape(any(any(predictedepisodes(nbs, fbins, tps), 1), 2), 1, []);
    hitpnts = hitpnts + nnz(anyvox);
    simpnts = simpnts + numel(tps);
    rec(ev) = nnz(anyvox) / numel(tps) * 100;
end

%% Whole brain
correct   = nnz(predictedepisodes & zone);
FP        = nnz(predictedepisodes & ~zone);
recall    = hitpnts / simpnts * 100;
precision = correct / (correct + FP) * 100;

stats.summary = table(recall, precision, 2 * precision * recall / (precision + recall), ...
    100 - precision, 'VariableNames', {'recall', 'precision', 'f1', 'fp_pct'});

stats.events = table(dipolevoxIN', dipolevox', dipolefrex', rec > 0, rec, ...
    'VariableNames', {'voxel_1925', 'voxel_3423', 'freq_Hz', 'detected', 'recall'});

end
