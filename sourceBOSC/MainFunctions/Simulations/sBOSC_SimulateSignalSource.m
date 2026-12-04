function simsignal = sBOSC_SimulateSignalSource(cfg)

%% sBOSC_SimulateSignalSource
% Simulates MEG signal in brain sources and projects it to MEG sensors.
%
% Description:
% This function simulates:
%   1. Aperiodic (1/f-like) signal at selected voxels inside the brain.
%   2. Oscillatory events at selected voxels inside the brain.
% Both components are projected to the MEG sensors.
%
% Input Arguments:
%
% cfg : [struct] Configuration structure with the following fields:
%
%   General settings:
%   length       : [numeric] Signal duration in seconds. (Default: 60)
%   fsample      : [numeric] Sampling frequency in Hz. (Default: 512)
%   apgenerators : [string or array] Where the aperiodic is generated:
%                  'ROI' : one random voxel in each AAL region.
%                  array : specific voxel indices (1 to 3423).
%                  (Default: 'ROI')
%
%   Events configuration:
%   events       : [array of structs] The oscillatory events. Required fields:
%       - .voxel        : [numeric] Index of the source voxel of the event (1 to 3423).
%       - .freq         : [numeric] Frequency of the oscillation in Hz.
%       - .cycles       : [numeric] Number of cycles in the event.
%       - .snr          : [numeric] Target signal-to-noise ratio (RMS signal / RMS noise).
%
%       Optional fields:
%       - .snr_domain   : [string] Where the SNR is defined:
%                         'source' : in the reconstructed voxel. RMS of the oscillation
%                                    reconstructed by the beamformer during the event, relative
%                                    to the RMS of the reconstructed background (aperiodic +
%                                    noise) of that voxel, both at cfg.fsample.
%                         'channel': at the sensor where the event is largest, relative to the
%                                    RMS of the background (aperiodic + noise) of that sensor.
%                         (Default: 'source')
%       - .shape        : [string] Waveform shape: 'sine' or 'mu'. (Default: 'sine')
%       - .coexist_with : [numeric] Index of another event to overlap with in time. 0 for
%                         independent timing. (Default: 0)
%       - .centered     : [string] 'yes' to place the event in the middle of the signal.
%                         (Default: 'no')
%       - .taper        : [scalar 0-1] Fraction of the event with cosine ramps at its edges
%                         (Tukey window): 0 = rectangular, 1 = Hann. (Default: 0.1)
%
% Output Arguments:
%
% simsignal : [struct] Simulated MEG data in FieldTrip raw format (magnetometers):
%     .trial{1}  : [nChannels x nSamples] sensor data
%     .time{1}   : [1 x nSamples] time (s)
%     .label     : {nChannels x 1} channel names
%     .fsample   : sampling rate (Hz)
%     .cfg       : the cfg used, with the default values added
%     .sim       : ground truth of the simulation:
%         .events        : the simulated events (cfg.events, with the default values added)
%         .osctimepoints : {1 x nEvents} [first, last] sample of each event
%         .oscillation   : [nEventVox x nSamples] waveform of the events of each event voxel
%                          (in order of first appearance in cfg.events)
%         .apgenerators  : cfg.apgenerators ('ROI' or the voxel indices)
%         .apgen_vox     : voxels with an aperiodic generator
%         .apgen_sig     : [nGenerators x nSamples] their 1/f signal at the
%                          source, before the projection and the normalization
%         .osc_vox       : voxels with an oscillatory event
%         .osc_sig       : [numel(osc_vox) x nSamples] their oscillations at the source, scaled
%                          by the SNR.
%         .osc_snr       : [numel(osc_vox) x nSamples] the same oscillations in SNR units: as
%                          reconstructed by the beamformer, divided by the RMS of the
%                          reconstructed background of that voxel ('channel' events: as seen at
%                          the sensor, divided by the RMS of its background).
%         .leadfield     : [nChannels x 3423] leadfield of each voxel
%         .lf_label      : channel names of the rows of .leadfield (the same order as .label)
%         .scale         : sensor normalization: mean RMS across sensors of the aperiodic
%                          background plus the sensor noise
%         .fsample       : sampling rate at which the simulation was generated (Hz).


%% Defaults

if ~isfield(cfg, 'length'); signal_len = 60; else, signal_len = cfg.length; end
if ~isfield(cfg, 'fsample'); fsample = 512; else, fsample = cfg.fsample; end
if ~isfield(cfg, 'apgenerators'); apgenerators = 'ROI'; else, apgenerators = cfg.apgenerators; end

%% Load a source template (from sBOSC)
load('source_template_10mm_3423.mat', 'source');

voxIN = find(source.inverse.inside);
nVox = length(voxIN);


%% AAL regions: one random voxel of each region will generate the aperiodic signal
if ischar(apgenerators) && strcmpi(apgenerators, 'ROI')
    roi_voxels = get_aal_rois(source, voxIN);
    nROIs = length(roi_voxels);
end

%% Events
simvox     = [cfg.events(:).voxel];
simfreq    = [cfg.events(:).freq];
simcycles  = [cfg.events(:).cycles];
simsnr     = [cfg.events(:).snr];
nevents    = length([cfg.events]);
% Optional fields: default value when the field is missing or empty
simcoexist = zeros(1, nevents);
simshape   = repmat("sine", 1, nevents);
simdomain  = repmat({'source'}, 1, nevents);
centered   = repmat({'no'}, 1, nevents);
simtaper   = 0.1 * ones(1, nevents);
for nev = 1:nevents
    E = cfg.events(nev);
    if isfield(E, 'coexist_with') && ~isempty(E.coexist_with), simcoexist(nev) = E.coexist_with; end
    if isfield(E, 'shape') && ~isempty(E.shape), simshape(nev) = string(E.shape); end
    if isfield(E, 'snr_domain') && ~isempty(E.snr_domain), simdomain{nev} = E.snr_domain; end
    if isfield(E, 'centered') && strcmpi(E.centered, 'yes'), centered{nev} = 'yes'; end
    if isfield(E, 'taper') && ~isempty(E.taper), simtaper(nev) = E.taper; end
end

% The cfg returned in simsignal.cfg
cfg.length = signal_len;
cfg.fsample = fsample;
cfg.apgenerators = apgenerators;
for nev = 1:nevents
    cfg.events(nev).coexist_with = simcoexist(nev);
    cfg.events(nev).shape        = char(simshape(nev));
    cfg.events(nev).snr_domain   = simdomain{nev};
    cfg.events(nev).centered     = centered{nev};
    cfg.events(nev).taper        = simtaper(nev);
end

%% 0. Get signal parameters

nTp  = round(signal_len * fsample);
time = (0:nTp-1) / fsample;                     

% Initialize brain matrix
aperiodic_vol = zeros(nVox, nTp);

%% 1. Generate aperiodic on brain sources

% Option: ROI.
if ischar(apgenerators) && strcmpi(apgenerators, 'ROI')
    for r = 1:nROIs
        vxs = roi_voxels{r};

        if ~isempty(vxs)
            roi_aperiodic = f_alpha_gaussian(nTp, 1, 1.2)';
            aperiodic_vol(vxs, :) = repmat(roi_aperiodic, length(vxs), 1);
        end
    end
    apgenlist = [roi_voxels{:}];
    napgens = length(apgenlist);

% Option: specific voxels
else
    for apvx = 1:length(apgenerators)
        aperiodic = f_alpha_gaussian(nTp, 1, 1.2)';
        aperiodic_vol(apgenerators(apvx), :) = aperiodic;
    end
        apgenlist = apgenerators;
        napgens = length(apgenerators);
end

% Leadfield of each voxel, with a random dipole orientation (any direction in 3D)
lfvx = zeros(length(source.forward.grid.label),nVox);
for vx = 1:nVox
    ori = randn(3, 1);
    lfvx(:,vx) = source.forward.grid.leadfield{voxIN(vx)} * (ori / norm(ori));
end

% Projection
aperiodicdata = lfvx*aperiodic_vol;
     
% Gaussian noise at the sensors, with the median absolute amplitude of the projected aperiodic
gausnoise = randn(size(aperiodicdata,1), size(aperiodicdata,2)) .* prctile(prctile(abs(aperiodicdata),50),50);
aperiodicdata = aperiodicdata + gausnoise;
% Normalization: the background (aperiodic + noise) gets a mean RMS of 1 across sensors
scale = mean(rms(aperiodicdata,2),'omitmissing');
aperiodicdata_norm = aperiodicdata ./ scale;

%% 2. Generate oscillations on brain sources

% Oscillation of every event at the source projected later
oscillation_source = zeros(nVox, nTp);

cfg_osc = [];
cfg_osc.sim.fsample = fsample;
cfg_osc.sim.length = signal_len;
for ev=1:nevents
    cfg_osc.events(ev).voxel        = simvox(ev);
    cfg_osc.events(ev).freq         = simfreq(ev);
    cfg_osc.events(ev).cycles       = simcycles(ev);
    cfg_osc.events(ev).shape        = simshape(ev);
    cfg_osc.events(ev).coexist_with = simcoexist(ev);
    cfg_osc.events(ev).centered     = centered{ev};
    cfg_osc.events(ev).taper        = simtaper(ev);
end

[oscillation, osc_pnts, osc_wave] = sBOSC_Simulate_Oscillation(cfg_osc);
unique_vox = unique(simvox, 'stable');

%% Event loop (oscillations)
bf = cell(1, numel(unique_vox));  % beamformer filter and background RMS of each event voxel
% Oscillation of each event voxel in SNR units: as it is reconstructed (or seen at the sensor,
% for 'channel' events), divided by the RMS of the background there
osc_snr = zeros(numel(unique_vox), nTp);
for ev = 1:nevents
    v_idx     = simvox(ev);
    ev_snr    = simsnr(ev);
    ev_domain = simdomain{ev};
    v_row = find(unique_vox == v_idx);

    % Sample points of the event (an event that could not be placed is skipped)
    if isempty(osc_pnts{ev}), continue; end
    start_idx = osc_pnts{ev}(1);
    end_idx   = osc_pnts{ev}(2);
    tps       = start_idx:end_idx;

    % This event alone: oscillation(v_row, :) also holds the events of the same voxel that
    % coexist with it, which would be scaled and added twice
    ev_osc = zeros(1, nTp);
    ev_osc(tps) = osc_wave{ev};

    % SNR can be defined at sources or at sensors
    switch lower(ev_domain)

        case 'source'
            % SNR in the reconstructed voxel: RMS of the reconstructed oscillation during the event
            % relative to the RMS of the reconstructed background (aperiodic + noise) of that voxel
            if isempty(bf{v_row})
                bf{v_row} = voxel_background(source, voxIN(v_idx), aperiodicdata_norm, fsample);
                lfvx(:, v_idx) = source.forward.grid.leadfield{voxIN(v_idx)} * bf{v_row}.ori;
            end
            gain = bf{v_row}.filter * lfvx(:, v_idx) / scale;
            if gain == 0
                error('sBOSC:Simulation', 'Event %d: the oscillation of voxel %d is not reconstructed by the beamformer.', ev, v_idx);
            end

            % Scale based on SNR in the reconstructed voxel
            scaled_osc = ev_osc * (ev_snr * bf{v_row}.rms / abs(gain));

            % Store to project later
            oscillation_source(v_idx, :) = oscillation_source(v_idx, :) + scaled_osc;
            osc_snr(v_row, :) = osc_snr(v_row, :) + abs(gain) * scaled_osc / bf{v_row}.rms;

        case 'channel'
            % SNR at the sensor where the event is largest, relative to the RMS of the background
            % (aperiodic + noise) of that sensor. The scaled oscillation is kept at the source,
            % like the 'source' events: after the projection and the normalisation (/ scale) it
            % gives exactly that SNR at that sensor.
            proj_ev = lfvx(:, v_idx) * ev_osc(tps);
            [ev_rms, ch] = max(rms(proj_ev, 2));  % sensor where it is largest
            if ev_rms == 0
                error('sBOSC:Simulation', 'Event %d: the oscillation of voxel %d does not reach the sensors.', ev, v_idx);
            end
            bg_rms = rms(aperiodicdata_norm(ch, :)); % background of that sensor
            scaled_osc = ev_osc * (ev_snr * bg_rms * scale / ev_rms);

            % Store to project later
            oscillation_source(v_idx, :) = oscillation_source(v_idx, :) + scaled_osc;
            osc_snr(v_row, :) = osc_snr(v_row, :) + abs(lfvx(ch, v_idx)) * scaled_osc / scale / bg_rms;

        otherwise
            error('sBOSC:InvalidInput', 'Event %d: snr_domain must be ''source'' or ''channel''.', ev);
    end
end

%% 3. Project to sensors

sim_sensors = lfvx * oscillation_source;
sim_sensors_norm = sim_sensors ./ scale;

% Sum aperiodic + gaussian + event
simdata = aperiodicdata_norm + sim_sensors_norm;

%% 4. Store data in a struct

simsignal = [];
simsignal.cfg = cfg;
simsignal.fsample = fsample;
simsignal.trial{1} = simdata;
simsignal.time{1} = time;
simsignal.label = source.forward.grad.label;
simsignal.label = ft_channelselection('M*', simsignal); % magnetometers only

% Ground truth of the simulation.
simsignal.sim.events = cfg.events;
simsignal.sim.osctimepoints = osc_pnts;
simsignal.sim.apgenerators = apgenerators;
simsignal.sim.fsample = fsample;
simsignal.sim.oscillation = oscillation;
simsignal.sim.leadfield = lfvx;
apvox = find(any(aperiodic_vol, 2));
simsignal.sim.apgen_vox = apvox;
simsignal.sim.apgen_sig = aperiodic_vol(apvox, :);
oscvox = find(any(oscillation_source, 2));
simsignal.sim.osc_vox   = oscvox;
simsignal.sim.osc_sig   = oscillation_source(oscvox, :);
[~, row] = ismember(oscvox, unique_vox);
simsignal.sim.osc_snr   = osc_snr(row, :);
simsignal.sim.scale     = scale;
simsignal.sim.lf_label  = source.forward.grid.label;

end


%  Beamformer filter of one voxel and RMS of its reconstructed background
function bf = voxel_background(source, gridvox, bgdata, fsample)

forward = source.forward;
grad = ft_convert_units(forward.grad, forward.vol.unit);
grid = ft_convert_units(forward.grid, forward.vol.unit);
grid.inside = false(size(grid.pos, 1), 1);
grid.inside(gridvox) = true;

cfg            = [];
cfg.grid       = grid;
cfg.grad       = grad;
cfg.vol        = forward.vol;
cfg.channel    = {'MEG'};
cfg.normalize  = 'no';
cfg.reducerank = 2;
evalc('grid1 = ft_prepare_leadfield(cfg);');

dat = [];
dat.label   = forward.grid.label;
dat.fsample = fsample;
dat.trial   = {bgdata};
dat.time    = {(1:size(bgdata, 2)) / fsample};
cfg = [];
cfg.covariance = 'yes';
evalc('datacov = ft_timelockanalysis(cfg, dat);');

cfg                   = [];
cfg.method            = 'lcmv';
cfg.grad              = grad;
cfg.headmodel         = forward.vol;
cfg.grid              = grid1;
cfg.lcmv.fixedori     = 'yes';
cfg.lcmv.normalize    = 'no';
cfg.lcmv.projectnoise = 'yes';
cfg.lcmv.keepfilter   = 'yes';
cfg.lcmv.lambda       = '10%';
cfg.lcmv.reducerank   = 2;
evalc('inverse = ft_sourceanalysis(cfg, datacov);');

% Filter in the channel order of the data, and dipole orientation
bf.filter = zeros(1, numel(forward.grid.label));
[ia, ib] = match_str(forward.grid.label, datacov.label);
bf.filter(ia) = inverse.avg.filter{gridvox}(ib);
bf.ori = inverse.avg.ori{gridvox}(:);

% RMS of the reconstructed background, at the sampling rate of the simulation
bgvox = bf.filter * bgdata;
bf.rms = rms(bgvox - mean(bgvox));
end



% Get AAL ROIS to generate aperiodic in each ROI
function roi_voxels = get_aal_rois(source, voxIN)

ft_path = fileparts(which('ft_defaults'));
atlas_file = fullfile(ft_path, 'template', 'atlas', 'aal', 'ROI_MNI_V4.nii');
atlas = ft_read_atlas(atlas_file);

% Interpolate atlas to source
global ft_default
hadState = isstruct(ft_default) && isfield(ft_default, 'notification') && isfield(ft_default.notification, 'warning');
if hadState, prevWarning = ft_default.notification.warning; end
ft_warning('off', 'all');
cfg_interp = [];
cfg_interp.interpmethod = 'nearest';
cfg_interp.parameter    = 'tissue';
atlas_source = ft_sourceinterpolate(cfg_interp, atlas, source.inverse);
if hadState
    ft_default.notification.warning = prevWarning;
else
    ft_warning('on', 'all');
end

% Group voxels by ROI
nROIs_total = length(atlas_source.tissuelabel);
roi_voxels = cell(nROIs_total, 1);

tissue = atlas_source.tissue(:);
inside = source.inverse.inside(:);


% Group inside voxels (3423) based on AAL ROI
for r = 1:nROIs_total
    vxs_absolute = find(tissue == r & inside);

    if ~isempty(vxs_absolute)
        [~, vxs_relative] = ismember(vxs_absolute, voxIN);
        randidx = randi(length(vxs_relative));
        roi_voxels{r} = vxs_relative(randidx); % Select one voxel for each ROI to generate the aperiodic
    end
end
end
