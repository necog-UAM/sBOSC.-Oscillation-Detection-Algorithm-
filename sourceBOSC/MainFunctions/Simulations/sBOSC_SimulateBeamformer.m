function simsignal_source = sBOSC_SimulateBeamformer(simsignal, cfg)

%% sBOSC_SimulateBeamformer
% Reconstructs sensor-level simulated signals into the source space using an LCMV beamformer.
%
% Description:
% This function projects MEG sensor-level activity into the brain's 3D source space by:
%   1. Loading the standard 10mm head model, grid and sensor geometry of sBOSC.
%   2. Preparing the leadfield matrix (forward model) with rank reduction.
%   3. Computing the data covariance matrix from the sensor-level time-series.
%   4. Estimating spatial filters with the Linearly Constrained Minimum Variance (LCMV) beamformer.
%   5. Multiplying the sensor data by the spatial filters to reconstruct activity at each voxel.
%   6. Optionally resampling the source signal (cfg.resamplefs).
%
% Input Arguments:
%
% simsignal : [struct] Sensor-level simulated MEG data in FieldTrip format
%             (output of sBOSC_SimulateSignalSource).
% cfg       : [struct] Optional configuration structure:
%   resamplefs : [numeric] Sampling rate (Hz) of the output signal. Empty to keep the sampling
%                rate of simsignal. (Default: [])
%
% Output Arguments:
%
% simsignal_source : [struct] Reconstructed signal in FieldTrip raw format:
%     .trial{1}           : [nVox x nSamples] signal of each voxel (single)
%     .time{1}            : [1 x nSamples] time (s)
%     .label              : {1 x nVox} voxel names
%     .fsample            : sampling rate (Hz): cfg.resamplefs, or that of simsignal
%     .filter             : [nVox x nChannels] LCMV spatial filter of each voxel
%     .filterlabel        : channel names of the columns of .filter
%     .bf_leadfield       : [nChannels x nVox] leadfield of each voxel with the orientation
%                           estimated by the beamformer
%     .bf_leadfield_label : channel names of the rows of .bf_leadfield
%     .resolution         : [nVox x nVox] resolution matrix, .filter * .bf_leadfield. 
%                           Column j is the point-spread function of voxel j:
%                           how a unit source in j appears in every reconstructed voxel.

if nargin < 2 || isempty(cfg), cfg = []; end
if ~isfield(cfg, 'resamplefs'), cfg.resamplefs = []; end
resamplefs = cfg.resamplefs;

% Load source models (from sBOSC)
load('source_template_10mm_3423.mat', 'source');
forward = source.forward;

grad  = forward.grad;
grid = forward.grid;
vol = forward.vol;

clear source

grad = ft_convert_units(grad, vol.unit);
grid = ft_convert_units(grid, vol.unit);

cfg             = [];
cfg.grid        = grid;
cfg.grad        = grad;
cfg.vol         = vol;
cfg.channel     = {'MEG'};
cfg.normalize   = 'no';
cfg.reducerank  = 2;
grid2           = ft_prepare_leadfield(cfg);

forward.grid = grid2;

cfg            = [];
cfg.covariance = 'yes';
datacov        = ft_timelockanalysis(cfg, simsignal); % covariance matrix

% Compute spatial filters (in inverse.avg.filter)
cfg                   = [];
cfg.method            = 'lcmv';
cfg.grad              = grad;
cfg.headmodel         = vol;
cfg.grid              = forward.grid;
cfg.lcmv.fixedori     = 'yes';
cfg.lcmv.normalize    = 'no';
cfg.lcmv.projectnoise = 'yes';
cfg.lcmv.keepfilter   = 'yes';
cfg.lcmv.lambda       = '10%';
cfg.lcmv.reducerank   = 2;
inverse                = ft_sourceanalysis(cfg, datacov);

% Leadfield of each voxel with the orientation estimated by the beamformer
vin_bf = find(inverse.inside);
bf_leadfield = zeros(numel(grid2.label), numel(vin_bf));
for i = 1:numel(vin_bf)
    bf_leadfield(:, i) = grid2.leadfield{vin_bf(i)} * inverse.avg.ori{vin_bf(i)}(:);
end
bf_label = grid2.label;

%% Reconstruction of source-level activity
time         = simsignal.time{1};
voxel_inside = find(inverse.inside);
Nvox         = length(voxel_inside);
datasource   = zeros(Nvox,length(time));
% Progress on a single line, overwritten (backspaces) each time the percentage changes
msg = sprintf('Source reconstruction: voxel %d / %d', 0, Nvox);
fprintf('%s', msg);
lastPct = 0;
for i = 1:Nvox
    datasource(i,:) = inverse.avg.filter{voxel_inside(i)} * simsignal.trial{1};
    pct = floor(100 * i / Nvox);
    if pct > lastPct || i == Nvox
        fprintf(repmat('\b', 1, numel(msg)));
        msg = sprintf('Source reconstruction: voxel %d / %d', i, Nvox);
        fprintf('%s', msg);
        lastPct = pct;
    end
end
fprintf('\n');

% Organize source-reconstructed data in a new fieldtrip structure
simsignal_source            = [];
simsignal_source.trial      = {single(datasource)};
simsignal_source.time       = {time};
simsignal_source.label      = arrayfun(@(i) ['V' num2str(i)], 1:Nvox, 'UniformOutput', false);
simsignal_source.fsample    = simsignal.fsample;
simsignal_source.sampleinfo = [1 numel(time)];
clear datasource

% Resample, if requested
if ~isempty(resamplefs) && resamplefs ~= simsignal_source.fsample
    cfg = [];
    cfg.resamplefs = resamplefs;
    simsignal_source = ft_resampledata(cfg, simsignal_source);
end

% Spatial filters [voxels x channels] and their channel order
filters = cat(1, inverse.avg.filter{voxel_inside});
filter_label = datacov.label;

simsignal_source.filter      = filters;
simsignal_source.filterlabel = filter_label;
simsignal_source.bf_leadfield       = bf_leadfield;
simsignal_source.bf_leadfield_label = bf_label;

% Resolution matrix
[ia, ib] = match_str(filter_label, bf_label);
simsignal_source.resolution = single(filters(:, ia) * bf_leadfield(ib, :));

end
