function simsignal_source = sBOSC_SimulateBeamformer(simsignal)

%% sBOSC_SimulateBeamformer
% Reconstructs sensor-level simulated signals into the source space using an LCMV beamformer.
% 
% Description:
% This function projects MEG sensor-level activity into the brain's 3D source space by:
% 1- Loading and aligning a standard 10mm head model, grid, and gradiometer geometry.
% 2- Preparing the leadfield matrix (forward model) with rank reduction.
% 3- Computing the data covariance matrix from the sensor-level time-series.
% 4- Estimating spatial filters using the Linearly Constrained Minimum Variance (LCMV) beamformer.
% 5- Multiplying the sensor data by the spatial filters to reconstruct neural activity at each voxel.
% 6- Downsampling the resulting source-level signal to 256 Hz and packaging it into a FieldTrip structure.
%
% 
% Input Arguments:
% - simsignal : [struct] Sensor-level simulated MEG data in FieldTrip format.
%
% Output:
% - simsignal_source: [struct] Source-reconstructed and downsampled (256 Hz) 
%                     time-series data mapped to a 3D voxel grid, formatted as 
%                     a FieldTrip structure.

% Load source models (from sBOSC)
load source_template_10mm_3423.mat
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

ftPath = fileparts(which('ft_defaults'));
load(fullfile(ftPath, 'template', 'sourcemodel', 'standard_sourcemodel3d10mm.mat')) % from Fieldtrip
inverse.avg.ori = {};
inverse.avg.mom = {};
inverse.avg.noisecov = {};
inverse.pos     = sourcemodel.pos; % standard grid positions

%% 2.1 Reconstruction of source-level activity
time         = simsignal.time{1};
voxel_inside = find(inverse.inside);
Nvox         = length(voxel_inside);
datasource   = zeros(Nvox,length(time));
for i = 1:Nvox
    disp([num2str(i) ' / ' num2str(length(voxel_inside))])
    datasource(i,:) = inverse.avg.filter{voxel_inside(i)} * simsignal.trial{1};
end

% Organize source-reconstructed data in a new fieldtrip structure
simsignal.trial{1}   = single(datasource);
simsignal.time{1}    = time;
simsignal.label      = {};
simsignal.sampleinfo = [1 size(simsignal.trial{1},2)];

for i = 1:Nvox
    simsignal.label{i} = ['V' num2str(i)];
end
clear datasource

% Spatial filters [voxels x channels] and their channel order
filters = cat(1, inverse.avg.filter{voxel_inside});
filter_label = datacov.label;

% Downsample signal
cfg = [];
cfg.resamplefs = 256;
[simsignal_source] = ft_resampledata(cfg, simsignal);

simsignal_source.filter      = filters;
simsignal_source.filterlabel = filter_label;
simsignal_source.bf_leadfield       = bf_leadfield;
simsignal_source.bf_leadfield_label = bf_label;

end
