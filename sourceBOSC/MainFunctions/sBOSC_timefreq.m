function [fourierspctrm, thshld, frex, fsample] = sBOSC_timefreq(data, aperiodic, cfg)

%% sBOSC_timefreq
% Computes the complex time-frequency coefficients of source-reconstructed data and the aperiodic
% threshold of each frequency.
%
% Description:
% This function:
%   1. Divides the data and the aperiodic signal of each voxel by the RMS of its aperiodic signal
%    (aperiodic.sigma). This corrects the bias of the beamformer towards the centre of the head
%    and puts all voxels in the same units.
%   2. Optionally resamples both signals (cfg.resamplefs).
%   3. Computes the complex coefficients of the data at each frequency of cfg.frex and each
%    sample, with ft_freqanalysis ('mtmconvol', Hanning taper of cfg.frex_window cycles), and
%    the power of the aperiodic signal.
%   4. Takes as the threshold of each frequency a percentile (cfg.apthshld) of the aperiodic power
%    over all voxels, trials and samples. The threshold is the same for all voxels.
%
% Input Arguments:
%
% data      : [struct] Source-reconstructed data in FieldTrip format, with .trial, .time and
%             .fsample (output of sBOSC_beamforming or sBOSC_SimulateBeamformer). All trials
%             must have the same number of samples.
% aperiodic : [struct] Aperiodic signal of data (output of sBOSC_aperiodic), with the same
%             voxels, trials, samples and sampling rate. If it has no .sigma, the RMS of each
%             aperiodic trial is used.
% cfg       : [struct] Configuration structure with the following fields:
%   frex        : [numeric] Frequencies of interest (Hz). Required. They should be within the
%                 specparam fit range of sBOSC_aperiodic (cfg.fooof.freq_range);
%   frex_window : [numeric] Length of the time window of each frequency, in cycles.
%                 (Default: 3)
%   apthshld    : [numeric] Percentile of the aperiodic power used as threshold. (Default: 95)
%   resamplefs  : [numeric] Sampling rate (Hz) of the analysis. Only rates below that of data
%                 are applied. Empty to keep the sampling rate of data. (Default: [])
%   storage     : [string] Where the coefficients are kept. (Default: 'memory')
%                 'memory' : in memory.
%                 'disk'   : on disk (cfg.tfdir), for data whose coefficients do not fit in
%                            memory (continuous or trials). fourierspctrm is then a
%                            description of the files, which sBOSC_spatialpeaks and sBOSC_episodes
%                            accept (use the same cfg.storage in sBOSC_fdr). The results are the
%                            same as in memory. Delete the files at the end with
%                            sBOSC_tfdisk('delete', fourierspctrm).
%                 Memory needed for the coefficients: nVox x nFrex x samples (all trials) x 8
%                 bytes.
%   tfdir       : [char] Only with storage = 'disk'. Folder on a local disk for the coefficients.
%                 (Default: fullfile(tempdir, 'sBOSC_tf'))
%
% Output Arguments:
%
% fourierspctrm : [nTrials x nVox x nFrex x nSamples] complex coefficients of the data
% thshld        : [nVox x nFrex] aperiodic threshold of each frequency, in power.
% frex          : [1 x nFrex] frequencies evaluated by ft_freqanalysis (Hz).
% fsample       : [numeric] sampling rate of fourierspctrm (Hz): cfg.resamplefs, or that of data.


%% Input data
if nargin < 3; cfg = []; end
if ~isfield(cfg, 'frex') || isempty(cfg.frex)
    error('sBOSC:MissingConfig', 'cfg.frex (frequencies of interest) must be provided.');
end
nTrials = numel(data.trial);
if numel(unique(cellfun(@(x) size(x, 2), data.trial))) > 1
    error('sBOSC:DimError', 'All trials of data must have the same number of samples.');
end
if numel(aperiodic.trial) ~= nTrials || aperiodic.fsample ~= data.fsample || ...
        ~isequal(cellfun(@size, data.trial, 'UniformOutput', false), cellfun(@size, aperiodic.trial, 'UniformOutput', false))
    error('sBOSC:DimError', 'data and aperiodic must have the same voxels, trials, samples and sampling rate.');
end

%% Defaults
if ~isfield(cfg, 'frex_window') || isempty(cfg.frex_window), cfg.frex_window = 3; end
if ~isfield(cfg, 'apthshld') || isempty(cfg.apthshld), cfg.apthshld = 95; end
if ~isfield(cfg, 'resamplefs'), cfg.resamplefs = []; end
[ondisk, cfg] = sBOSC_storage(cfg);
if ~isempty(cfg.resamplefs) && cfg.resamplefs > data.fsample
    warning('sBOSC:NoUpsampling', ['cfg.resamplefs (%g Hz) is above the sampling rate of data ' ...
        '(%g Hz): the data are not resampled.'], cfg.resamplefs, data.fsample);
end

Frex  = cfg.frex;
nFrex = length(Frex);

% Outside the specparam fit range, sBOSC_aperiodic keeps the spectrum of the data (peaks
% included), so the threshold at those frequencies is not aperiodic
if isfield(aperiodic, 'fit') && isfield(aperiodic.fit, 'fFit')
    fr = aperiodic.fit.fFit([1 end]);
    out = Frex < fr(1) | Frex > fr(2);
    if any(out)
        warning('sBOSC:FrexOutsideFit', ['%d of the %d frequencies of cfg.frex (%s Hz) are outside the ' ...
            'specparam fit range of sBOSC_aperiodic (%.2f-%.2f Hz). Their threshold is computed from ' ...
            'the spectrum of the data, peaks included. Widen cfg.fooof.freq_range in sBOSC_aperiodic.'], ...
            nnz(out), nFrex, mat2str(round(Frex(out), 2)), fr(1), fr(2));
    end
end

%% Bias correction: each voxel divided by the RMS of its aperiodic signal
for trl = 1:nTrials
    if isfield(aperiodic, 'sigma')
        sigma = aperiodic.sigma(:, trl); % computed by sBOSC_aperiodic
    else
        sigma = rms(aperiodic.trial{trl}, 2);
    end
    data.trial{trl}      = data.trial{trl} ./ sigma;
    aperiodic.trial{trl} = aperiodic.trial{trl} ./ sigma;
end

%% Resampling (optional)
if ~isempty(cfg.resamplefs) && data.fsample > cfg.resamplefs
    cfgres            = [];
    cfgres.resamplefs = cfg.resamplefs;
    data      = ft_resampledata(cfgres, data);
    aperiodic = ft_resampledata(cfgres, aperiodic);
end
fsample = data.fsample;

%% Time-frequency coefficients and threshold
nVox  = size(data.trial{1}, 1);
nTime = length(data.time{1});

% Trials one after the other in sampleinfo
start_samples = (0:nTrials-1)' * nTime + 1;
end_samples   = start_samples + nTime - 1;
data.sampleinfo      = [start_samples, end_samples];
aperiodic.sampleinfo = [start_samples, end_samples];

if ~ondisk
    fourierspctrm = zeros(nTrials, nVox, nFrex, nTime, 'like', complex(single(0)));   % complex single
else
    fourierspctrm = sBOSC_tfdisk('create', cfg.tfdir, nVox, nFrex, nTime, nTrials);   % on disk, one file per frequency
end
frex     = zeros(1, nFrex);
thshld   = zeros(nFrex, 1, 'single');

% One frequency at a time to limit memory
for fx = 1:nFrex
    cfgfreq            = [];
    cfgfreq.method     = 'mtmconvol';
    cfgfreq.taper      = 'hanning';
    cfgfreq.output     = 'pow';
    cfgfreq.foi        = Frex(fx);
    cfgfreq.toi        = 'all';
    cfgfreq.t_ftimwin  = cfg.frex_window ./ Frex(fx);
    cfgfreq.pad        = 'nextpow2';
    cfgfreq.keeptrials = 'yes';

    % Data: complex coefficients
    cfgfreq.output = 'fourier';
    freq = ft_freqanalysis(cfgfreq, data);
    if ~ondisk
        fourierspctrm(:, :, fx, :) = single(freq.fourierspctrm);
    else
        X = permute(reshape(single(freq.fourierspctrm), [nTrials, nVox, nTime]), [2 3 1]);   % trials one after the other
        sBOSC_tfdisk('write', fourierspctrm, fx, reshape(X, [nVox, nTime * nTrials]));
        clear X
    end
    cfgfreq.output = 'pow';
    frex(fx) = freq.freq;
    clear freq

    % Aperiodic signal: the threshold is a percentile of its power
    freqaperiodic = ft_freqanalysis(cfgfreq, aperiodic);
    thshld(fx) = prctile(single(freqaperiodic.powspctrm(:)), cfg.apthshld);
    clear freqaperiodic
end

thshld = repmat(thshld', nVox, 1);

end
