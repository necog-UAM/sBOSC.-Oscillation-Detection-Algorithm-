function aperiodic_data = sBOSC_aperiodic(data, cfg)

%% sBOSC_aperiodic
% Estimates the aperiodic (1/f) component of source-reconstructed data and reconstructs
% it as a time series.
%
% Description:
% This function:
%   1. Computes the power spectrum of each voxel: Welch over the whole recording (continuous),
%    or the average of the periodograms of all trials (trials).
%   2. Fits specparam (FOOOF) to each spectrum to model the oscillatory peaks.
%   3. Rebuilds the aperiodic time series by inverse FFT with the aperiodic spectrum:
%    - random phase  : in a single block (whole recording, or each trial). The same random
%                      phase shift is added to all voxels, so the correlation between voxels
%                      is kept.
%    - original phase: with a bank of filters in each block, so that transient oscillations
%                      are attenuated. Each narrow-band filter keeps the instantaneous phase of
%                      the data and takes the envelope of the random-phase signal in that
%                      filter, which keeps the natural fluctuations of the background. The
%                      spectrum is then matched to the aperiodic spectrum, with one correction
%                      for all trials.
%
% A single aperiodic spectrum is estimated for the whole recording, so the aperiodic background
% is assumed to be stationary.
%
% Requirements: specparam is run with the FOOOF_matlab code of Brainstorm (process_fooof),
% which must be on the path (ft_hastoolbox('brainstorm')). With the
% Optimization Toolbox the peaks are fitted with constraints (fmincon).
%
% Input Arguments:
%
% data : [struct] Source-reconstructed data in FieldTrip format, with .trial and .fsample
%        (output of sBOSC_beamforming or sBOSC_SimulateBeamformer). All trials must have the
%        same number of voxels and samples.
%
% cfg  : [struct] Configuration structure with the following fields:
%
%   datatype   : [string] 'continuous' (the whole recording as a single block) or 'trials'
%                (each trial is a block). (Default: 'continuous' if data has one trial,
%                'trials' otherwise)
%   keep_phase : [logical] Phase of the reconstructed aperiodic signal:
%                false : random phase.
%                true  : original phase of the data.
%                (Default: false)
%   cycles     : [numeric] Only with keep_phase = true. Duration of the filters, in cycles of
%                their frequency. Fewer cycles attenuate short oscillations more, but the
%                threshold drops slightly. (Default: 10)
%   welchwin   : [numeric] Only with continuous data. Length (s) of the Welch segments used to
%                compute the spectrum. If the recording is shorter than twice this length, half
%                the recording is used. (Default: 2)
%   parallel   : [string or numeric] 'yes', 'no' or number of workers. Shares the specparam
%                fits out among the cores (Parallel Computing Toolbox). (Default: 'no')
%
%   specparam options:
%   fooof      : [struct] Options used to model the peaks. Optional fields:
%       - .freq_range        : [min max] Fit range (Hz). The aperiodic spectrum replaces the
%                              data only within this range, so it must contain cfg.frex of
%                              sBOSC_timefreq. Lower limit: above 0 and not below the first
%                              frequency of the spectrum (1/welchwin, 0.5 Hz with 2-s segments;
%                              1/trial length for trials). Upper limit: Nyquist frequency
%                              (fsample/2). (Default: [1 45], limited to the frequencies of
%                              the spectrum)
%       - .aperiodic_mode    : [string] 'fixed' or 'knee'. (Default: 'knee')
%       - .max_peaks         : [numeric] Maximum number of peaks. (Default: 8)
%       - .peak_width_limits : [min max] Peak width (Hz). (Default: [0.5 12])
%       - .min_peak_height   : [numeric] Minimum peak height above the aperiodic fit, in log10
%                              power units (0.1 = 1 dB). (Default: 0.2)
%       - .peak_threshold    : [numeric] Relative peak threshold, in SD of the flattened
%                              spectrum. (Default: 2)
%       - .border_threshold  : [numeric] Peaks closer than this (in SD of the peak) to the
%                              edges of the fit range are not removed. (Default: 1)
%       - .peak_type         : [string] 'gaussian' or 'cauchy'. (Default: 'gaussian')
%
% Output Arguments:
%
% aperiodic_data : [struct] The input data with the aperiodic signal instead of the data:
%     .trial{trl} : [nVox x nSamples] aperiodic signal of each voxel
%     .cfg        : the cfg used, with the default values added
%     .fit        : aperiodic spectrum:
%         .apspec    : [nVox x nFitFreqs] aperiodic power of each voxel
%         .fFit      : [1 x nFitFreqs] frequencies of the fit range (Hz)
%         .welch_win : length of the Welch segments (samples)
%         .fooof     : specparam options used in the fit
%     .sigma      : [nVox x nTrials] RMS of the aperiodic signal of each voxel and trial, used
%                   to correct the bias towards the centre of the head (sBOSC_timefreq)
%

%% Input data
if nargin < 2; cfg = []; end
if ~isstruct(data) || ~isfield(data, 'trial') || ~isfield(data, 'fsample')
    error('sBOSC:InvalidInput', 'Input "data" must be a FieldTrip structure with .trial and .fsample fields.');
end

%% Defaults

% Datatype: from the number of trials if not given
if ~isfield(cfg, 'datatype')
    if isscalar(data.trial)
        cfg.datatype = 'continuous';
        warning('sBOSC:DefaultParam', 'cfg.datatype not specified. Defaulting to "continuous".');
    else
        cfg.datatype = 'trials';
        warning('sBOSC:DefaultParam', 'cfg.datatype not specified. Defaulting to "trials".');
    end
end
if ~any(strcmp(cfg.datatype, {'continuous', 'trials'}))
    error('sBOSC:InvalidInput', 'cfg.datatype must be ''continuous'' or ''trials''.');
end

if ~isfield(cfg, 'keep_phase') || isempty(cfg.keep_phase), cfg.keep_phase = false; end
if ~isfield(cfg, 'cycles') || isempty(cfg.cycles), cfg.cycles = 10; end
if ~isscalar(cfg.cycles) || cfg.cycles <= 0
    error('sBOSC:InvalidInput', 'cfg.cycles must be a positive scalar.');
end
if strcmp(cfg.datatype, 'continuous') && (~isfield(cfg, 'welchwin') || isempty(cfg.welchwin))
    cfg.welchwin = 2;
end

fs = data.fsample;
aperiodic_data = data;

%% Blocks: the whole recording (continuous) or each trial (trials)
switch cfg.datatype
    case 'continuous'
        blocks = data.trial(1);

    case 'trials'
        sz = cellfun(@size, data.trial, 'UniformOutput', false);
        if numel(unique(cellfun(@(x) x(1), sz))) > 1 || numel(unique(cellfun(@(x) x(2), sz))) > 1
            error('sBOSC:DimError', 'All trials must have the same number of voxels and samples.');
        end
        blocks = data.trial;
end

%% Aperiodic spectrum: a single estimate from all blocks, or the one already estimated (cfg.fit)
if isfield(cfg, 'fit') && ~isempty(cfg.fit)
    fit = cfg.fit;
    cfg = rmfield(cfg, 'fit');
    if size(fit.apspec, 1) ~= size(blocks{1}, 1)
        error('sBOSC:InvalidInput', 'cfg.fit has %d voxels and the data %d.', size(fit.apspec, 1), size(blocks{1}, 1));
    end
else
    fit = fit_aperiodic(blocks, fs, cfg);
end

%% Aperiodic time series
% Random phase
random_signal = aperiodic2time(blocks, fs, fit);

if cfg.keep_phase
    % Original phase: bank of filters. The mean of each block is removed, as with random phase
    aperiodic_data.trial = filterbank2time(blocks, random_signal, fs, cfg, fit);
    aperiodic_data.trial = cellfun(@(x) x - mean(x, 2), aperiodic_data.trial, 'UniformOutput', false);
else
    aperiodic_data.trial = random_signal;
end

%% Output
% Configuration and aperiodic spectrum used. cfg.fooof: the specparam options of the fit
aperiodic_data.cfg = cfg;
if isfield(fit, 'fooof'), aperiodic_data.cfg.fooof = fit.fooof; end
aperiodic_data.fit = fit;

% RMS of the aperiodic signal of each voxel and trial (sigma). sBOSC_timefreq uses it to correct
% the centre of the head bias
aperiodic_data.sigma = cell2mat(cellfun(@(x) rms(x, 2), aperiodic_data.trial, 'UniformOutput', false));


end

%  Aperiodic spectrum: Welch -> specparam -> spectrum without the modelled peaks
function fit = fit_aperiodic(blocks, fs, cfg)
% blocks: cell array of [nVox x nTime] matrices (the whole recording, or all trials)
% fit   : .fFit      frequencies of the specparam fit range (Hz)
%         .apspec    [nVox x nFitFreqs] aperiodic power per Welch bin
%         .welch_win Welch segment length (samples)
%         .fooof     specparam options used

    nBlocks = numel(blocks);
    [nVoxblock, nfft] = size(blocks{1});

    % Voxels are processed in chunks to limit memory
    chunk   = max(1, min(nVoxblock, floor(2e7 / (16 * nfft))));
    vStarts = 1:chunk:nVoxblock;

    % Spectrum for specparam, on the Welch grid
    % Continuous: Welch segments of cfg.welchwin within the block
    % Trials: one Hanning-tapered periodogram of each whole trial, averaged over trials

    if strcmp(cfg.datatype, 'continuous')
        welch_win = min(round(min(cfg.welchwin, (nfft/fs) / 2) * fs), nfft);
    else
        welch_win = nfft;
    end
    limw = floor(welch_win/2) + 1;
    frqw = (0:limw-1) * (fs / welch_win);

    mean_pow_w = zeros(nVoxblock, limw);
    for b = 1:nBlocks
        for v0 = vStarts
            vIdx = v0 : min(v0 + chunk - 1, nVoxblock);
            [pxx, ~] = pwelch(blocks{b}(vIdx, :)', hanning(welch_win), [], welch_win, fs);
            mean_pow_w(vIdx, :) = mean_pow_w(vIdx, :) + pxx';
        end
    end
    mean_pow_w = mean_pow_w / nBlocks * (fs/welch_win);

    % specparam

    % Input for the Brainstorm wrapper (all frequencies but DC)
    TF = zeros(nVoxblock, 1, limw-1);
    TF(:, 1, :) = double(mean_pow_w(:, 2:end));

    % specparam options
    opts = get_fooof_options(frqw, cfg);

    % specparam
    nw = parallel_workers(cfg);
    if nw > 0
        % Voxels split into chunks, one specparam call per chunk, chunks shared out among workers
        nCh   = min(nVoxblock, 4 * nw);
        edges = round(linspace(0, nVoxblock, nCh + 1));
        TFc   = cell(1, nCh);
        for k = 1:nCh, TFc{k} = TF(edges(k)+1:edges(k+1), :, :); end
        fFc = cell(1, nCh); fgc = cell(1, nCh);
        frq = frqw(2:end); hasOpt = opts.hasOptimTools;
        parfor (k = 1:nCh, nw)
            [fFc{k}, fgc{k}] = process_fooof("FOOOF_matlab", TFc{k}, frq, opts, hasOpt);
        end
        fFit = fFc{1};
        fgc  = cellfun(@(x) x(:), fgc, 'UniformOutput', false);
        fg   = vertcat(fgc{:});
    else
        [fFit, fg] = process_fooof("FOOOF_matlab", TF, frqw(2:end), opts, opts.hasOptimTools);
    end

    % Model of the peaks of each voxel.
    fFit    = fFit(:)';
    peakfit = zeros(nVoxblock, numel(fFit));
    for v = 1:nVoxblock
        P = fg(v).peak_params;  % [centre (Hz), height (log10), sd (Hz)]
        if ~isempty(P)
            P = P((P(:,1) - opts.freq_range(1)) > opts.border_threshold * P(:,3) & ...
                  (opts.freq_range(2) - P(:,1)) > opts.border_threshold * P(:,3), :);
        end
        logpk = zeros(size(fFit));
        for j = 1:size(P,1)
            if strcmp(opts.peak_type, 'cauchy')
                logpk = logpk + P(j,2) ./ (1 + ((fFit - P(j,1)) / P(j,3)).^2);
            else
                logpk = logpk + P(j,2) * exp(-((fFit - P(j,1)) / P(j,3)).^2 / 2);
            end
        end
        peakfit(v, :) = 10.^logpk;
    end

    % Aperiodic spectrum: power spectrum with the modelled peaks removed [nVox x nFitFreqs]
    [~, ifr] = min(abs(frqw(:) - fFit), [], 1); % fit frequencies on the Welch grid
    fit.apspec    = mean_pow_w(:, ifr) ./ peakfit;
    fit.fFit      = fFit;
    fit.welch_win = welch_win;
    fit.fooof     = rmfield(opts, {'return_spectrum', 'hasOptimTools'});   % options used
end

%  Aperiodic time series with random phase (inverse FFT of the aperiodic spectrum)
function aperiodic_blocks = aperiodic2time(blocks, fs, fit)
% blocks: cell array of [nVox x nTime] matrices (the whole recording, or all trials)
% fit   : output of fit_aperiodic
% aperiodic_blocks: cell array with the random-phase aperiodic signal of each block

    nBlocks = numel(blocks);
    [nVoxblock, nfft] = size(blocks{1});

    if mod(nfft, 2) == 0
        limit = nfft/2 + 1;
        is_even = true;
    else
        limit = (nfft+1)/2;
        is_even = false;
    end
    frq = (0:limit-1) * (fs / nfft);

    % Voxels are processed in chunks to limit memory
    chunk   = max(1, min(nVoxblock, floor(2e7 / (16 * nfft))));
    vStarts = 1:chunk:nVoxblock;

    % Aperiodic fit on the frequency grid of this block, as power per bin
    frq_all = frq(2:end);
    idxFit = find(frq_all >= fit.fFit(1) & frq_all <= fit.fFit(end));
    apspec = 10 .^ interp1(log10(fit.fFit(:)), log10(fit.apspec'), log10(frq_all(idxFit)'))';
    apspec = apspec * (fit.welch_win / nfft);

    % IFFT reconstruction (per block and voxel chunk)
    aperiodic_blocks = cell(1, nBlocks);

    for b = 1:nBlocks
        aperiodic_blocks{b} = zeros(nVoxblock, nfft);

        % Random phase shift for each frequency
        phase_shift = 2 * pi * rand(1, limit - 1);

        for v0 = vStarts
            vIdx = v0 : min(v0 + chunk - 1, nVoxblock);

            % FFT of this block and voxel chunk
            data_fft = fft(blocks{b}(vIdx, :), [], 2);

            % Single-sided power
            amp_fft = abs(data_fft(:, 1:limit)) ./ nfft;
            if is_even
                amp_fft(:, 2:end-1) = 2 * amp_fft(:, 2:end-1);   % exclude DC and Nyquist
            else
                amp_fft(:, 2:end)   = 2 * amp_fft(:, 2:end);     % exclude DC
            end
            pow_fft = (amp_fft.^2) / 2;
            pow_fft(:, 1) = amp_fft(:, 1).^2;                    % DC
            if is_even; pow_fft(:, end) = amp_fft(:, end).^2; end % Nyquist

            recap_pow = pow_fft;
            recap_pow(:, 1 + idxFit) = apspec(vIdx, :);
            recap_pow(:, 1) = 0;         % DC removed: the aperiodic signal has zero mean

            % Recover amplitude
            recap_ampl = recap_pow;
            if is_even
                recap_ampl(:, 2:end-1) = recap_pow(:, 2:end-1) ./ 2;
            else
                recap_ampl(:, 2:end) = recap_pow(:, 2:end) ./ 2;
            end
            recap_ampl = sqrt(recap_ampl) * nfft;

            % Random phase: phase of the data plus the same random shift in all voxels
            dataphase = angle(data_fft(:, 1:limit));
            nyq = dataphase(:, end);
            dataphase(:, 2:end) = dataphase(:, 2:end) + phase_shift;
            if is_even
                dataphase(:, end) = nyq; % Nyquist must stay real
            end

            positivefx = recap_ampl .* exp(1i * dataphase);

            % Mirror positive frequencies for IFFT (excluding Nyquist)
            if is_even
                fullspectra = [positivefx, conj(fliplr(positivefx(:, 2:end-1)))];
            else
                fullspectra = [positivefx, conj(fliplr(positivefx(:, 2:end)))];
            end

            % IFFT
            aperiodic_blocks{b}(vIdx, :) = real(ifft(fullspectra, nfft, 2));
        end
    end
end


%  Aperiodic time series with the original phase (bank of filters)
function aperiodic = filterbank2time(blocks, random_blocks, fs, cfg, fit)
% blocks       : cell array of [nVox x nTime] matrices (the whole recording, or all trials)
% random_blocks: cell array with the random-phase aperiodic signal of each block
% aperiodic    : cell array. Phase of the data, envelope of the random-phase signal in each
%                filter. Outside the bank the data is kept, as in aperiodic2time

    nBlocks = numel(blocks);
    [nVox, nTime] = size(blocks{1});
    frq = (0:nTime-1) * fs / nTime;
    pos = find(frq > 0 & frq < fs/2);

    % Overlapping log-spaced filters of cfg.cycles cycles, or the cycles that fit in the block,
    % which sum to one. The bank starts two octaves below the fit range, so that the step between
    % filtered and unfiltered data stays away from the frequencies of interest
    duration = nTime / fs;
    fmin     = fit.fFit(1) / 4;
    centres  = fmin;
    while true
        next = centres(end) * exp(0.44 / min(cfg.cycles, duration * centres(end)));
        if next > fit.fFit(end), break; end
        centres(end + 1) = next;
    end
    widths  = 0.88 ./ min(cfg.cycles, duration * centres(:));  % half-power width (log frequency)
    filters = exp(-(log(frq(pos)) - log(centres(:))).^2 ./ (2 * (widths/2.355).^2));
    inBank  = frq(pos) >= fmin & frq(pos) <= fit.fFit(end);
    filters(:, ~inBank) = 0;
    filters(:, inBank)  = filters(:, inBank) ./ sum(filters(:, inBank), 1);

    outBank = true(1, nTime);
    outBank(pos(inBank)) = false;
    outBank(nTime + 2 - pos(inBank)) = false;

    % Voxels are processed in chunks to limit memory
    chunk     = max(1, min(nVox, floor(2e7 / (16 * nTime))));
    aperiodic = repmat({zeros(nVox, nTime)}, 1, nBlocks);
    weights   = filters.^2;

    for v0 = 1:chunk:nVox
        vIdx = v0 : min(v0 + chunk - 1, nVox);
        power_random = 0;
        power_block  = 0;

        for b = 1:nBlocks
            data_fft   = fft(double(blocks{b}(vIdx, :)), [], 2);
            random_fft = fft(double(random_blocks{b}(vIdx, :)), [], 2);

            % Analytic signal of each filter: phase of the data, envelope of the random-phase signal
            block = real(ifft(data_fft .* outBank, [], 2));
            for c = 1:numel(centres)
                analytic = zeros(1, nTime);
                analytic(pos) = 2 * filters(c, :);
                band     = ifft(data_fft .* analytic, [], 2);
                envelope = abs(ifft(random_fft .* analytic, [], 2));
                block    = block + real(band ./ max(abs(band), eps)) .* envelope;
            end
            aperiodic{b}(vIdx, :) = block;

            block_fft    = fft(block, [], 2);
            power_random = power_random + abs(random_fft(:, pos)).^2 * weights';
            power_block  = power_block + abs(block_fft(:, pos)).^2 * weights';
        end

        % Power of the random-phase signal in each filter, without changing the phase. A single
        % correction for all blocks. The filters keep the resolution at low frequencies, where
        % most of the RMS lies
        gain     = sqrt(power_random ./ power_block);
        gain     = gain * filters + (1 - sum(filters, 1));
        fullgain = ones(numel(vIdx), nTime);
        fullgain(:, pos) = gain;
        fullgain(:, nTime + 2 - pos) = gain;
        for b = 1:nBlocks
            aperiodic{b}(vIdx, :) = real(ifft(fft(aperiodic{b}(vIdx, :), [], 2) .* fullgain, [], 2));
        end
    end
end




%  specparam options: those of cfg.fooof, or the defaults
function opt = get_fooof_options(frequency_range, cfg)

    % Brainstorm dependency (FOOOF_matlab and bst_prctile)
    if exist('ft_hastoolbox', 'file')
        try
            ft_hastoolbox('brainstorm', 1);
        catch
        end
    end
    if ~exist('process_fooof', 'file')
        error('sBOSC:MissingDependency', ['specparam needs process_fooof.m (Brainstorm), which is not ' ...
            'on the path. Add Brainstorm, or the folder that contains process_fooof.m, to the path.']);
    end

    % Fix to Nyquist (If not added +0.5, it gets masked)
    frequency_range(end) = frequency_range(end) + 0.5;

    % Default fit range, limited to the available frequencies
    sbosc_range = [max(1, frequency_range(2)), min(45, frequency_range(end))];

    % Use cfg.fooof
    if isfield(cfg, 'fooof'), user_opts = cfg.fooof; else, user_opts = []; end

    % Helper function
    if exist('ft_getopt', 'file')
        val = @(name, def) ft_getopt(user_opts, name, def);
    else
        val = @(name, def) get_opt_manual(user_opts, name, def);
    end

    opt = [];
    opt.freq_range          = val('freq_range',          sbosc_range);
    opt.peak_width_limits   = val('peak_width_limits',   [0.5 12]);
    opt.max_peaks           = val('max_peaks',           8);
    opt.min_peak_height     = val('min_peak_height',     0.2);       % log10 power units (0.2 = 2 dB)
    opt.aperiodic_mode      = val('aperiodic_mode',      'knee');
    opt.peak_threshold      = val('peak_threshold',      2);         % SD of the flattened spectrum
    opt.border_threshold    = val('border_threshold',    1);         % peak distance to the edges (SD of the peak)
    opt.power_line          = val('power_line',          'inf');     % 'inf' = do not exclude line-noise frequencies
    opt.peak_type           = val('peak_type',           'gaussian');
    opt.proximity_threshold = val('proximity_threshold', 2);         % minimum distance between peaks (SD of the peaks)
    opt.guess_weight        = val('guess_weight',        'none');    % ignored when fmincon is available
    opt.thresh_after        = val('thresh_after',        true);      % applied only without the Optimization Toolbox
    opt.return_spectrum     = 0;                                     % do not store the input spectrum in fg

    % Check Bounds
    if (any(opt.freq_range < 0) || opt.freq_range(1) >= opt.freq_range(2))
        error('FOOOF:Config', 'Invalid Frequency range in FOOOF options.');
    end

    % Optimization Toolbox: constrained fit (fmincon) if available
    opt.hasOptimTools = double(exist('fmincon', 'file') ~= 0);
end

%  Field of a struct, or a default value if it is missing
function val = get_opt_manual(st, name, def)
    if isfield(st, name)
        val = st.(name);
    else
        val = def;
    end
end

%  Number of workers for specparam (0 = serial).
function nw = parallel_workers(cfg)
    nw = 0;
    if ~isfield(cfg, 'parallel') || isempty(cfg.parallel), return, end
    p = cfg.parallel;
    if ischar(p) || isstring(p)
        if strcmpi(p, 'no'), return
        elseif strcmpi(p, 'yes'), want = Inf;
        else, error('sBOSC:InvalidInput', 'cfg.parallel must be ''yes'', ''no'' or a number of workers.');
        end
    elseif islogical(p) && isscalar(p)
        if ~p, return, end
        want = Inf;
    elseif isnumeric(p) && isscalar(p) && p >= 0
        if p <= 1, return, end
        want = p;
    else
        error('sBOSC:InvalidInput', 'cfg.parallel must be ''yes'', ''no'' or a number of workers.');
    end
    if isempty(ver('parallel')) || ~license('test', 'Distrib_Computing_Toolbox')
        warning('sBOSC:NoParallel', 'Parallel Computing Toolbox not available. Running specparam in serial.');
        return
    end
    try
        pool = gcp('nocreate');
        if isempty(pool)
            if isinf(want), pool = parpool; else, pool = parpool(want); end
        end
        nw = min(want, pool.NumWorkers);
    catch err
        warning('sBOSC:NoParallel', 'Parallel pool could not be started (%s). Running specparam in serial.', err.message);
        nw = 0;
    end
end
