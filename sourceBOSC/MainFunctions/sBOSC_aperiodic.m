function aperiodic_data = sBOSC_aperiodic(data, cfg)

%% sBOSC_aperiodic
% Estimates the aperiodic (1/f) component of source-reconstructed data and reconstructs
% it as a time series.
%
% Description:
%   1- A power spectrum of each voxel is computed from the whole recording (Welch) or,
%      for trials, as the average of the spectra of all trials.
%   2- specparam (FOOOF) is fitted to each spectrum to model the oscillatory peaks.
%      The aperiodic spectrum is the power spectrum with the modelled peaks removed.
%      Peaks at the edges of the fit range are not removed, since they model the curvature
%      of the aperiodic component. Outside the fit range the spectrum is kept, so cfg.frex
%      in sBOSC_timefreq must lie within the fit range.
%   3- The aperiodic time series is rebuilt by inverse FFT with the aperiodic spectrum:
%      - random phase  : in a single block (whole recording, or each trial).
%      - original phase: with a bank of filters in each block (whole recording, or each
%                        trial), so that transient oscillations are attenuated. Each
%                        narrow-band filter keeps the instantaneous phase of the data and
%                        takes the envelope of the random-phase signal in that filter, which
%                        keeps the natural fluctuations of the background. The spectrum is
%                        then matched to the aperiodic spectrum, with one correction for all
%                        trials. The amplitude of the data is not kept.
%   A single aperiodic spectrum is estimated for the whole recording, so the aperiodic
%   background is assumed to be stationary.
%
%   Amount of data: with few data the mean spectrum is noisy and specparam models some of the
%   noise as peaks. Removing them leaves the aperiodic spectrum, and therefore the threshold of
%   sBOSC_timefreq, too low, so more background episodes are detected; the FDR of sBOSC_fdr is
%   then optimistic, since its control uses the same aperiodic spectrum. In tests with 1/f noise,
%   data / aperiodic power above 8 Hz was 1.13-1.19 with 10 trials, 1.04-1.06 with 20 trials and
%   1.00 with 30 or more trials (1-4 s each); for continuous data, 1.10-1.20 with 6 s and 1.00
%   with 10 s or more. A warning is given below 30 trials or 10 s.
%
% Input Arguments:
% - data : [struct] Source-reconstructed data in FieldTrip format.
%          Trials must all have the same length.
%
% - cfg  : [struct] Configuration structure with fields:
%
%        cfg.datatype     : [string] 'continuous' or 'trials'.
%
%        cfg.keep_phase   : [logical] Phase of the reconstructed aperiodic signal.
%                               false: random phase. Transient oscillations are removed.
%                               true : original phase of the data. Transient oscillations
%                                      are attenuated, not removed.
%                           [Default: false].
%
%        cfg.cycles       : [scalar] (cfg.keep_phase = true only). Duration of the filters, in
%                           cycles of their frequency. Fewer cycles attenuate short oscillations
%                           more, but the threshold drops slightly. Frequencies where these
%                           cycles do not fit in the block use the cycles that fit:
%                           min(cfg.cycles, block duration x frequency).
%                           [Default: 10].
%
%        cfg.welchwin     : [scalar] (continuous data only). Length (s) of the Welch segments
%                           used to compute the spectrum of the whole recording.
%                           [Default: 2].
%
%        cfg.fooof        : [struct] specparam options, used to model the peaks.
%
%                           - .freq_range        : [min max] fit range (Hz). The aperiodic
%                                                  spectrum replaces the data only within this
%                                                  range, so it must contain cfg.frex.
%                                                  Lower limit: above 0 and not below the first
%                                                  frequency of the spectrum (1/cfg.welchwin,
%                                                  0.5 Hz with 2-s segments; 1/trial length for
%                                                  trials). Below 1 Hz there are few spectral
%                                                  bins and slow drifts dominate.
%                                                  Upper limit: Nyquist frequency (fsample/2).
%                                                  [Default: [1 45]].
%                           - .aperiodic_mode    : 'fixed' or 'knee'. 
%                                                  [Default: 'knee'].
%                           - .max_peaks         : maximum number of peaks. 
%                                                  [Default: 8].
%                           - .peak_width_limits : [min max] peak width (Hz).
%                                                  [Default: [0.5 12]].
%                           - .min_peak_height   : minimum peak height above the aperiodic
%                                                  fit, in log10 power units (0.1 = 1 dB).
%                                                  [Default: 0.2].
%                           - .peak_threshold    : relative peak threshold (SD of the
%                                                  flattened spectrum). [Default: 2].
%
%        cfg.fit          : [struct] Aperiodic spectrum already estimated from the same data
%                           (the .fit output of a previous call). specparam is not fitted
%                           again; only the time series is rebuilt. Used by sBOSC_fdr.
%                           [Default: none, specparam is fitted].
%
%        cfg.parallel     : 'yes', 'no' or number of workers. Shares the specparam fits out
%                           among the cores (Parallel Computing Toolbox). Same result as in
%                           serial. Starting the pool takes about 30 s the first time in a
%                           MATLAB session, so it pays off with many voxels or several calls.
%                           Without the toolbox, or if the pool cannot start, it runs in
%                           serial with a warning. Not used when cfg.fit is given.
%                           [Default: 'no'].
%
% Output:
% - aperiodic_data : [struct] FieldTrip structure with the aperiodic time series.
%                    .trial{trl} : [nVox x nTime] aperiodic signal of each voxel.
%                    .cfg        : configuration used.
%                    .fit        : aperiodic spectrum estimated by specparam
%                                  (.apspec [nVox x nFreqs], .fFit, .welch_win).
%

% -------------------------------------------------------- %
% 0. Input Handling
% -------------------------------------------------------- %
if nargin < 2; cfg = []; end

% FieldTrip Format
if ~isstruct(data) || ~isfield(data, 'trial') || ~isfield(data, 'fsample')
    error('sBOSC:InvalidInput', 'Input "data" must be a FieldTrip structure with .trial and .fsample fields.');
end

% -------------------------------------------------------- %
% 1. Defaults
% -------------------------------------------------------- %

% 1.1 Datatype
if ~isfield(cfg, 'datatype')
    if length(data.trial) == 1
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

% 1.2 Phase of the reconstructed aperiodic signal
if ~isfield(cfg, 'keep_phase') || isempty(cfg.keep_phase)
    cfg.keep_phase = false;
end

% 1.3 Filter duration (original phase)
if ~isfield(cfg, 'cycles') || isempty(cfg.cycles)
    cfg.cycles = 10;
end
if ~isscalar(cfg.cycles) || cfg.cycles <= 0
    error('sBOSC:InvalidInput', 'cfg.cycles must be a positive scalar.');
end

% 1.4 Welch segment length (continuous)
if strcmp(cfg.datatype, 'continuous')
    if ~isfield(cfg, 'welchwin') || isempty(cfg.welchwin)
        cfg.welchwin = 2;
    end
end

% -------------------------------------------------------- %
% 2. Data preparation
% -------------------------------------------------------- %

fs = data.fsample;

% Initialize output
aperiodic_data = data;

% -------------------------------------------------------- %
% 3. Continuous or trials
% -------------------------------------------------------- %

switch cfg.datatype

    %% Case: continuous. The whole recording as a single block.
    case 'continuous'

        blocks = data.trial(1);

    %% Case: trials. Each trial is a block.
    case 'trials'

        sz = cellfun(@size, data.trial, 'UniformOutput', false);
        if numel(unique(cellfun(@(x) x(1), sz))) > 1 || numel(unique(cellfun(@(x) x(2), sz))) > 1
            error('sBOSC:DimError', 'All trials must have the same number of voxels and samples.');
        end

        blocks = data.trial;
end

% Too few data: the mean spectrum is noisy and specparam models noise as peaks (see the help)
if strcmp(cfg.datatype, 'trials') && numel(blocks) < 30
    warning('sBOSC:FewData', ['Only %d trials. With fewer than 30 trials specparam can model noise as ' ...
        'peaks, so the aperiodic signal is too low (up to 15-20%% above 8 Hz with 10 trials) and the ' ...
        'threshold too. See the help of sBOSC_aperiodic.'], numel(blocks));
elseif strcmp(cfg.datatype, 'continuous') && size(blocks{1}, 2) / fs < 10
    warning('sBOSC:FewData', ['Only %.1f s of data. With less than 10 s specparam can model noise as ' ...
        'peaks, so the aperiodic signal is too low (up to 15-20%% above 8 Hz with 6 s) and the ' ...
        'threshold too. See the help of sBOSC_aperiodic.'], size(blocks{1}, 2) / fs);
end

% Single aperiodic estimate from all blocks, or the one already estimated (cfg.fit)
if isfield(cfg, 'fit') && ~isempty(cfg.fit)
    fit = cfg.fit;
    cfg = rmfield(cfg, 'fit');
    if size(fit.apspec, 1) ~= size(blocks{1}, 1)
        error('sBOSC:InvalidInput', 'cfg.fit has %d voxels and the data %d.', size(fit.apspec, 1), size(blocks{1}, 1));
    end
else
    fit = fit_aperiodic(blocks, fs, cfg);
end

% Random phase
random_signal = aperiodic2time(blocks, fs, fit);

if cfg.keep_phase
    % Original phase: bank of filters. The mean of each block is removed, as with random phase
    aperiodic_data.trial = filterbank2time(blocks, random_signal, fs, cfg, fit);
    aperiodic_data.trial = cellfun(@(x) x - mean(x, 2), aperiodic_data.trial, 'UniformOutput', false);
else
    aperiodic_data.trial = random_signal;
end

% Configuration and aperiodic spectrum used
aperiodic_data.cfg = cfg;
aperiodic_data.fit = fit;

end

% -------------------------------------------------------- %
% Local function: Welch -> specparam -> aperiodic spectrum
% -------------------------------------------------------- %

function fit = fit_aperiodic(blocks, fs, cfg)
% blocks: cell array of [nVox x nTime] matrices (the whole recording, or all trials)
% fit   : .fFit      frequencies of the specparam fit range (Hz)
%         .apspec    [nVox x nFitFreqs] aperiodic power per Welch bin
%         .welch_win Welch segment length (samples)

    nBlocks = numel(blocks);
    [nVoxblock, nfft] = size(blocks{1});

    % Voxels are processed in chunks to limit memory
    chunk   = max(1, min(nVoxblock, floor(2e7 / (16 * nfft))));
    vStarts = 1:chunk:nVoxblock;

    %% 1. Spectrum for specparam, on the Welch grid
    % Continuous: Welch segments of cfg.welchwin within the block
    % Trials    : one Hanning-tapered periodogram of each whole trial, averaged over trials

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

    %% 2. specparam

    % Input for the Brainstorm wrapper (all frequencies but DC)
    TF = zeros(nVoxblock, 1, limw-1);
    TF(:, 1, :) = double(mean_pow_w(:, 2:end));

    % specparam options
    opts = get_fooof_options(frqw, cfg);

    % specparam (each voxel is fitted independently, so splitting voxels among workers gives
    % the same result)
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

    % Model of the peaks of each voxel, without the peaks at the edges of the fit range.
    % Edge peaks model the curvature of the aperiodic component, not oscillations (FOOOF border
    % rule, not applied by the Brainstorm wrapper when the Optimization Toolbox is used).
    fFit    = fFit(:)';
    peakfit = zeros(nVoxblock, numel(fFit));
    for v = 1:nVoxblock
        P = fg(v).peak_params;                                % [centre (Hz), height (log10), sd (Hz)]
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
    % (the parametric aperiodic fit does not follow the curvature of the spectrum)
    [~, ifr] = min(abs(frqw(:) - fFit), [], 1);              % fit frequencies on the Welch grid
    fit.apspec    = mean_pow_w(:, ifr) ./ peakfit;
    fit.fFit      = fFit;
    fit.welch_win = welch_win;
end

% -------------------------------------------------------- %
% Local function: aperiodic fit -> IFFT reconstruction
% -------------------------------------------------------- %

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

    %% 3. IFFT reconstruction (per block and voxel chunk)

    aperiodic_blocks = cell(1, nBlocks);

    for b = 1:nBlocks
        aperiodic_blocks{b} = zeros(nVoxblock, nfft);

        for v0 = vStarts
            vIdx = v0 : min(v0 + chunk - 1, nVoxblock);
            nv   = numel(vIdx);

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
            recap_pow(:, 1) = 0;                                 % DC removed: the aperiodic signal has zero mean

            % Recover amplitude
            recap_ampl = recap_pow;
            if is_even
                recap_ampl(:, 2:end-1) = recap_pow(:, 2:end-1) ./ 2;
            else
                recap_ampl(:, 2:end) = recap_pow(:, 2:end) ./ 2;
            end
            recap_ampl = sqrt(recap_ampl) * nfft;

            % Random phase
            dataphase = angle(data_fft(:, 1:limit));
            nyq = dataphase(:, end);
            dataphase(:, 2:end) = 2 * pi * rand(nv, limit - 1);
            if is_even
                dataphase(:, end) = nyq;                         % Nyquist must stay real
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


% -------------------------------------------------------- %
% Local function: original phase with a bank of filters
% -------------------------------------------------------- %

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
        centres(end + 1) = next; %#ok<AGROW>
    end
    widths  = 0.88 ./ min(cfg.cycles, duration * centres(:));    % half-power width (log frequency)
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

%% ------------------------------------------------------------------------
%  specparam configuration helper
% ------------------------------------------------------------------------
function opt = get_fooof_options(frequency_range, cfg)

    % Brainstorm dependency (FOOOF_matlab and bst_prctile)
    if exist('ft_hastoolbox', 'file')
        try
            ft_hastoolbox('brainstorm', 1);
        catch
        end
    end

    % Fix to Nyquist (If not added +0.5, it gets masked)
    frequency_range(end) = frequency_range(end) + 0.5;

    % Default fit range, limited to the available frequencies
    sbosc_range = [max(1, frequency_range(2)), min(45, frequency_range(end))];

    % Use cfg.fooof
    if isfield(cfg, 'fooof'), user_opts = cfg.fooof; else, user_opts = []; end

    % Helper function to pick: User over Default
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

function val = get_opt_manual(st, name, def)
    if isfield(st, name)
        val = st.(name);
    else
        val = def;
    end
end

function nw = parallel_workers(cfg)
% Number of workers for specparam (0 = serial). Falls back to serial, with a warning, when the
% Parallel Computing Toolbox is missing or the pool cannot be started.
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
