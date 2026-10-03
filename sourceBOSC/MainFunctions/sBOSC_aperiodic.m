function aperiodic_data = sBOSC_aperiodic(data, cfg)

%% sBOSC_aperiodic
% Estimates the aperiodic (1/f) component of source-reconstructed data with specparam
% (FOOOF) and reconstructs it as a time series.
%
% Description:
%   1- A power spectrum is computed for each voxel.
%   2- specparam is fitted to each spectrum.
%   3- The aperiodic time series is rebuilt by inverse FFT
%      using the aperiodic fit and a random or the original phase.
%
% Input Arguments:
% - data : [struct] Source-reconstructed data in FieldTrip format.
%          Trials must all have the same length.
%
% - cfg  : [struct] Configuration structure with fields:
%
%        cfg.datatype     : [string] 'continuous' or 'trials'.
%
%        cfg.windowlength : [scalar or 'all'] (for continuous data only). 
%                           Length (s) of the windows in which the aperiodic 
%                           component is estimated. 
%                           [Default: 'all'].
%
%        cfg.overlap      : [scalar] (for continuous data only with cfg.windowlength different from all)
%                           Proportion of overlap between consecutive windows (0 to 1). 
%                           [Default: 0.5].
%
%        cfg.welchwin     : [scalar] (Continuous only). Length (s) of the Welch segments
%                           used to compute the spectrum for specparam. 
%                           In trials, a spectrum is computed for each
%                           trial.
%                           [Default: 2].
%
%        cfg.keep_phase   : [logical] Phase of the reconstructed aperiodic signal.
%                               false: random phase. 
%                               true : original phase of the data.
%                           [Default: false].
%
%        cfg.fooof        : [struct] specparam options.
%
%                           - .freq_range        : [min max] fit range (Hz).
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
% Output:
% - aperiodic_data : [struct] FieldTrip structure with the aperiodic time series.
%                    .trial{trl} : [nVox x nTime] aperiodic signal of each voxel.
%                    .cfg        : configuration used.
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

% 1.2 Window length and overlap (continuous)
if strcmp(cfg.datatype, 'continuous')
    if ~isfield(cfg, 'windowlength') || isempty(cfg.windowlength)
        cfg.windowlength = 'all';
    end
    if ~isfield(cfg, 'overlap') || isempty(cfg.overlap)
        cfg.overlap = 0.5;
    end
end

% 1.3 Welch segment length (continuous)
if strcmp(cfg.datatype, 'continuous')
    if ~isfield(cfg, 'welchwin') || isempty(cfg.welchwin)
        cfg.welchwin = 2;
    end
end

% 1.4 Phase of the reconstructed aperiodic signal
if ~isfield(cfg, 'keep_phase') || isempty(cfg.keep_phase)
    cfg.keep_phase = false;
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

    %% Case: continuous
    case 'continuous'

        datamatrix = data.trial{1};
        [nVox, nTime] = size(datamatrix);

        if ischar(cfg.windowlength) && strcmp(cfg.windowlength, 'all')
            windowsamples = nTime;
            step_samples  = nTime;
        else
            windowsamples = round(cfg.windowlength * fs);
            step_samples  = round(windowsamples * (1 - cfg.overlap));
        end

        aperiodic_continuous = zeros(nVox, nTime);
        overlap_ct           = zeros(1, nTime);

        % Start index
        win_starts = 1:step_samples:nTime;

        for w = 1:length(win_starts)
            idx_st  = win_starts(w);
            idx_end = idx_st + windowsamples - 1;

            % Extend current window to the end of the signal
            if w < length(win_starts)
                next_end = win_starts(w+1) + windowsamples - 1;
                if next_end > nTime
                    idx_end = nTime;
                end
            end

            idx_end = min(idx_end, nTime);

            datablock = datamatrix(:, idx_st:idx_end);
            [aperiodic_block, apfit_units] = aperiodic2time(datablock, fs, cfg);

            % Hanning cross-fade between windows
            current_win_len = idx_end - idx_st + 1;
            crossfade_win = hanning(current_win_len)';

            aperiodic_continuous(:, idx_st:idx_end) = aperiodic_continuous(:, idx_st:idx_end) + ...
                                                      aperiodic_block .* crossfade_win;
            overlap_ct(idx_st:idx_end) = overlap_ct(idx_st:idx_end) + crossfade_win;

            if idx_end == nTime; break; end
        end

        % Average overlapping regions
        aperiodic_data.trial{1} = aperiodic_continuous ./ overlap_ct;
        aperiodic_data.time{1}  = aperiodic_data.time{1}(1:nTime);

    %% Case: trials. Single aperiodic estimate for all trials.
    case 'trials'

        try
            datamatrix = cat(3, data.trial{:});              % [nVox x nTime x nTrials]
        catch
            error('sBOSC:DimError', 'Trials must have same length.');
        end

        [aperiodic_trials, apfit_units] = aperiodic2time(datamatrix, fs, cfg);

        for t = 1:size(aperiodic_trials, 3)
            aperiodic_data.trial{t} = aperiodic_trials(:, :, t);
        end
end

% Configuration used
cfg.apfit_units = apfit_units;
aperiodic_data.cfg = cfg;

% -------------------------------------------------------- %
% Main function: Welch -> specparam -> IFFT reconstruction
% -------------------------------------------------------- %

function [aperiodic_timesignal, units] = aperiodic2time(datainside, fs, cfg)
% datainside: [nVox x nTime] (continuous block) or [nVox x nTime x nTrials] (trials)

    [nVoxblock, nfft, nTrialsblock] = size(datainside);

    if mod(nfft, 2) == 0
        limit = nfft/2 + 1;
        is_even = true;
    else
        limit = (nfft+1)/2;
        is_even = false;
    end
    frq = (0:limit-1) * (fs / nfft);

    %% 1. Spectrum for specparam
    % Continuous: Welch segments of cfg.welchwin within the block
    % Trials    : one Hanning-tapered periodogram of each whole trial, averaged over trials
    if strcmp(cfg.datatype, 'continuous')
        welch_win = min(round(min(cfg.welchwin, (nfft/fs) / 2) * fs), nfft);
    else
        welch_win = nfft;
    end

    mean_pow_fft = zeros(nVoxblock, limit);
    for tr = 1:nTrialsblock
        [pxx, ~] = pwelch(datainside(:, :, tr)', hanning(welch_win), [], nfft, fs);
        mean_pow_fft = mean_pow_fft + pxx';
    end
    mean_pow_fft = mean_pow_fft / nTrialsblock * (fs/nfft);

    %% 2. specparam

    % Input for the Brainstorm wrapper (all frequencies but DC)
    TF = zeros(nVoxblock, 1, limit-1);
    TF(:, 1, :) = double(mean_pow_fft(:, 2:end));

    % specparam options
    opts = get_fooof_options(frq, cfg);

    % specparam
    [~, fg] = process_fooof("FOOOF_matlab", TF, frq(2:end), opts, opts.hasOptimTools);

    % Aperiodic fit
    apfit = [fg.ap_fit];
    apfit = reshape(apfit, [length(fg(1).ap_fit), length(fg)])';

    % Frequencies of the fit within the full frequency axis
    frq_all = frq(2:end);
    nFit    = size(apfit, 2);
    if nFit == numel(frq_all)
        idxFit = 1:numel(frq_all);
    else
        idxFit = find(frq_all >= opts.freq_range(1) & frq_all <= opts.freq_range(2));
        if numel(idxFit) ~= nFit
            [~, i0] = min(abs(frq_all - opts.freq_range(1)));
            idxFit  = i0 : i0 + nFit - 1;
        end
    end

    % Units of ap_fit: linear power cannot be <= 0, so any value <= 0 means log10 power;
    % otherwise keep the version closest to the data spectrum
    if any(apfit(:) <= 0)
        units = 'log10';
    else
        dataFit = double(mean_pow_fft(:, 1 + idxFit));
        errLin  = median(abs(log10(apfit(:) ./ dataFit(:))));
        errLog  = median(abs(log10((10 .^ apfit(:)) ./ dataFit(:))));
        if errLog < errLin, units = 'log10'; else, units = 'linear'; end
    end
    if strcmp(units, 'log10'), apfit = 10 .^ apfit; end

    %% 3. IFFT reconstruction (per trial)

    aperiodic_timesignal = zeros(nVoxblock, nfft, nTrialsblock);

    for tr = 1:nTrialsblock

        % FFT of this trial
        data_fft = fft(datainside(:, :, tr), [], 2);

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

        % Power: aperiodic fit within the fit range, data power outside it
        recap_pow = pow_fft;
        recap_pow(:, 1 + idxFit) = apfit;

        % Recover amplitude
        recap_ampl = recap_pow;
        if is_even
            recap_ampl(:, 2:end-1) = recap_pow(:, 2:end-1) ./ 2;
        else
            recap_ampl(:, 2:end) = recap_pow(:, 2:end) ./ 2;
        end
        recap_ampl = sqrt(recap_ampl) * nfft;

        % Phase: original or random
        dataphase = angle(data_fft(:, 1:limit));
        if ~cfg.keep_phase
            nyq = dataphase(:, end);
            dataphase(:, 2:end) = 2 * pi * rand(nVoxblock, limit - 1);
            if is_even
                dataphase(:, end) = nyq;                     % Nyquist must stay real
            end
        end

        positivefx = recap_ampl .* exp(1i * dataphase);

        % Mirror positive frequencies for IFFT (excluding Nyquist)
        if is_even
            fullspectra = [positivefx, conj(fliplr(positivefx(:, 2:end-1)))];
        else
            fullspectra = [positivefx, conj(fliplr(positivefx(:, 2:end)))];
        end

        % IFFT
        aperiodic_timesignal(:, :, tr) = real(ifft(fullspectra, nfft, 2));
    end
end


%% ------------------------------------------------------------------------
%  specparam configuration helper
% ------------------------------------------------------------------------
    function opt = get_fooof_options(frequency_range, cfg)

        % Brainstorm dependency
        if exist('ft_hastoolbox', 'file')
            try
                ft_hastoolbox('brainstorm', 1);
            catch
            end
        end

        % Fix to Nyquist (If not added +0.5, it gets masked)
        frequency_range(end) = frequency_range(end) + 0.5;

        % sBOSC defaults (validated in simulations for continuous MEG source data)
        sbosc_range = [max(1, frequency_range(2)), min(45, frequency_range(end))];

        % Brainstorm defaults (used for the remaining options)
        try
            defaultopts = getfield(process_fooof('GetDescription'), 'options');
        catch
            defaultopts.peaktype.Value         = 'gaussian';
            defaultopts.proxthresh.Value{1}    = 2;
            defaultopts.guessweight.Value      = 'none';
            defaultopts.sorttype.Value         = 'box';
            defaultopts.sortparam.Value        = 'param';
            defaultopts.sortbands.Value        = [];
        end

        % Use cfg.fooof
        if isfield(cfg, 'fooof'), user_opts = cfg.fooof; else, user_opts = []; end

        opt = [];

        % Helper function to pick: User over Default
        if exist('ft_getopt', 'file')
            val = @(name, def) ft_getopt(user_opts, name, def);
        else
            val = @(name, def) get_opt_manual(user_opts, name, def);
        end

        opt.freq_range          = val('freq_range',        sbosc_range);
        opt.peak_width_limits   = val('peak_width_limits', [0.5 12]);
        opt.max_peaks           = val('max_peaks',         8);
        opt.min_peak_height     = val('min_peak_height',   0.2);   % log10 power units (0.2 = 2 dB)
        opt.aperiodic_mode      = val('aperiodic_mode',    'knee');
        opt.peak_threshold      = val('peak_threshold',    2);     % SD of the flattened spectrum
        opt.return_spectrum     = val('return_spectrum',   1);     % SPM/FT: set to 1
        opt.border_threshold    = val('border_threshold',  1);     % 1 SD: proximity to edge of spectrum, static in Python

        % Matlab-only options
        opt.power_line          = val('power_line',        'inf'); % string; 'inf' = no notch (Brainstorm default is '60')
        opt.peak_type           = val('peak_type',         defaultopts.peaktype.Value);
        opt.proximity_threshold = val('proximity_threshold', defaultopts.proxthresh.Value{1});
        opt.guess_weight        = val('guess_weight',      defaultopts.guessweight.Value);
        opt.thresh_after        = val('thresh_after',      true);  % remove peaks not satisfying the user conditions after fitting

        % Output options
        opt.sort_type  = defaultopts.sorttype.Value;
        opt.sort_param = defaultopts.sortparam.Value;
        opt.sort_bands = defaultopts.sortbands.Value;

        % Check Bounds
        if (any(opt.freq_range < 0) || opt.freq_range(1) >= opt.freq_range(2))
            error('FOOOF:Config', 'Invalid Frequency range in FOOOF options.');
        end

        % Optimization Tools Check
        opt.hasOptimTools = 0;
        if exist('fmincon', 'file')
            opt.hasOptimTools = 1;
            disp('Using constrained optimization, Guess Weight ignored.')
        end
    end

    function val = get_opt_manual(st, name, def)
        if isfield(st, name)
            val = st.(name);
        else
            val = def;
        end
    end


end