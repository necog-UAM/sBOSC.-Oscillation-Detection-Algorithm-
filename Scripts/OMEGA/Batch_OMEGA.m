%% Batch script to run sBOSC in OMEGA data

%% ----------- 0. Paths and participants ---------------- %

p.sBOSC = 'Z:\Toolbox\sourceBOSC';
addpath(genpath(p.sBOSC))

addpath('Z:\Toolbox\fieldtrip-20230118')  % Fieldtrip path
ft_defaults

p.raw  = 'Z:\OMEGA\OMEGA_raw';            % raw OMEGA data (BIDS)
p.data = 'Z:\OMEGA\OMEGA_data';           % preprocessed and source-reconstructed data
p.out  = 'Z:\OMEGA\OMEGA_sBOSC_v3'; % sBOSC results
p.tf   = fullfile(tempdir, 'sBOSC_tf');   % time-frequency coefficients, on a local disk

% Participant and session list
sub = [1 2 3 4 5 6 7 8 9 11 12 14 15 16 18 19 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 37 39 40 41 42 44 45 46 47 48 49 50 51 52 55 56 57 58 59 60 61 62 63 64 65 67 68 69 70 71 72 73 74 75 76 77 78 79 80 84 85 87 88 89 90 91 92 94 95 96 97 98 99 101 102 103 104 105 106 134 145 146 148 149 150 151 152 154 155 156 157 158 159 160 161 165 166 167 168 169 170 171 175 176 177 179 181 184 185 195 197 200 207 208 210 212]';
ses = [1 1 1 1 1 1 1 2 1  2  1  2  1  1  1  2  3  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  3  1  2  1  2  1  2  1  1  2  1  1  1  1  1  1  1  1  2  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1 ]';

subs = arrayfun(@(x) sprintf('%04d', x), sub, 'UniformOutput', false);
sess = arrayfun(@(x) sprintf('%04d', x), ses, 'UniformOutput', false);
Nsub = length(sub);


%% ----------- 1. Reading, preprocessing and artifact correction ---------------- %

for s = 1:Nsub
    OMEGA_Preprocessing(subs{s}, sess{s}, p.raw, p.data);
end


%% ----------- 2. Source reconstruction ---------------- %

% MEG-MRI coregistration: mark fiducials (lpa, rpa and nasion; then quit)
% and check result (if coregistration is not accurate, repeat procedure)
for s = 1:Nsub
    mri = ft_read_mri([p.raw '\sub-' subs{s} '\ses-' sess{s} '\anat\defaced_t1.nii']);
    cdfilepath([p.raw '\sub-' subs{s} '\ses-' sess{s} '\meg\'], 'resting');
    hsfile    = findfile('.pos');
    headshape = ft_read_headshape(hsfile);
    [mri, scp] = hscoreg([], mri, headshape);    % mark fiducials: lpa (l), rpa (r) and nasion (n), then quit (q)

    save([p.data '\sub-' subs{s} '\ses-' sess{s} '\mri_coreg.mat'], 'mri', 'scp');
end

% Forward model and beamforming weights
for s = 1:Nsub
    fprintf('\n Processing Sub:%s..\n', subs{s})
    load([p.data '\sub-' subs{s} '\ses-' sess{s} '\mri_coreg.mat'])
    load([p.data '\sub-' subs{s} '\ses-' sess{s} '\dataclean.mat'])

    cfg = [];
    cfg.mri = mri;          % coregistered mri
    cfg.figure = 'yes';     % to check that sensors, volume and grid are correctly coregistered
    [source_forward, source_inverse, datasource] = sBOSC_beamforming(dataclean, cfg);   % do you want to change the anatomical labels for the axes [Y, n]? Y (r,a,s,i)

    % Remove bad segments
    if exist([p.data '\sub-' subs{s} '\ses-' sess{s} '\badsegments.mat'], 'file') == 2
        load([p.data '\sub-' subs{s} '\ses-' sess{s} '\badsegments.mat'])
        for b = 1:length(badsegments)
            [~, t1] = min(abs(datasource.time{1} - badsegments{b}(1)));
            [~, t2] = min(abs(datasource.time{1} - badsegments{b}(2)));
            datasource.time{1}(t1:t2) = [];
            datasource.trial{1}(:, t1:t2) = [];
            datasource.sampleinfo = [1 length(datasource.time{1})];
        end
    end

    % Same length for all participants (290 s)
    datalength = 290;
    if datasource.time{1}(end) > datalength
        [~, t1] = min(abs(datasource.time{1} - datalength));
        datasource.time{1}(t1:end) = [];
        datasource.trial{1}(:, t1:end) = [];
        datasource.sampleinfo = [1 length(datasource.time{1})];
    end

    % Resample data
    cfg = [];
    cfg.resamplefs = 256;
    datasource = ft_resampledata(cfg, datasource);

    save([p.data '\sub-' subs{s} '\ses-' sess{s} '\source_forward_10mm_3423.mat'], 'source_forward');
    save([p.data '\sub-' subs{s} '\ses-' sess{s} '\source_inverse_10mm_3423.mat'], 'source_inverse');
    save([p.data '\sub-' subs{s} '\ses-' sess{s} '\datasource_3423.mat'], 'datasource');
end


%% ----------- 3-8. sBOSC ---------------- %

% Parameters
opt = [];
opt.frex        = exp(0.6:0.1:3.7);  % frequencies (Hz): 1.8 to 40 Hz
opt.frex_window = 3;                 % time window of each frequency (cycles)
opt.apthshld    = 95;                % threshold: percentile of the aperiodic power
opt.resamplefs  = 128;               % sampling rate of the analysis (Hz)
opt.min_cycles  = 3;                 % minimum episode duration (cycles)
opt.fdr         = 0.05;              % accepted proportion of false episodes
opt.parallel    = 4;                 % workers; 'no' to run serially
opt.storage     = 'disk';            % time-frequency coefficients: 'memory' or 'disk' (in p.tf)

for s = 1:Nsub
    fprintf('\n Processing Sub:%s..\n', subs{s})
    pth = [p.data '\sub-' subs{s} '\ses-' sess{s} '\'];
    out = [p.out  '\sub-' subs{s} '\ses-' sess{s} '\'];
    if ~exist(out, 'dir'), mkdir(out); end

    load([pth 'datasource_3423.mat'])             % source data
    load([pth 'source_inverse_10mm_3423.mat'])    % resolution matrix
    R = source_inverse.resolution;
    clear source_inverse

%% ----------- 3. Aperiodic ---------------- %
        cfg = [];
        cfg.datatype = 'continuous';
        cfg.parallel = opt.parallel;
    rng(sub(s))                                
    evalc('aperiodic = sBOSC_aperiodic(datasource, cfg)');
    save([out 'aperiodic.mat'], 'aperiodic', '-v7.3');

%% ----------- 4. Time-frequency coefficients and threshold ---------------- %
        cfg = [];
        cfg.frex        = opt.frex;
        cfg.frex_window = opt.frex_window;
        cfg.apthshld    = opt.apthshld;
        cfg.resamplefs  = opt.resamplefs;
        cfg.storage     = opt.storage;
        if strcmpi(opt.storage, 'disk'), cfg.tfdir = fullfile(p.tf, 'tf'); end
    evalc('[fourierspctrm, thshld, frex, fsample] = sBOSC_timefreq(datasource, aperiodic, cfg)');
    save([out 'thshld.mat'], 'thshld');
    if isstruct(fourierspctrm), nTp = fourierspctrm.nTp; else, nTp = size(fourierspctrm, 4); end

%% ----------- 5. Local and spatial peaks, leakage removal ---------------- %
        cfg = [];
        cfg.resolution  = R;
        cfg.sigma       = aperiodic.sigma;
        cfg.frex        = frex;
        cfg.fsample     = fsample;
        cfg.frex_window = opt.frex_window;
        cfg.parallel    = opt.parallel;
    [spatialpks, ~, fourierspctrm] = sBOSC_spatialpeaks(fourierspctrm, thshld, cfg);

%% ----------- 6. Episodes ---------------- %
        cfg = [];
        cfg.frex    = frex;
        cfg.fsample = fsample;
    evalc('episodes = sBOSC_episodes(spatialpks, fourierspctrm, thshld, cfg)');
    clear spatialpks
    if isstruct(fourierspctrm), sBOSC_tfdisk('delete', fourierspctrm); end
    clear fourierspctrm

%% ----------- 7. Connect episodes ---------------- %
        cfg = [];
        cfg.fsample     = fsample;
        cfg.frex        = frex;
        cfg.time        = nTp;
        cfg.frex_window = opt.frex_window;
        cfg.min_cycles  = opt.min_cycles;
    evalc('conepisodes = sBOSC_connect_episodes(cfg, episodes)');
    clear episodes

%% ----------- 8. Proportion of false episodes (FDR) ---------------- %
        cfg = [];
        cfg.frex        = opt.frex;
        cfg.frex_window = opt.frex_window;
        cfg.resamplefs  = opt.resamplefs;
        cfg.min_cycles  = opt.min_cycles;
        cfg.fdr         = opt.fdr;
        cfg.resolution  = R;
        cfg.storage     = opt.storage;
        if strcmpi(opt.storage, 'disk'), cfg.tfdir = fullfile(p.tf, 'fdr'); end
        cfg.parallel    = opt.parallel;
    rng(sub(s))                                
    evalc('[conepisodes, cut] = sBOSC_fdr(cfg, conepisodes, datasource, aperiodic, thshld)');
    save([out 'fdr_cut.mat'], 'cut', 'opt');
    clear datasource aperiodic
    if exist(p.tf, 'dir'), rmdir(p.tf, 's'); end

    % Save one file per voxel
    if ~exist([out 'episodes'], 'dir'), mkdir([out 'episodes']); end
    for vin = 1:size(conepisodes, 2)
        epis = conepisodes{vin};
        save(fullfile([out 'episodes'], sprintf('epis_v%d.mat', vin)), 'epis');
    end
    clear conepisodes
end
