function [spatialpks, localpks, fourierspctrm] = sBOSC_spatialpeaks(fourierspctrm, thshld, cfg)

%% sBOSC_spatialpeaks
% Finds the time-frequency points that are peaks in frequency and in space, above the aperiodic
% threshold, and removes the leakage of the beamformer.
%
% Description:
% This function works on the complex time-frequency coefficients:
%   1. Finds local peaks: keeps the maxima in frequency (at each voxel and time point) whose power exceeds the
%    aperiodic threshold.
%   2. Finds spatial peaks: keeps the local peaks that are also maxima in space: higher than their 18 neighbours within
%    1.5 cm.
%   3. Decides which spatial peaks are real sources and which are leakage from a stronger
%    source. At each time point the peaks are taken from the strongest to the weakest. For
%    each peak, the leakage that the stronger sources further than 1.5 cm send to its voxel
%    (estimated with the resolution matrix, within +-cfg.leakage_df frequency bins) is
%    subtracted. If what remains is still above the threshold, the peak is kept as a source;
%    if not, it is discarded as leakage.
%   4. Removes the leakage: every point above the threshold that is explained by the leakage
%    of a source further than 1.5 cm is set to 0. With cfg.leakage = 'no' nothing is removed.
%
% Input Arguments:
%
% fourierspctrm : [nTrials x nVox x nFrex x nSamples] complex coefficients of the data (output
%                 of sBOSC_timefreq).
% thshld        : [nVox x nFrex] aperiodic threshold, in power (output of sBOSC_timefreq).
% cfg           : [struct] Configuration structure with the following fields:
%   resolution     : [nVox x nVox] Resolution matrix: source_inverse.resolution
%                    (sBOSC_beamforming) or simsignal_source.resolution
%                    (sBOSC_SimulateBeamformer). Required.
%   sigma          : [nVox x nTrials] aperiodic.sigma (sBOSC_aperiodic). Required.
%   frex           : [numeric] Frequencies returned by sBOSC_timefreq (Hz). Required.
%   fsample        : [numeric] Sampling rate returned by sBOSC_timefreq (Hz). Required.
%   frex_window    : [numeric] The value used in sBOSC_timefreq (cycles). (Default: 3)
%   leakage        : [string] 'yes' removes the leakage predicted by the resolution matrix
%                    'no' to not remove leakage (Default: 'yes')
%   leakage_df     : [numeric] Frequency bins (+-) within which a source can explain the leakage
%                    at another frequency. (Default: 2)
%   parallel       : [string or numeric] 'no', 'yes' or number of workers (Parallel Computing
%                    Toolbox). One trial: the blocks of time are shared out among the
%                    workers. Several trials: the trials are shared out among the workers.
%                    (Default: 'no')
%
% Output Arguments:
%
% spatialpks    : [nTrials x nVox x nFrex x nSamples] logical. Spatial peaks, without the ones
%                 explained as leakage.
% localpks      : [nTrials x nVox x nFrex x nSamples] logical. Local peaks above the threshold.
% fourierspctrm : [nTrials x nVox x nFrex x nSamples] the input coefficients with the points
%                 explained as leakage set to 0 and the leakage subtracted from the rest.
%

%% Input data
ondisk = isstruct(fourierspctrm) && isfield(fourierspctrm, 'type') && strcmp(fourierspctrm.type, 'sBOSC_tfdisk');
if ondisk     % coefficients on disk (sBOSC_timefreq with cfg.storage = 'disk'): processed in blocks of time
    nTrials = 1; if isfield(fourierspctrm, 'nTrials'), nTrials = fourierspctrm.nTrials; end
    nVox = fourierspctrm.nVox; nFrex = fourierspctrm.nFrex; nTp = fourierspctrm.nTp;
else
    [nTrials, nVox, nFrex, nTp] = size(fourierspctrm);
end
if ~ondisk && isreal(fourierspctrm)
    error('sBOSC:InvalidInput', ['sBOSC_spatialpeaks needs the complex coefficients (output of ' ...
        'sBOSC_timefreq), not the power.']);
end
if nargin < 3 || ~all(isfield(cfg, {'resolution', 'sigma', 'frex', 'fsample'}))
    error('sBOSC:MissingConfig', 'cfg.resolution, cfg.sigma, cfg.frex and cfg.fsample must be provided.');
end
if ~isequal(size(cfg.resolution), [nVox nVox]) || size(cfg.sigma, 1) ~= nVox || size(cfg.sigma, 2) ~= nTrials
    error('sBOSC:DimError', 'cfg.resolution must be [nVox x nVox] and cfg.sigma [nVox x nTrials].');
end
if ~isequal(size(thshld), [nVox nFrex]) || numel(cfg.frex) ~= nFrex
    error('sBOSC:DimError', 'thshld must be [nVox x nFrex] and cfg.frex must have nFrex values.');
end

%% Defaults
if ~isfield(cfg, 'frex_window') || isempty(cfg.frex_window), cfg.frex_window = 3; end
if ~isfield(cfg, 'leakage') || isempty(cfg.leakage), cfg.leakage = 'yes'; end
if ~any(strcmp(cfg.leakage, {'yes', 'no'}))
    error('sBOSC:InvalidInput', 'cfg.leakage must be ''yes'' or ''no''.');
end
if ~isfield(cfg, 'leakage_df') || isempty(cfg.leakage_df), cfg.leakage_df = 2; end
block = 4096;   % samples per block (on disk or in parallel);

%% Neighbours of each voxel (within 1.5 cm: 19 voxels with itself)
load('source_template_10mm_3423.mat', 'source');
positions = source.inverse.pos(find(source.inverse.inside), :);
clear source
if size(positions, 1) ~= nVox
    error('sBOSC:DimError', 'fourierspctrm has %d voxels, the sBOSC template has %d.', nVox, size(positions, 1));
end
distance  = 1.5;
connmat   = pdist2(positions, positions) <= distance;
maxconn   = max(sum(connmat));
valid_vox = find(sum(connmat, 2) == maxconn);   % voxels with all their neighbours

% Neighbours as indices, the voxel itself excluded
nnb = maxconn - 1;
nbr = zeros(nVox, nnb);
for v = 1:nVox
    n = find(connmat(:, v));
    n(n == v) = [];
    nbr(v, :) = [n; repmat(v, nnb - numel(n), 1)];
end

% Leakage removal
R       = double(cfg.resolution);  % R(v,j) = filter_v * leadfield_j
far     = ~connmat;      % pairs of voxels beyond the neighbours (> 1.5 cm)
leak    = double(strcmp(cfg.leakage, 'yes'));   % 1: the leakage is subtracted, 0: it is not
dF      = cfg.leakage_df;
edge_samples = round(cfg.frex_window / 2 * cfg.fsample ./ cfg.frex(:));   % frex_window/2 cycles
maxedge = max(edge_samples);

if nTrials > 1 || ondisk   % with one trial in memory the outputs are the masks of the trial
    spatialpks = false(nTrials, nVox, nFrex, nTp);
    localpks   = false(nTrials, nVox, nFrex, nTp);
end
prm = struct('nVox', nVox, 'nFrex', nFrex, 'valid_vox', valid_vox, 'nnb', nnb, 'nbr', nbr, 'far', far, ...
    'leak', leak, 'dF', dF, 'edge_samples', edge_samples, 'maxedge', maxedge, 'chunk', 500);
zero_idx  = cell(nTrials, 1);   % points explained as leakage (set to 0 at the end)
res_idx   = cell(nTrials, 1);   % points that keep what is left without the leakage (written at the end)
res_val   = cell(nTrials, 1);
nw = sBOSC_workers(cfg);

trials_serial = 1:nTrials;
if nTrials > 1 && nw > 0
    [localpks, spatialpks, zero_idx, res_idx, res_val] = trials_parallel(localpks, spatialpks, fourierspctrm, R, cfg.sigma, nVox, nFrex, nTp, thshld, prm, nw);
    trials_serial = [];
end

%% Trial loop
for trl = trials_serial
    % rho(v,j): fraction of the amplitude of a source at voxel j that appears at voxel v, in the
    % units of fourierspctrm (sBOSC_timefreq divides each voxel by its sigma in this trial)
    Rn  = R ./ cfg.sigma(:, trl);    % R in the units of each voxel (rows / sigma)
    rho = Rn ./ diag(Rn)';           % relative to the source voxel itself (signed)
    clear Rn

    if nw > 0
        % Blocks of time, as on disk, shared out among the workers
        [localpks, spatialpks, zero_idx{trl}, res_idx{trl}, res_val{trl}] = blocks_parallel(fourierspctrm, ondisk, nVox, nFrex, nTp, block, maxedge, thshld, rho, prm, nw);
    elseif ondisk
        % Blocks of time. Each one is read with maxedge samples more at each side: a time point
        % depends only on the sources within +-maxedge samples (protected points), and those
        % depend only on their own time point
        zi = cell(ceil(nTp / block), 1); ri = zi; rv = zi;
        for b0 = 1:block:nTp
            b1 = min(b0 + block - 1, nTp);
            e0 = max(1, b0 - maxedge);
            e1 = min(nTp, b1 + maxedge);
            X  = sBOSC_tfdisk('block', fourierspctrm, e0, e1, trl);
            [lp, sp, z, r, rvb] = peaks_range(X, b0 - e0 + 1, b1 - e0 + 1, thshld, rho, prm);
            clear X
            localpks(trl, :, :, b0:b1)   = reshape(lp, [1, nVox, nFrex, b1 - b0 + 1]);
            spatialpks(trl, :, :, b0:b1) = reshape(sp, [1, nVox, nFrex, b1 - b0 + 1]);
            ib = (b0 - 1) / block + 1;
            zi{ib} = z + (b0 - 1) * nVox * nFrex;
            ri{ib} = r + (b0 - 1) * nVox * nFrex;
            rv{ib} = rvb;
        end
        zero_idx{trl} = vertcat(zi{:});
        res_idx{trl}  = vertcat(ri{:});
        res_val{trl}  = vertcat(rv{:});
        clear lp sp zi ri rv
    else
        if nTrials == 1
            X_trl = reshape(fourierspctrm, [nVox, nFrex, nTp]);
        else
            X_trl = reshape(fourierspctrm(trl, :, :, :), [nVox, nFrex, nTp]);
        end
        [lp, sp, zero_idx{trl}, res_idx{trl}, res_val{trl}] = peaks_range(X_trl, 1, nTp, thshld, rho, prm);
        clear X_trl
        if nTrials == 1
            localpks   = reshape(lp, [1, nVox, nFrex, nTp]);
            spatialpks = reshape(sp, [1, nVox, nFrex, nTp]);
        else
            localpks(trl, :, :, :)   = reshape(lp, [1, nVox, nFrex, nTp]);
            spatialpks(trl, :, :, :) = reshape(sp, [1, nVox, nFrex, nTp]);
        end
        clear lp sp
    end
    clear rho
end

%% Output coefficients: leakage set to 0, and subtracted from the rest (after the removal, which reads the data)
if ondisk
    % Linear index in [nVox x nFrex x nTp] of each trial -> trials one after the other on disk
    for trl = 2:nTrials
        zero_idx{trl} = zero_idx{trl} + (trl - 1) * nVox * nFrex * nTp;
        res_idx{trl}  = res_idx{trl}  + (trl - 1) * nVox * nFrex * nTp;
    end
    zi = vertcat(zero_idx{:});
    sBOSC_tfdisk('set', fourierspctrm, [zi; vertcat(res_idx{:})], [zeros(numel(zi), 1); vertcat(res_val{:})]);
else
    % Linear index in [nVox x nFrex x nTp] -> 4D
    for trl = 1:nTrials
        if ~isempty(zero_idx{trl})
            fourierspctrm(trl + (zero_idx{trl} - 1) * nTrials) = 0;
        end
        if ~isempty(res_idx{trl})
            fourierspctrm(trl + (res_idx{trl} - 1) * nTrials) = res_val{trl};
        end
    end
end
end


%% Peaks and leakage of the time points c0:c1 of X_trl [nVox x nFrex x nT]
function [lp, sp, zidx, ridx, rval] = peaks_range(X_trl, c0, c1, thshld, rho, prm)
% X_trl holds the time points c0:c1 and, around them, all the time points they depend on (the
% sources within +-maxedge samples). lp and sp are those of c0:c1; zidx are the points explained
% as leakage, and ridx the points that keep rval (what is left without the leakage), linear
% indices in [nVox x nFrex x (c1-c0+1)]
nVox = prm.nVox; nFrex = prm.nFrex; valid_vox = prm.valid_vox; nnb = prm.nnb; nbr = prm.nbr;
far = prm.far; leak = prm.leak; dF = prm.dF; edge_samples = prm.edge_samples;
maxedge = prm.maxedge; chunk = prm.chunk;
nTp = size(X_trl, 3);
cls = class(X_trl);   % the values left without the leakage are stored in this class
thshld_3d = reshape(thshld, [nVox, nFrex, 1]);

%% Local peaks: maxima in frequency above the threshold
% Valid voxels and time points as columns of a [nFrex x (voxels*time)] matrix
lp = false(nVox, nFrex, nTp);
for t1 = 1:chunk:nTp
    tt = t1:min(t1 + chunk - 1, nTp);
    P  = abs(X_trl(:, :, tt)).^2;
    d  = reshape(permute(P(valid_vox, :, :), [2 1 3]), nFrex, []);
    [~, ~, locmx] = findlocalmax(d, 1, [], 'locmx');
    lp(valid_vox, :, tt) = permute(reshape(locmx, [nFrex, numel(valid_vox), numel(tt)]), [2 1 3]);
    lp(:, :, tt) = lp(:, :, tt) & (P >= thshld_3d);
end
clear d locmx P

%% Spatial peaks: local peaks higher than all their neighbours
sp = false(nVox, nFrex, nTp);
for f0 = 1:nFrex
    anypeak = reshape(lp(:, f0, :), [nVox, nTp]);
    if ~any(anypeak(:)), continue; end
    t_filt = find(any(anypeak, 1));
    for i1 = 1:chunk:numel(t_filt)
        tt    = t_filt(i1:min(i1 + chunk - 1, numel(t_filt)));
        pk_tt = anypeak(:, tt);
        pw    = reshape(abs(X_trl(:, f0, tt)).^2, [nVox, numel(tt)]) .* pk_tt;   % power only at local peaks
        nbmax = zeros(size(pw), 'like', pw);
        for k = 1:nnb
            nbmax = max(nbmax, pw(nbr(:, k), :));      % highest power among the neighbours
        end
        sp(:, f0, tt) = reshape(pk_tt & pw > nbmax, [nVox, 1, numel(tt)]);
    end
end

%% Leakage: which spatial peaks are sources
% Which spatial peaks are sources, remove the leakage of those sources.
% Peaks are checked from the strongest to the weakest, so a ghost can only be explained by a
% peak already accepted as a source
tpk  = find(any(reshape(sp, nVox * nFrex, nTp), 1));   % time points with at least one peak
accV = cell(nTp, 1);    % voxel of each source, per time point
accF = cell(nTp, 1);    % frequency bin of each source, per time point
for t = tpk
    [v, f] = find(sp(:, :, t));     % voxel and frequency bin of each spatial peak
    X  = double(X_trl(:, :, t));    % coefficients at t [nVox x nFrex]
    P  = abs(X).^2;                 % power at t
    pv = P(v + (f - 1) * nVox);     % power of the peaks

    % Within each frequency: a peak is not a source if, separated from the stronger accepted
    % peaks beyond its neighbours, what is left of it does not reach the threshold.
    keep = true(numel(v), 1);
    for ff = unique(f)'
        k = find(f == ff);
        if numel(k) < 2, continue; end           % a single peak cannot be compared
        [~, o] = sort(pv(k), 'descend');
        k  = k(o);
        ok = true(numel(k), 1);
        for i = 2:numel(k)                       % the strongest is always a source
            a = k(ok(1:i-1));                    % stronger peaks already accepted
            a = a(far(v(a), v(k(i))));           % beyond 1.5 cm of peak i
            ok(i) = isempty(a) || abs(own_coef(X(:, ff), v(k(i)), v(a), rho, leak))^2 >= thshld(v(k(i)), ff);
        end
        keep(k(~ok)) = false;
    end
    sp(v(~keep) + (f(~keep) - 1) * nVox + (t - 1) * nVox * nFrex) = false;
    v = v(keep); f = f(keep); pv = pv(keep);

    % All frequencies together: the same with the sources within +-dF frequency bins.
    % Peaks rejected here stay in sp: they are removed below only if they are
    % leakage
    [~, o] = sort(pv, 'descend');
    v = v(o); f = f(o);
    acc = true(numel(v), 1);
    for i = 2:numel(v)
        a = find(acc(1:i-1));                                 % stronger sources
        a = a(abs(f(a) - f(i)) <= dF & far(v(a), v(i)));      % within +-dF bins and beyond 1.5 cm
        acc(i) = isempty(a) || abs(own_coef(X(:, f(i)), v(i), unique(v(a)), rho, leak))^2 >= thshld(v(i), f(i));
    end
    accV{t} = v(acc);
    accF{t} = f(acc);
end

%% Leakage: remove the leakage of the sources
nAcc  = cellfun(@numel, accV);          % number of sources at each time point
AV    = vertcat(accV{:});               % voxel of every source
AF    = vertcat(accF{:});               % frequency bin of every source
AT    = repelem((1:nTp)', nAcc);        % time point of every source
first = [0; cumsum(nAcc)];              % sources of time point t: first(t)+1 : first(t+1)
zidx  = cell(nTp, 1);                   % points explained as leakage, per time point
ridx  = cell(nTp, 1);                   % points that keep what is left without the leakage, and its value
rval  = cell(nTp, 1);

for t = tpk(tpk >= c0 & tpk <= c1)    % only the time points c0:c1
    vA = accV{t};
    fA = accF{t};

    % Protected points: within frex_window/2 cycles of a source in the same voxel (+-1
    % frequency bin). This is the spread of the time-frequency window, which
    % sBOSC_connect_episodes trims afterwards;
    w    = first(max(1, t - maxedge)) + 1 : first(min(nTp, t + maxedge) + 1);   % sources within +-maxedge samples
    prot = false(nVox, nFrex);
    for d = -1:1
        ff  = AF(w) + d;
        inw = ff >= 1 & ff <= nFrex;
        inw(inw) = abs(AT(w(inw)) - t) <= edge_samples(ff(inw));   % window of each frequency
        prot(AV(w(inw)) + (ff(inw) - 1) * nVox) = true;
    end

    % Leakage of the sources within +-dF bins in every voxel above the threshold. A voxel is
    % leakage if the sources beyond its neighbours explain it better than a neighbouring
    % source, and nothing of its own reaches the threshold once their leakage is subtracted
    X   = double(X_trl(:, :, t));
    P   = abs(X).^2;
    ffs = unique(fA(:) + (-dF:dF));         % only frequencies near a source can have leakage
    ffs = ffs(ffs >= 1 & ffs <= nFrex);
    z   = cell(numel(ffs), 1); ri = z; rv = z;
    for q = 1:numel(ffs)
        ff   = ffs(q);
        cand = find(P(:, ff) >= thshld(:, ff));   % below the threshold is left as it is
        if isempty(cand), continue; end
        np   = ~prot(cand, ff);
        k    = abs(fA - ff) <= dF;         % sources within +-dF bins of ff
        % Sources separated at ff (Y: coefficient of each source at its own voxel), and what
        % each one leaves in the candidates
        u    = unique(vA(k));
        Y    = separate(X(u, ff), rho(u, u));
        C    = rho(cand, u) .* Y.';  
        F    = far(cand, u);
        lfar = leak * sum(C .* F, 2);         % leakage of the far sources (0 with cfg.leakage = 'no')
        pfar  = abs(lfar).^2;
        pnear = max(abs(C).^2 .* ~F, [], 2);  % largest from a near one (or itself)
        rest  = X(cand, ff) - lfar;           % what is left without the leakage of the far sources
        isL   = np & pfar > pnear & abs(rest).^2 < thshld(cand, ff);
        lv    = cand(isL);   % nothing of its own
        sp(lv, ff, t) = false;
        z{q} = lv + (ff - 1) * nVox + (t - 1) * nVox * nFrex;
        % The other points keep what is left, only if it lowers the power and never below the
        % threshold: the episode keeps the same points, its power no longer includes the leakage
        kq   = ~isL & abs(rest) < abs(X(cand, ff));
        mag  = max(abs(rest(kq)), sqrt(thshld(cand(kq), ff)));
        ri{q} = cand(kq) + (ff - 1) * nVox + (t - 1) * nVox * nFrex;
        rv{q} = at_threshold(mag .* exp(1i * angle(rest(kq))), thshld(cand(kq), ff), cls);
    end
    zidx{t} = vertcat(z{:}); ridx{t} = vertcat(ri{:}); rval{t} = vertcat(rv{:});
end
zidx = vertcat(zidx{:}); ridx = vertcat(ridx{:}); rval = vertcat(rval{:});

% Only the time points c0:c1
if c0 > 1 || c1 < nTp
    lp = lp(:, :, c0:c1);
    sp = sp(:, :, c0:c1);
    zidx = zidx - (c0 - 1) * nVox * nFrex;
    ridx = ridx - (c0 - 1) * nVox * nFrex;
end
end


function v = at_threshold(v, thr, cls)
% v in the class of the coefficients, with power still >= thr after rounding (sBOSC_episodes
% compares abs(v).^2 >= thr): a point above the threshold stays above it
v   = cast(v, cls);
low = abs(v).^2 < thr;
while any(low)
    v(low) = v(low) * (1 + eps(cls));
    low(low) = abs(v(low)).^2 < thr(low);
end
end


%% Complex leakage
function Y = separate(XA, rhoAA)
% Coefficients of the sources at their own voxels: XA = rhoAA * Y, rhoAA(p,q) = rho(vA(p), vA(q))
% (1 on the diagonal).
if numel(XA) == 1 || rcond(rhoAA) < 1e-6
    Y = XA;
else
    Y = rhoAA \ XA;
end
end

function own = own_coef(Xf, vi, vA, rho, leak)
% What is left of peak vi once the sources vA (beyond its neighbours) and vi itself are
% separated together: X(vi) - leak * sum_j rho(vi, j) * Y_j. With leak = 1 it is Y(vi);
% with leak = 0 it is X(vi) (nothing is subtracted)
s   = [vA(:); vi];
Y   = separate(Xf(s), rho(s, s));
own = Xf(vi) - leak * (rho(vi, vA(:)) * Y(1:end-1));
end


%% Blocks of time in parallel (one trial)
function [localpks, spatialpks, zidx, ridx, rval] = blocks_parallel(S, ondisk, nVox, nFrex, nTp, block, maxedge, thshld, rho, prm, nw)
% Each worker takes one block of block samples with maxedge more at each side, as on disk. On
% disk the worker reads its block; in memory the block is sent to it. At most nw + 1 blocks at a
% time, so memory is bounded
spatialpks = false(1, nVox, nFrex, nTp);
localpks   = false(1, nVox, nFrex, nTp);
% Number of blocks: a multiple of the workers so that all of them work until the end (the result
% does not depend on the block size)
nb  = nw * ceil(ceil(nTp / block) / nw);
block = ceil(nTp / nb);
b0s = 1:block:nTp; nb = numel(b0s);
zi  = cell(nb, 1); ri = zi; rv = zi;
C   = parallel.pool.Constant({thshld, rho, prm});
next = 1; F = parallel.FevalFuture.empty;
while next <= nb || ~isempty(F)
    while next <= nb && numel(F) < nw + 1
        b0 = b0s(next); b1 = min(b0 + block - 1, nTp);
        e0 = max(1, b0 - maxedge); e1 = min(nTp, b1 + maxedge);
        if ondisk, X = S; else, X = reshape(S(1, :, :, e0:e1), [nVox, nFrex, e1 - e0 + 1]); end
        F(end + 1) = parfeval(@block_one, 6, C, X, next, e0, e1, b0 - e0 + 1, b1 - e0 + 1);
        clear X
        next = next + 1;
    end
    [i, k, lp, sp, z, r, v] = fetchNext(F);
    F(i) = [];
    b0 = b0s(k); b1 = min(b0 + block - 1, nTp);
    localpks(1, :, :, b0:b1)   = reshape(lp, [1, nVox, nFrex, b1 - b0 + 1]);
    spatialpks(1, :, :, b0:b1) = reshape(sp, [1, nVox, nFrex, b1 - b0 + 1]);
    zi{k} = z + (b0 - 1) * nVox * nFrex;
    ri{k} = r + (b0 - 1) * nVox * nFrex;
    rv{k} = v;
    clear lp sp z r v
end
zidx = vertcat(zi{:}); ridx = vertcat(ri{:}); rval = vertcat(rv{:});
end

function [k, lp, sp, z, r, v] = block_one(C, X, k, e0, e1, c0, c1)
if isstruct(X), X = sBOSC_tfdisk('block', X, e0, e1); end
[lp, sp, z, r, v] = peaks_range(X, c0, c1, C.Value{1}, C.Value{2}, C.Value{3});
end


%% Trials in parallel
function [localpks, spatialpks, zidx, ridx, rval] = trials_parallel(localpks, spatialpks, S, R, sigma, nVox, nFrex, nTp, thshld, prm, nw)
% Each worker takes one whole trial, as in the serial loop. At most nw + 1 trials at a time, so
% memory is bounded. On disk each worker reads its own trial. localpks and spatialpks come
% preallocated and are filled in place
nTrials = size(localpks, 1);
zidx    = cell(nTrials, 1); ridx = zidx; rval = zidx;
C    = parallel.pool.Constant({thshld, R, prm});
next = 1; F = parallel.FevalFuture.empty;
while next <= nTrials || ~isempty(F)
    while next <= nTrials && numel(F) < nw + 1
        if isstruct(S), X = S; else, X = reshape(S(next, :, :, :), [nVox, nFrex, nTp]); end
        F(end + 1) = parfeval(@trial_one, 6, C, X, sigma(:, next), next); %#ok<AGROW>
        clear X
        next = next + 1;
    end
    [i, k, lp, sp, z, r, v] = fetchNext(F);
    F(i) = [];
    localpks(k, :, :, :)   = reshape(lp, [1, nVox, nFrex, nTp]);
    spatialpks(k, :, :, :) = reshape(sp, [1, nVox, nFrex, nTp]);
    zidx{k} = z; ridx{k} = r; rval{k} = v;
    clear lp sp z r v
end
end

function [k, lp, sp, z, r, v] = trial_one(C, X, sigma, k)
if isstruct(X), X = sBOSC_tfdisk('block', X, 1, X.nTp, k); end   % on disk: the whole trial k
Rn  = C.Value{2} ./ sigma;
rho = Rn ./ diag(Rn)';
clear Rn
[lp, sp, z, r, v] = peaks_range(X, 1, size(X, 3), C.Value{1}, rho, C.Value{3});
end
