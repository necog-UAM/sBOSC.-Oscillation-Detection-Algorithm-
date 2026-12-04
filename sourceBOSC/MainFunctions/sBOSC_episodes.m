function [episodes, episocc] = sBOSC_episodes(spatialpks, fourierspctrm, thshld, cfg)
%% sBOSC_episodes
% Extracts and filters valid oscillatory episodes from spatial peaks.
%
% Description:
% This function takes the spatial peaks matrix and groups them into
% connected components in the time-frequency domain. It performs a spatial 
% smooth across neighboring voxels, and calculates descriptives (frequency, duration, power and power/aperiodic ratio) for 
% the surviving episodes.
%
% Input Arguments:
% - spatialpks : [4D logical] Spatial peaks [nTrials x nVox x nFrex x nTp].
% - fourierspctrm : [4D complex] Complex coefficients [nTrials x nVox x nFrex x nTp], output of
%                sBOSC_spatialpeaks (leakage set to 0), or their description on disk
%                (sBOSC_timefreq with cfg.storage = 'disk').
% - thshld     : [2D matrix] Aperiodic power threshold [nVox x nFreq].
%            Same matrix returned by sBOSC_timefreq.
%
% - cfg        : [struct]     Configuration structure with fields:
%       cfg.frex    : [vector] Frequencies of interest in Hz. 
%                     Must match the frex returned by sBOSC_timefreq.
%       cfg.fsample : [scalar] Sampling rate in Hz.
%
% Output Arguments:
%
% - episodes : [cell array] {nTrials, nVoxIN} cell array. Each cell contains a struct array, one element per episode, with:
%
%       .freq        : [single] Dominant frequency of the episode (Hz).
%                      Defined as the frequency bin with the most active 
%                      timepoints in the TF connected component.
%       .dur_sec     : [single] Episode duration in seconds.
%       .dur_cyc     : [single] Episode duration in cycles.
%       .timeps      : [int32 vector] Sample indices of active timepoints.
%       .power       : [single] Mean power across all TF points of the episode.
%       .power_ratio : [single] Mean power divided by the aperiodic threshold 
%                      Higher values indicate more certain oscillations.
%       .peak_ratio  : [single] Maximum power divided by the aperiodic threshold.
%                      It sets the temporal leak correction in sBOSC_connect_episodes.
% - episocc  : [4D logical] Clean boolean mask of valid episode occurrences 
%                             with dimensions [nTrials x nVoxIN x nFrex x nTp].

Frex = cfg.frex;
fsample = cfg.fsample;

[nTrials, nVox, nFrex, nTp] = size(spatialpks);

load source_template_10mm_3423.mat
source = source.inverse;
inside = find(source.inside);

% Spatial configuration
positions = source.pos(inside,:);
distance = 1.5; % 19 neighbours maximum

% Find connectivity matrix of voxels
connmat = pdist2(positions, positions) <= distance;

% Load 1925 matrix
load source_template_10mm_1925.mat
inside1925 = find(source.inverse.inside);
voxin = find(ismember(inside,inside1925)); % The 1925 voxels inside the 3423
nVoxIN = length(voxin);

timep_freq = fsample.*(1./Frex') ;    % time points for 1 cycles of each foi
conn = conndef(2,'maximal');
ondisk = isstruct(fourierspctrm) && isfield(fourierspctrm, 'type') && strcmp(fourierspctrm.type, 'sBOSC_tfdisk');
cplx = ondisk || ~isreal(fourierspctrm);   % complex coefficients or power

% Initialize
episodes = cell(nTrials,nVoxIN);
episocc = false(nTrials, nVoxIN, nFrex, nTp);

%% Trial loop

for trl=1:nTrials
    pend = struct('lin', {{}}, 'who', zeros(0, 4));   % on disk: points of each episode, read at the end

    % Memory: the coefficients are not copied. The power is computed one frequency at a time for the
    % threshold mask, and at the points of each episode for its descriptives
    if nTrials == 1
        spatialpks_trl = reshape(spatialpks, [nVox, nFrex, nTp]);
    else
        spatialpks_trl = reshape(spatialpks(trl, :, :, :), [nVox, nFrex, nTp]);
    end
    spk_cols = reshape(permute(spatialpks_trl, [2 3 1]), [nFrex*nTp, nVox]);
    clear spatialpks_trl
    % Voxels above the threshold: ap_cols(f + (t-1)*nFrex, v)
    ap_cols = false(nFrex*nTp, nVox);
    for fx = 1:nFrex
        if ondisk
            pow_fx = sBOSC_tfdisk('read', fourierspctrm, fx, trl);
        else
            pow_fx = reshape(fourierspctrm(trl, :, fx, :), [nVox, nTp]);
        end
        if cplx, pow_fx = abs(pow_fx).^2; end    % power
        ap_cols(fx:nFrex:end, :) = (pow_fx >= thshld(:, fx)).';
    end
    clear pow_fx

    for vin=1:nVoxIN   % only the 1925 voxels inside the cortex to save time
        vidx = voxin(vin);
        neighvoxs = find(connmat(vidx,:)==1);

        % Spatial smoothing
        mask_ap_v = reshape(ap_cols(:, vidx), [nFrex, nTp]);
        tfsmooth = reshape(any(spk_cols(:, neighvoxs), 2), [nFrex, nTp]) & mask_ap_v;

        if ~any(tfsmooth(:)), continue; end

        CC = bwconncomp(tfsmooth,conn);

        ct=1;
        for i=1:CC.NumObjects
            if length(CC.PixelIdxList{i})>timep_freq(end)*0.5       % remove small pixels
                [f,t] = ind2sub([nFrex, nTp], CC.PixelIdxList{i});
                epis_freq = accumarray(f, 1, [nFrex 1]);
                [~,idx_freq] = max(epis_freq);
                epis_freq = Frex(idx_freq);                
                epis_tps = false(1, nTp); epis_tps(t) = true;
                epis_dur = sum(epis_tps);
                epis_dur_sec = epis_dur.*1./fsample;
                epis_dur_cyc = epis_dur_sec./(1./epis_freq);
                    v2 = repmat(vidx,[length(f),1]);
            if epis_dur_cyc >= 1 
                    % Store descriptives
                    episodes{trl,vin}(ct).freq = single(epis_freq);
                    episodes{trl,vin}(ct).dur_sec = single(epis_dur_sec);
                    episodes{trl,vin}(ct).dur_cyc = single(epis_dur_cyc);
                    episodes{trl,vin}(ct).timeps = int32(find(epis_tps==1));
                    if ondisk
                        % Power read at the end, one frequency at a time
                        pend.lin{end+1, 1} = sub2ind([nVox, nFrex, nTp], v2, f, t);
                        pend.who(end+1, :) = [vin, ct, vidx, idx_freq];
                        episodes{trl,vin}(ct).power = single(NaN);
                        episodes{trl,vin}(ct).power_ratio = single(NaN);
                        episodes{trl,vin}(ct).peak_ratio = single(NaN);
                    else
                        idx_pow = sub2ind([nTrials, nVox, nFrex, nTp], repmat(trl, size(v2)), v2, f, t);
                        pow = fourierspctrm(idx_pow);
                        if cplx, pow = abs(pow).^2; end     % power
                        episodes{trl,vin}(ct).power = single(mean(pow(:)));
                        episodes{trl,vin}(ct).power_ratio = single(mean(pow(:)) / thshld(vidx, idx_freq));
                        episodes{trl,vin}(ct).peak_ratio = single(max(pow(:)) / thshld(vidx, idx_freq));
                    end
                    ct=ct+1;
            end
        end
    end
    end
    clear spk_cols ap_cols

    % On disk: power at the points of each episode, one frequency at a time
    if ondisk && ~isempty(pend.lin)
        n   = cellfun(@numel, pend.lin);
        L   = vertcat(pend.lin{:}) - 1;
        fL  = floor(mod(L, nVox * nFrex) / nVox) + 1;                       % frequency bin
        pL  = mod(L, nVox) + floor(L / (nVox * nFrex)) * nVox + 1;          % index in [nVox x nTp]
        clear L
        val = complex(zeros(numel(fL), 1, 'single'));
        for fx = unique(fL)'
            X = sBOSC_tfdisk('read', fourierspctrm, fx, trl);
            s = fL == fx;
            val(s) = X(pL(s));
        end
        clear X fL pL s
        c = [0; cumsum(n)];
        for k = 1:numel(n)
            pow = abs(val(c(k) + 1:c(k + 1))).^2;     
            vin = pend.who(k, 1); ct = pend.who(k, 2); vidx = pend.who(k, 3); idx_freq = pend.who(k, 4);
            episodes{trl,vin}(ct).power = single(mean(pow(:)));
            episodes{trl,vin}(ct).power_ratio = single(mean(pow(:)) / thshld(vidx, idx_freq));
            episodes{trl,vin}(ct).peak_ratio = single(max(pow(:)) / thshld(vidx, idx_freq));
        end
        clear val pend
    end
    % Reconstruct episocc matrix
    for vin = 1:nVoxIN
        for ep=1:length(episodes{trl,vin})
            fm = episodes{trl,vin}(ep).freq;
            fbin = dsearchn(Frex',fm);
            tpts = episodes{trl,vin}(ep).timeps;

            episocc(trl, vin, fbin, tpts) = true;
        end
    end

end
end



