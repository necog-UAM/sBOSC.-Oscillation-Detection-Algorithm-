function  [spatialpks, localpks] = sBOSC_spatialpeaks(powspctm, thshld)

%% sBOSC_spatialpeaks
% Finds local maxima in the power spectrum, thresholds them using the
% previously computed aperiodic percentile and find spatial maxima in the 3D brain volume.
%
% Description:
% Keeps only peaks which: exceed the aperiodic threshold, are local
% maxima in the time-frequency domain, and are spatial maxima in the brain
% (higher than all their neighbours within 1.5 cm, i.e., 19 voxels including itself).
%
% Input Arguments:
% - powspctm : [4D matrix] Power spectrum [nTrials x nVox x nFrex x nTp].
% - thshld   : [2D matrix] Aperiodic power threshold [nVox x nFrex].
%
% Output Arguments:
% - spatialpks : [4D logical] Boolean array of 3d volume peaks.
% - localpks   : [4D logical] Boolean array of local peaks that exceed the
%                aperiodic threshold.


load source_template_10mm_3423.mat
source = source.inverse;
[nTrials, nVox, nFrex, nTp] = size(powspctm);

% Spatial configuration
inside = find(source.inside);
positions = source.pos(inside,:);
distance = 1.5;% 19 neighbours

% Find connectivity matrix of voxels
connmat   = pdist2(positions, positions) <= distance;
maxconn   = max(sum(connmat));
valid_vox = find(sum(connmat, 2) == maxconn);

% Neighbours of each voxel (within distance, the voxel itself excluded), as indices.
% Voxels with fewer neighbours (border, never in valid_vox) are padded with themselves.
nnb = maxconn - 1;
nbr = zeros(nVox, nnb);
for v = 1:nVox
    n = find(connmat(:, v));
    n(n == v) = [];
    nbr(v, :) = [n; repmat(v, nnb - numel(n), 1)];
end

% initialize
spatialpks = false(nTrials, nVox, nFrex, nTp);
localpks = false(nTrials, nVox, nFrex, nTp);
thshld_3d = reshape(thshld, [nVox, nFrex, 1]);
chunk = 500;   % time points processed at once (only limits memory; results do not depend on it)

%% Trial loop
for trl = 1:nTrials
    pow_trl     = reshape(powspctm(trl, :, :, :), [nVox, nFrex, nTp]);

    %% Find local peaks in frequency & Apply Aperiodic Threshold
    % Valid voxels and time points as columns of a [nFrex x (voxels*time)] matrix
    lp = false(nVox, nFrex, nTp);
    for t1 = 1:chunk:nTp
        tt = t1:min(t1 + chunk - 1, nTp);
        d  = reshape(permute(pow_trl(valid_vox, :, tt), [2 1 3]), nFrex, []);
        [~, ~, locmx] = findlocalmax(d, 1, [], 'locmx');
        lp(valid_vox, :, tt) = permute(reshape(locmx, [nFrex, numel(valid_vox), numel(tt)]), [2 1 3]);
    end
    clear d locmx
    lp = lp & (pow_trl >= thshld_3d);
    localpks(trl, :, :, :) = reshape(lp, [1, nVox, nFrex, nTp]);

    %% Select only tf points with spatial maxima (maximum among the 19 neighbours)
    sp = false(nVox, nFrex, nTp);
    for f0 = 1:nFrex
        anypeak = reshape(lp(:, f0, :), [nVox, nTp]);
        if ~any(anypeak(:)), continue; end
        t_filt = find(any(anypeak, 1));
        for i1 = 1:chunk:numel(t_filt)
            tt    = t_filt(i1:min(i1 + chunk - 1, numel(t_filt)));
            pk_tt = anypeak(:, tt);
            pw    = reshape(pow_trl(:, f0, tt), [nVox, numel(tt)]) .* pk_tt;   % power only at frequency peaks
            nbmax = zeros(size(pw), 'like', pw);
            for k = 1:nnb
                nbmax = max(nbmax, pw(nbr(:, k), :));      % highest power among the neighbours
            end
            sp(:, f0, tt) = reshape(pk_tt & pw > nbmax, [nVox, 1, numel(tt)]);
        end
    end
    spatialpks(trl, :, :, :) = reshape(sp, [1, nVox, nFrex, nTp]);
end
end
