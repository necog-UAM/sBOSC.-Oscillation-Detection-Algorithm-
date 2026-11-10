function  [spatialpks, localpks] = sBOSC_spatialpeaks(powspctm, thshld)

%% sBOSC_spatialpeaks
% Finds local maxima in the power spectrum, thresholds them using the
% previously computed aperiodic percentile and find spatial maxima in the 3D brain volume.
%
% Description:
% Keeps only peaks which: exceed the aperiodic threshold, are local 
% maxima in the time-frequency domain, and are spatial maxima in the brain.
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

% Adjust positions
positions_allvox = source.pos - min(source.pos) + 1;
xx = positions_allvox(inside, 1)';
yy = positions_allvox(inside, 2)';
zz = positions_allvox(inside, 3)';
dim = source.dim;
ind_voxels = sub2ind(dim, xx, yy, zz);

% 3D coordinates
[vx_all, vy_all, vz_all] = ind2sub(dim, ind_voxels);

% Nearest voxel of every point of the 3D grid (computed once; min keeps the first one on ties)
[gx, gy, gz] = ind2sub(dim, (1:prod(dim))');
[~, nearest_of] = min((gx - vx_all).^2 + (gy - vy_all).^2 + (gz - vz_all).^2, [], 2);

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

    %% Select only tf points with spatial maxima
    sp = false(nVox, nFrex, nTp);
    for f0 = 1:nFrex
        anypeak = reshape(lp(:, f0, :), [nVox, nTp]);
        if ~any(anypeak(:)), continue; end
        t_filt = find(any(anypeak, 1));
        pow_f0 = reshape(pow_trl(:, f0, t_filt), [nVox, length(t_filt)]);

        % Interpolate to 3D grid
        pow_f0_mask = pow_f0 .* anypeak(:, t_filt);
        dinterp       = pow_f0_mask' * source.dtempl;

        % 3D local maxima of each time point, assigned to the nearest voxel
        for i1 = 1:chunk:numel(t_filt)
            ii    = i1:min(i1 + chunk - 1, numel(t_filt));
            [~, ~, locmx] = findlocalmax(reshape(dinterp(ii, :)', [dim, numel(ii)]), 3, [], 'locmx');   % several volumes at once
            [p, k] = find(reshape(locmx, prod(dim), []));
            v  = reshape(nearest_of(p), [], 1);
            t0 = reshape(t_filt(ii(k)), [], 1);
            ok = anypeak(sub2ind([nVox, nTp], v, t0));
            sp(sub2ind([nVox, nFrex, nTp], v(ok), repmat(f0, nnz(ok), 1), t0(ok))) = true;
        end
    end
    spatialpks(trl, :, :, :) = reshape(sp, [1, nVox, nFrex, nTp]);
end
end