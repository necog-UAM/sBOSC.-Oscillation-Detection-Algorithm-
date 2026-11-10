function [pks,locs,locmx] = findlocalmax(d,ndim,thr,output)
%
% Find local maxima (only positive peaks) in 1D, 2D or 3D data
% Other options (e.g., findpeaks or islocalmax) are much slower
%
% Use as:
%   [pks,locs] = findlocalmax(d,ndim,thr)
%   [~,~,locmx] = findlocalmax(d,ndim,thr,'locmx')   % only locmx, faster with many columns
%                                                     % or volumes (pks and locs are returned empty)
%
% Input:
%   d: data
%   ndim: number of dimensions (1:line, 2:plane, 3:volume)
%   [for ndim == 1 the size of d could be either n-by-1 or n-by-obs, 
%   where obs is the number of independent observations
%   for ndim == 3 d can be one volume [x y z] or several volumes [x y z n],
%   each one analysed independently; then locs has a 4th column (volume)]
%   thr: threshold for local maxima
% 
% Output:
%   pks: local maxima
%   locs: indices of local maxima
%   locmx: logical matrix indexing local maxima
% 
% Almudena Capilla, UAM

if ~exist('thr','var')
    thr = [];
end
only_locmx = nargin >= 4 && strcmp(output, 'locmx');

if ndim == 1
    if size(d,1) == 1 && size(d,2) > 1
        d = d';
    end
    dx  = diff(squeeze(d(1:end-1,:)),1,1);          
    dx1 = diff(squeeze(d(2:end,:)),1,1);
    sgn = dx.*dx1;
    sgn = [zeros(1,size(sgn,2)); sgn; zeros(1,size(sgn,2))];
    
    d2x = diff(squeeze(d),2,1);
    d2x = [zeros(1,size(d2x,2)); d2x; zeros(1,size(d2x,2))];
    
    if size(d,2) == 1
        pks   = d(sgn(:,1)<0 & d2x(:,1)<0, 1);        % only positive peaks (2nd derivative negative)
        locs  = find(sgn(:,1)<0 & d2x(:,1)<0);
        if ~isempty(thr)
            pks2 = pks(pks > thr);
            locs = locs(pks > thr);
            pks = pks2;
        end
        % locmx = sgn(:,1)<0 & d2x(:,1)<0;
        locmx = zeros(size(d));
        locmx(locs) = 1;
        
    else
        % All columns at once (same result as going column by column)
        locmx = false(size(d));
        locmx(:,:) = sgn<0 & d2x<0;
        ncol = size(locmx(:,:),2);
        if only_locmx
            if ~isempty(thr)
                locmx(:,:) = locmx(:,:) & d(:,:) > thr;
            end
            pks = {}; locs = {};
            return
        end
        if ~isempty(thr)
            [~, c] = find(locmx(:,:));
            single_pk = accumarray(c, 1, [ncol 1]) == 1;    % columns with one peak before the threshold
            locmx(:,:) = locmx(:,:) & d(:,:) > thr;
        end
        [r, c] = find(locmx(:,:));
        npk  = accumarray(c, 1, [ncol 1]);                   % peaks per column
        locs = mat2cell(r, npk, 1)';
        pks  = mat2cell(d(locmx), npk, 1)';
        if ~isempty(thr)
            % a single peak removed by the threshold leaves a 0x0 empty, as column by column
            e = single_pk & npk == 0;
            locs(e) = {zeros(0, 0)};
            pks(e)  = {zeros(0, 0, 'like', d)};
        end
    end
    
elseif ndim == 2
    % local maxima in x axis
    df  = diff(squeeze(d(1:end-1,:)),1,1);          
    df1 = diff(squeeze(d(2:end,:)),1,1);
    sgn = df.*df1;
    sgn = [zeros(1,size(sgn,2)); sgn; zeros(1,size(sgn,2))];
    
    d2f = diff(squeeze(d),2,1);
    d2f = [zeros(1,size(d2f,2)); d2f; zeros(1,size(d2f,2))];
    
    xlocmx = zeros(size(d));
    for i = 1:size(d,2)
        locs = find(sgn(:,i)<0 & d2f(:,i)<0);
        if ~isempty(locs)
            xlocmx(locs,i) = 1;
        end
    end
    
    % local maxima in y axis
    df  = diff(squeeze(d(:,1:end-1)),1,2);          
    df1 = diff(squeeze(d(:,2:end)),1,2);
    sgn = df.*df1;
    sgn = [zeros(size(sgn,1),1) sgn zeros(size(sgn,1),1)];
    
    d2f = diff(squeeze(d),2,2);
    d2f = [zeros(size(d2f,1),1) d2f zeros(size(d2f,1),1)];
    
    ylocmx = zeros(size(d));
    for i = 1:size(d,2)
        locs = find(sgn(:,i)<0 & d2f(:,i)<0);
        if ~isempty(locs)
            ylocmx(locs,i) = 1;
        end
    end
    
    locmx = logical(xlocmx.*ylocmx);
    pks   = d(locmx);
    [i,j] = find(locmx==1);
    if ~isempty(thr)
        for p = 1:length(pks)
            if pks(p) < thr
                locmx(i,j) = 0;
            end
        end
        pks   = d(locmx);
        [i,j] = find(locmx==1);
    end
    locs  = [i,j];
    
elseif ndim == 3
    % d can be one volume [x y z] or several volumes stacked along a 4th dimension [x y z n].
    % Each volume is analysed on its own; stacking them only makes it faster.
    locmx = false(size(d));
    z  = 2:size(d,3)-1;
    dz = d(:,:,z,:);

    % local maxima in x axis
    xlocmx = false(size(dz));
    sgn = diff(dz(1:end-1,:,:,:),1,1) .* diff(dz(2:end,:,:,:),1,1);
    xlocmx(2:end-1,:,:,:) = sgn<0 & diff(dz,2,1)<0;

    % local maxima in y axis
    ylocmx = false(size(dz));
    sgn = diff(dz(:,1:end-1,:,:),1,2) .* diff(dz(:,2:end,:,:),1,2);
    ylocmx(:,2:end-1,:,:) = sgn<0 & diff(dz,2,2)<0;

    % local maxima in z axis: higher than the slices above and below
    locmx(:,:,z,:) = xlocmx & ylocmx & d(:,:,z-1,:) < dz & d(:,:,z+1,:) < dz;

    if ~isempty(thr)
        locmx = locmx & d >= thr;
    end
    if only_locmx
        pks = []; locs = [];
        return
    end
    pks = d(locmx);
    if isempty(pks)
        locs = [];
    else
        sub = cell(1, max(3, ndims(d)));
        [sub{:}] = ind2sub(size(d), find(locmx));
        locs = [sub{:}];    % [x y z] (and volume number when there are several volumes)
    end
end


