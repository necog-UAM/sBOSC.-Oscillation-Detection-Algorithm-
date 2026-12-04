function nw = sBOSC_workers(cfg)
%% sBOSC_workers
% Number of parallel workers. 
%
% Input:
%   cfg.parallel: 'no' (default), 'yes' (default pool of MATLAB) or number of workers
%
% Output:
%   nw: number of workers (0: serial)

nw = 0;
if ~isfield(cfg, 'parallel') || isempty(cfg.parallel)
    return
end

if ischar(cfg.parallel) || isstring(cfg.parallel)
    if strcmpi(cfg.parallel, 'no')
        return
    elseif strcmpi(cfg.parallel, 'yes')
        nwork = Inf;
    else
        error('cfg.parallel must be ''yes'', ''no'' or a number of workers.');
    end
elseif isnumeric(cfg.parallel) && isscalar(cfg.parallel)
    nwork = cfg.parallel;
    if nwork <= 1
        return
    end
else
    error('cfg.parallel must be ''yes'', ''no'' or a number of workers.');
end

% Parallel Computing Toolbox
if isempty(ver('parallel')) || ~license('test', 'Distrib_Computing_Toolbox')
    warning('Parallel Computing Toolbox not found. Running in serial.');
    return
end

pool = gcp('nocreate');
if isempty(pool)
    try
        if isinf(nwork)
            pool = parpool;
        else
            pool = parpool(nwork);
        end
    catch
        warning('The parallel pool could not be started. Running in serial.');
        return
    end
end
nw = min(nwork, pool.NumWorkers);
end
