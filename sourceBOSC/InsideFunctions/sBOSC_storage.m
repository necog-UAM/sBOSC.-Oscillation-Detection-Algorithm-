function [ondisk, cfg] = sBOSC_storage(cfg)
%% sBOSC_storage
% Checks where the time-frequency coefficients are kept.
%
% Input:
%   cfg.storage: 'memory' (default) or 'disk'
%   cfg.tfdir: folder for the coefficients, only with 'disk' (default: tempdir\sBOSC_tf)
%
% Output:
%   ondisk: true if the coefficients are saved on disk
%   cfg: with the default values

if ~isfield(cfg, 'storage') || isempty(cfg.storage)
    cfg.storage = 'memory';
end
if ~any(strcmpi(cfg.storage, {'memory', 'disk'}))
    error('cfg.storage must be ''memory'' or ''disk''.');
end
ondisk = strcmpi(cfg.storage, 'disk');

if ondisk
    if ~isfield(cfg, 'tfdir') || isempty(cfg.tfdir)
        cfg.tfdir = fullfile(tempdir, 'sBOSC_tf');
    end
elseif isfield(cfg, 'tfdir') && ~isempty(cfg.tfdir)
    warning('cfg.tfdir is only used with cfg.storage = ''disk''.');
end
end
