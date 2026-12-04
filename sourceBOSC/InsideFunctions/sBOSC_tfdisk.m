function out = sBOSC_tfdisk(action, varargin)
%% sBOSC_tfdisk
% Saves and reads the complex time-frequency coefficients on disk (cfg.storage = 'disk'),
% one file per frequency. Each file contains a [nVox x (nTp*nTrials)]
% complex single matrix.
%

out = [];

switch action
    case 'create'
        folder = varargin{1};
        if ~exist(folder, 'dir')
            mkdir(folder);
        end
        out.type   = 'sBOSC_tfdisk';
        out.folder = folder;
        out.nVox   = varargin{2};
        out.nFrex  = varargin{3};
        out.nTp    = varargin{4};
        if length(varargin) > 4
            out.nTrials = varargin{5};
        else
            out.nTrials = 1;
        end
        out.file = cell(1, out.nFrex);
        for fx = 1:out.nFrex
            out.file{fx} = fullfile(folder, sprintf('tf_f%03d.bin', fx));
        end

    case 'write'
        s  = varargin{1};
        fx = varargin{2};
        X  = varargin{3};
        if ~isequal(size(X), [s.nVox, s.nTp*s.nTrials]) || ~isa(X, 'single')
            error('sBOSC_tfdisk: X must be single [nVox x (nTp*nTrials)].');
        end
        A = [real(X(:)) imag(X(:))]';   % real and imaginary parts
        fid = fopen(s.file{fx}, 'w');
        if fid < 0
            error('sBOSC_tfdisk: %s could not be opened.', s.file{fx});
        end
        n = fwrite(fid, A, 'single');
        fclose(fid);
        if n ~= numel(A)
            error('sBOSC_tfdisk: %s was not written completely. Is the disk full?', s.file{fx});
        end

    case 'read'
        s  = varargin{1};
        fx = varargin{2};
        trl = 1;
        if length(varargin) > 2
            trl = varargin{3};
        end
        t0 = (trl-1)*s.nTp + 1;
        out = read_samples(s, fx, t0, t0 + s.nTp - 1);

    case 'block'
        s  = varargin{1};
        t0 = varargin{2};
        t1 = varargin{3};
        trl = 1;
        if length(varargin) > 3
            trl = varargin{4};
        end
        offset = (trl-1)*s.nTp;
        nt = t1 - t0 + 1;
        out = complex(zeros(s.nVox, s.nFrex, nt, 'single'));
        for fx = 1:s.nFrex
            out(:, fx, :) = reshape(read_samples(s, fx, offset+t0, offset+t1), [s.nVox, 1, nt]);
        end

    case {'zero', 'set'}
        % 'zero': sets the points idx to 0. 'set': sets them to the values val
        s   = varargin{1};
        idx = varargin{2};
        if isempty(idx)
            return
        end
        if strcmp(action, 'set')
            val = varargin{3}(:);
        else
            val = zeros(numel(idx), 1);
        end
        [v, f, t] = ind2sub([s.nVox, s.nFrex, s.nTp*s.nTrials], idx(:));
        p = v + (t-1)*s.nVox;              % index in [nVox x (nTp*nTrials)]
        for fx = unique(f)'
            X = read_samples(s, fx, 1, s.nTp*s.nTrials);
            X(p(f == fx)) = val(f == fx);
            sBOSC_tfdisk('write', s, fx, X);
        end

    case 'delete'
        s = varargin{1};
        for fx = 1:length(s.file)
            if exist(s.file{fx}, 'file')
                delete(s.file{fx});
            end
        end
        if exist(s.folder, 'dir') && length(dir(s.folder)) <= 2     % empty folder
            rmdir(s.folder);
        end

    otherwise
        error('sBOSC_tfdisk: unknown action ''%s''.', action);
end
end


function X = read_samples(s, fx, t0, t1)
% Samples t0:t1 of frequency fx, with the trials one after the other [nVox x (t1-t0+1)]
nt = t1 - t0 + 1;
fid = fopen(s.file{fx}, 'r');
if fid < 0
    error('sBOSC_tfdisk: %s could not be opened.', s.file{fx});
end
fseek(fid, (t0-1)*s.nVox*2*4, 'bof');    % 2 values (real and imaginary) of 4 bytes per point
A = fread(fid, [2, s.nVox*nt], '*single');
fclose(fid);
if size(A, 2) ~= s.nVox*nt
    error('sBOSC_tfdisk: %s is shorter than expected.', s.file{fx});
end
X = reshape(complex(A(1, :), A(2, :)), s.nVox, nt);
end
