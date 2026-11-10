% Omega Natural frequencies

% sBOSC path
p.sBOSC = 'Z:\Toolbox\sourceBOSC';
addpath(genpath(p.sBOSC))

% Fieldtrip path
addpath('Z:\Toolbox\fieldtrip-20230118')  % Fieldtrip path
ft_defaults

% OMEGA data path
p.data = 'Z:\OMEGA\OMEGA_data';
p.raw = 'Z:\OMEGA\OMEGA_raw';

% Participant and session list
sub = [1 2 3 4 5 6 7 8 9 11 12 14 15 16 18 19 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 37 39 40 41 42 44 45 46 47 48 49 50 51 52 55 56 57 58 59 60 61 62 63 64 65 67 68 69 70 71 72 73 74 75 76 77 78 79 80 84 85 87 88 89 90 91 92 94 95 96 97 98 99 101 102 103 104 105 106 134 145 146 148 149 150 151 152 154 155 156 157 158 159 160 161 165 166 167 168 169 170 171 175 176 177 179 181 184 185 195 197 200 207 208 210 212]';
ses = [1 1 1 1 1 1 1 2 1  2  1  2  1  1  1  2  3  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  3  1  2  1  2  1  2  1  1  2  1  1  1  1  1  1  1  1  2  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1 ]';

subs = {} ; sess = {};
for s = 1:length(sub)
    if sub(s) < 10
        subs{s} = ['000' num2str(sub(s))];
    elseif sub(s) >= 10 & sub(s) < 100
        subs{s} = ['00' num2str(sub(s))];
    else
        subs{s} = ['0' num2str(sub(s))];
    end
    sess{s} = ['000' num2str(ses(s))];
end

Nsub  = length(sub);

% Add jet omega mod color
addpath(fullfile(p.sBOSC, 'Scripts', 'OMEGA', 'Files'))

% Frequency parameters
frex = exp(0.6:0.1:3.7); % 1.8 Hz to 40 Hz
Nfrex = length(frex);

load source_template_10mm_1925.mat

% Connectivity matrix of voxels (neighbours within 1.5 cm)
positions = source.inverse.pos(find(source.inverse.inside),:);
connmat   = pdist2(positions, positions) <= 1.5;

load([p.data '\oscillatory_results.mat'])

Nvoxin = size(freq_osc_time_cycles,2);
freq_osc_time_cycles = permute(freq_osc_time_cycles, [3, 2, 1]); %frex x vox x subs

%% Natural Frequencies of each participant
freqvoxs = zeros(size(freq_osc_time_cycles,2), size(freq_osc_time_cycles,3));
for s = 1:size(freqvoxs,2)
    s
    single_frexvox = freq_osc_time_cycles(:,:,s);
    % Normalize across voxels
    single_frexvox(single_frexvox==0)=NaN;
    single_frexvox = normalize(single_frexvox,2, "zscore");
    for v = 1:Nvoxin
        if isnan(max(single_frexvox(:,v)))
            freqvoxs(v,s) = NaN;
        else
            [pk] = findlocalmax(single_frexvox(:,v),1);
            if ~isempty(pk)
            fc = find(single_frexvox(:,v) == max(pk));
            else
             fc = find(single_frexvox(:,v) == max(single_frexvox(:,v))); % peak freq of the cluster with max Z-value
            end
            if length(fc) > 1 % if more than one value, assign mode over neighbouring voxels
                vnb = find(connmat(v,:));
                fcneigh = zeros(1, length(vnb));
                for nb=1:length(vnb) % how many neighbors
                    tmpfc = find(single_frexvox(:,vnb(nb))==max(single_frexvox(:,vnb(nb))));
                    fcneigh(nb) = tmpfc(1); %%
                end
                fc = mode(fcneigh);
            end
            % if freq_osc_time_cycles(fc,v,s)==0 % If 0 total oscillations
            %     freqvoxs(v,s) = NaN;
            % end
            freqvoxs(v,s) = frex(fc);
        end
    end
end
    
%% Mean of participants
nfmean = mean(freqvoxs,2, "omitmissing");
natfmeancil = prctile(freqvoxs,2.5,2);          % 95% CI interval
natfmeanciu = prctile(freqvoxs,97.5,2);
natfmeanci = [natfmeancil natfmeanciu];
natfreqstd = std(freqvoxs,[],2,"omitmissing");
sBOSC_nii(nfmean, ['nf_mean']);
sBOSC_nii(natfreqstd, 'nf_std');

%% Gaussian fit

f1 = 0;
f2 = 3.7;
d  = 0.2;

foi1 = exp(f1:d:f2);
foi2 = exp(f1:d/10:f2);

for i = 1:length(foi2)
    c0 = foi2(i);
    rectp(i,:) = rectangularPulse(c0-c0/4 ,c0+c0/4 ,foi2);      % to isolate individual peaks later
end

par = gcp('nocreate');             % parallel pool
if isempty(par), par = parpool(4); end
par.IdleTimeout = inf;

Nvox = size(freqvoxs,1);
Nboot = 500;
natf.A       = NaN(Nvox,Nboot);
natf.mu      = NaN(Nvox,Nboot);
natf.sigma   = NaN(Nvox,Nboot);
natf.rsq     = NaN(Nvox,Nboot);
natf.randsub = NaN(Nboot,Nsub);

% bootstrap confidence interval; based on bootci -> ci = bootci(Nboot,{@bootfun,freqvoxs},'type','per')
rng('shuffle')
for b = 1:Nboot
    disp(['Bootstrapping ' num2str(b) '/' num2str(Nboot)])
    randsub = randi(Nsub,Nsub);
    randsub = randsub(1,:);  % sample with replacement Nsub
    for v = 1:Nvox
        fv = freqvoxs(v,randsub);
        [counts,~] = histcounts(fv(:),foi1);
        centers = exp(log(foi1) + d/2);
        % figure(1), clf, plot(centers(1:end-1), counts,'--')        
        
        counts  = interp1(centers(1:end-1),counts,foi2,'pchip');
        centers = foi2;

        [pks,locs] = findpeaks(counts);
        if isempty(pks)
            [pks, locs] = max(counts);
        end
        [~,ii] = sort(pks,'descend');
        if length(ii) >= 3
            c0s = centers(locs(ii(1:3))); % fit a maximum of 3 peaks to speed up
        else
            c0s = centers(locs);
        end

        % figure(1), hold on, plot(centers, counts)
        % gaussian fit of all candidate peak frequencies
        % [A,mu,sigma,rsq] = gausfitc0_serial(c0s,counts,centers,rectp,foi2);
        [A,mu,sigma,rsq] = gausfitc0(c0s,counts,centers,rectp,foi2);
        
        % i = find(A == max(A));% identify the one with the highest goodness of fit 
        i = find(rsq == max(rsq));% identify the one with the highest goodness of fit
        i=i(1);
        natf.A(v,b)       = A(i);
        natf.mu(v,b)      = mu(i);
        natf.sigma(v,b)   = sigma(i);
        natf.rsq(v,b)     = rsq(i);
        natf.randsub(b,:) = randsub;
        gausf = A(i) * exp(-(centers-mu(i)).^2 /(2*sigma(i).^2));
        % plot(centers,squeeze(gausf),'k', 'LineWidth',2)
        % set(gca,'XLim',[0 35],'YLim',[0 80])
        % hold off
        % pause
    end
end

natfmu      = median(natf.mu,2,"omitmissing");
natfstd = std(natf.mu,[],2, "omitmissing");
natfci(:,1) = prctile(natf.mu,2.5,2);          % 95% CI interval
natfci(:,2) = prctile(natf.mu,97.5,2);

figure, plot(natfci(:,1)), hold on, plot(natfci(:,2))


save([p.data '\natfreq_bootstrap'], 'natf', 'natfmu', 'natfci', 'natfstd')


natfmu_btstrp = natfmu; % rename
natf_btstrp = natf;

% Figures
sBOSC_nii(natfmu_btstrp, 'natf_orig_bootstrap')

colcfg = [];
colcfg.colim   = [0.7 3.4];  
colcfg.colmap   = 'jet_omega_mod';
sBOSC_sourcefig(log(natfmu_btstrp),colcfg)
