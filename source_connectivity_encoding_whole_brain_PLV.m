clc
clearvars
close all

datapath = 'D:\Projects\PIP_Data';
source_path = 'D:\Projects\PIP_Data\EEG_analyses\source_results\headmodel';

pip_part = [2201 2203 2212 2214 2217 2218 2221 2222 2230];
con_part = [1934 2002 2107 2204 2210 2213 2228 2231 2303];
    
refch = 3171; % peak tstat in sme regardless of groups (MNI coordinates [-24 25 50]) 

tw = 1;

enc_pall = cell(5, length(pip_part));

pc = 0;

for p = pip_part
    
    load([datapath,filesep,'PIP\Part',num2str(p),'_FTData_enc_s.mat'])
    
    pc = pc + 1;
   
    if ismember(p,[2201 2214 2218 2221 2222])

        load([source_path,filesep,num2str(p),filesep,num2str(p),'_vol.mat']);
        load([source_path,filesep,num2str(p),filesep,num2str(p),'_sourcemodel.mat']);
        load([source_path,filesep,num2str(p),filesep,num2str(p),'_grid_n.mat']);
    else
        load([source_path,'\sourcemodel_template.mat'])
        grid_n = grid;
    end

    cfg = [];
    cfg.lpfilter = 'yes';
    cfg.lpfreq = 30;
    cfg.lpfilttype = 'fir';
    fil_data = ft_preprocessing(cfg,epoch_data);
    
    cfg = [];
    cfg.demean = 'yes';
    cfg.baselinewindow  = [-1 -0.05];
    fil_data = ft_preprocessing(cfg, fil_data);
    
    % time-lock the data get common source filters
    cfg                   = [];
    cfg.covariance        = 'yes';
    cfg.covariancewindow  = 'all';
    erp                   = ft_timelockanalysis(cfg, fil_data);
    
    cfg                   = []; 
    cfg.method            = 'lcmv';
    cfg.sourcemodel       = grid_n;
    cfg.headmodel         = vol;
    cfg.elec              = elec_ft;
    cfg.lcmv.keepfilter   = 'yes';
    cfg.lcmv.fixedori     = 'yes';
    cfg.lcmv.lambda       = 7;
    source_tmp            = ft_sourceanalysis(cfg, erp);
    
    filters                     = cell2mat(source_tmp.avg.filter(source_tmp.inside)); % keep filters
    
    % create a data structure for the source data
    source            = [];
    source.time       = epoch_data.time;    % transfer time information
    source.subAss     = epoch_data.subAss;  % transfer trial information
    source.subRec     = epoch_data.subRec;  % transfer trial information
    source.subInd     = epoch_data.subInd;
    source.fsample    = epoch_data.fsample;     
    
    % create labels for each virtual electrode
    for c = 1 : sum(grid_n.inside)
        label{c,1} = ['S' num2str(c)]; 
    end
    
    source.label = label;
    
    % for each trial, apply filters to the recorded data
    for j = 1 : numel(epoch_data.trial) 
        source.trial{1,j} = single(filters*epoch_data.trial{1,j}); 
    end
    
    refidx = sum(grid_n.inside(1:refch));

    % remembered trials
    cfg = [];
    cfg.trials = find(epoch_data.subAss==1 & epoch_data.subInd==1);
    sourceInf = ft_selectdata(cfg,source);
        
    % forgotten trials
    cfg = [];
    cfg.trials = find(epoch_data.subAss==1 & epoch_data.subInd==0);
    sourceNInf = ft_selectdata(cfg,source);
    
    if ~isempty(sourceInf.subInd) && ~isempty(sourceNInf.subInd)   

        cfg=[];
        cfg.method='wavelet';
        cfg.output='fourier';
        cfg.toi=-2:0.05:10;
        cfg.foi=1:0.5:30;
        cfg.width=5;
        cfg.pad='nextpow2';
        freqInf=ft_freqanalysis(cfg,sourceInf);
        freqNInf=ft_freqanalysis(cfg,sourceNInf);
        
        twsmpl   = sum(freqInf.time>=freqInf.time(1) & freqInf.time <= freqInf.time(1) + tw)-1;
   
        plv_Inf           = rmfield(freqInf,{'dimord','fourierspctrm','cumtapcnt'});
        plv_Inf.dimord    = 'chan_freq_time';
        plv_Inf.plvspctrm = nan(numel(freqInf.label),length(freqInf.freq));
        plvspctrm_Inf     = nan(size(freqInf.fourierspctrm)); 
        
        plv_NInf          = rmfield(freqNInf,{'dimord','fourierspctrm','cumtapcnt'});
        plv_NInf.dimord    = 'chan_freq_time';
        plv_NInf.plvspctrm = nan(numel(freqNInf.label),length(freqNInf.freq));
        plvspctrm_NInf = nan(size(freqNInf.fourierspctrm)); 
        for ch=1:numel(freqInf.label)
            tempphdiff_Inf = angle(freqInf.fourierspctrm(:,ch,:,:)) - angle(freqInf.fourierspctrm(:,refidx,:,:));
            tempphdiff_NInf = angle(freqNInf.fourierspctrm(:,ch,:,:)) - angle(freqNInf.fourierspctrm(:,refidx,:,:));
            for tp = 1:length(freqInf.time)
                if tp <= length(freqInf.time)-twsmpl
                    tempsync = abs(mean(exp(1i*tempphdiff_Inf(:,:,:,tp:tp+twsmpl)),4));
                    plvspctrm_Inf(:,ch,:,tp) = tempsync;   
                    clear tempsync

                    tempsync = abs(mean(exp(1i*tempphdiff_NInf(:,:,:,tp:tp+twsmpl)),4));
                    plvspctrm_NInf(:,ch,:,tp) = tempsync;   
                    clear tempsync
                end
            end
            clear tempphdiff_Inf tempphdiff_NInf
        end
        plv_Inf.plvspctrm  = squeeze(mean(plvspctrm_Inf,1)); 
        plv_NInf.plvspctrm = squeeze(mean(plvspctrm_NInf,1)); 
        clear plvspctrm_Inf plvspctrm_NInf 
    
        cfg             = [];
        cfg.frequency   = [3 7];
        cfg.avgoverfreq = 'yes';
        cfg.latency     = [0 8];
        cfg.avgovertime = 'yes';
        plv_infmean     = ft_selectdata(cfg, plv_Inf);
        plv_ninfmean    = ft_selectdata(cfg, plv_NInf);

        enc_pall{1,pc} = plv_infmean;
        enc_pall{2,pc} = plv_ninfmean;
    
    end

    % subsequent memory effect
    cfg = [];
    cfg.trials = find(epoch_data.subAss==1);
    subAss_data     = ft_selectdata(cfg, source);
    
    cfg = [];
    cfg.trials = find(epoch_data.subAss==0);
    subNAss_data    = ft_selectdata(cfg, source);
    
    if ~isempty(subAss_data.subAss) && ~isempty(subNAss_data.subAss)
        
        cfg=[];
        cfg.method='wavelet';
        cfg.output='fourier';
        cfg.toi=-2:0.05:10;
        cfg.foi=1:0.5:30;
        cfg.width=5;
        cfg.pad='nextpow2';
        freq_ass = ft_freqanalysis(cfg, subAss_data);
        freq_nass = ft_freqanalysis(cfg, subNAss_data);
        
        twsmpl   = sum(freq_ass.time>=freq_ass.time(1) & freq_ass.time <= freq_ass.time(1) + tw)-1;
    
        plv_ass           = rmfield(freq_ass,{'dimord','fourierspctrm','cumtapcnt'});
        plv_ass.dimord    = 'chan_freq_time';
        plv_ass.plvspctrm = nan(numel(freq_ass.label),length(freq_ass.freq));
        plvspctrm_ass     = nan(size(freq_ass.fourierspctrm)); 
        
        plv_nass           = rmfield(freq_nass,{'dimord','fourierspctrm','cumtapcnt'});
        plv_nass.dimord    = 'chan_freq_time';
        plv_nass.plvspctrm = nan(numel(freq_nass.label),length(freq_nass.freq));
        plvspctrm_nass     = nan(size(freq_nass.fourierspctrm)); 
        for ch=1:numel(freq_ass.label)
            tempphdiff_ass = angle(freq_ass.fourierspctrm(:,ch,:,:)) - angle(freq_ass.fourierspctrm(:,refidx,:,:));
            tempphdiff_nass = angle(freq_nass.fourierspctrm(:,ch,:,:)) - angle(freq_nass.fourierspctrm(:,refidx,:,:));
            for tp = 1:length(freq_ass.time)
                if tp <= length(freq_ass.time)-twsmpl
                    tempsync = abs(mean(exp(1i*tempphdiff_ass(:,:,:,tp:tp+twsmpl)),4));
                    plvspctrm_ass(:,ch,:,tp) = tempsync;   
                    clear tempsync

                    tempsync = abs(mean(exp(1i*tempphdiff_nass(:,:,:,tp:tp+twsmpl)),4));
                    plvspctrm_nass(:,ch,:,tp) = tempsync;   
                    clear tempsync
                end
            end
            clear tempphdiff_ass tempphdiff_nass
        end
        plv_ass.plvspctrm  = squeeze(mean(plvspctrm_ass,1)); 
        plv_nass.plvspctrm = squeeze(mean(plvspctrm_nass,1)); 
        clear plvspctrm_ass plvspctrm_nass 
    
        cfg             = [];
        cfg.frequency   = [3 7];
        cfg.avgoverfreq = 'yes';
        cfg.latency     = [0 8];
        cfg.avgovertime = 'yes';
        plv_assmean     = ft_selectdata(cfg, plv_ass);
        plv_nassmean    = ft_selectdata(cfg, plv_nass);

        enc_pall{3,pc} = plv_assmean;
        enc_pall{4,pc} = plv_nassmean;
    end

    cfg=[];
    cfg.method='wavelet';
    cfg.output='fourier';
    cfg.keeptrials = 'yes';
    cfg.toi=-2:0.05:10;
    cfg.foi=1:0.5:30;
    cfg.width=5;
    cfg.pad='nextpow2';
    freq            = ft_freqanalysis(cfg, source);
    
    twsmpl   = sum(freq.time>=freq.time(1) & freq.time <= freq.time(1) + tw)-1;
    
    % plv between the reference channel and all the other channel combinations   
    plv = rmfield(freq,{'fourierspctrm','cumtapcnt'});
    plv.dimord = 'chan_freq_time';   
    plvspctrm = nan(size(freq.fourierspctrm)); 
    for ch=1:numel(freq.label)
        tempphdiff = angle(freq.fourierspctrm(:,ch,:,:)) - angle(freq.fourierspctrm(:,refidx,:,:));
        for tp = 1:length(freq.time)
            if tp <= length(freq.time)-twsmpl
                tempsync = abs(mean(exp(1i*tempphdiff(:,:,:,tp:tp+twsmpl)),4));
                plvspctrm(:,ch,:,tp) = tempsync;   
                clear tempsync
            end
        end
        clear tempphdiff
    end
    plv.plvspctrm = squeeze(mean(plvspctrm,1)); 
    clear plvspctrm 

    cfg             = [];
    cfg.frequency   = [3 7];
    cfg.avgoverfreq = 'yes';
    cfg.latency     = [0 8];
    cfg.avgovertime = 'yes';
    plv_mean        = ft_selectdata(cfg, plv);
    
    enc_pall{5,pc} = plv_mean;

end

enc_call = cell(5, length(con_part));

pc = 0;

for p = con_part
    
    load([datapath,filesep,'Control\Part',num2str(p),'_FTData_enc_s.mat'])
    
    pc = pc + 1;
   
    if ismember(p,[2213 2231])
        load([source_path,filesep,num2str(p),filesep,num2str(p),'_vol.mat']);
        load([source_path,filesep,num2str(p),filesep,num2str(p),'_sourcemodel.mat']);
        load([source_path,filesep,num2str(p),filesep,num2str(p),'_grid_n.mat']);
    else
        load([source_path,'\sourcemodel_template.mat'])
        grid_n = grid;
    end

    cfg = [];
    cfg.lpfilter = 'yes';
    cfg.lpfreq = 30;
    cfg.lpfilttype = 'fir';
    fil_data = ft_preprocessing(cfg,epoch_data);
    
    cfg = [];
    cfg.demean = 'yes';
    cfg.baselinewindow  = [-1 -0.05];
    fil_data = ft_preprocessing(cfg, fil_data);
    
    % time-lock the data get common source filters
    cfg                   = [];
    cfg.covariance        = 'yes';
    cfg.covariancewindow  = 'all';
    erp                   = ft_timelockanalysis(cfg, fil_data);
    
    cfg                   = []; 
    cfg.method            = 'lcmv';
    cfg.sourcemodel       = grid_n;
    cfg.headmodel         = vol;
    cfg.elec              = elec_ft;
    cfg.lcmv.keepfilter   = 'yes';
    cfg.lcmv.fixedori     = 'yes';
    cfg.lcmv.lambda       = 7;
    source_tmp            = ft_sourceanalysis(cfg, erp);
    
    filters                     = cell2mat(source_tmp.avg.filter(source_tmp.inside)); % keep filters
    
    % create a data structure for the source data
    source            = [];
    source.time       = epoch_data.time;       % transfer time information
    source.subAss     = epoch_data.subAss;  % transfer trial information
    source.subRec     = epoch_data.subRec;  % transfer trial information
    source.subInd     = epoch_data.subInd;
    source.fsample    = epoch_data.fsample;     
    
    % create labels for each virtual electrode
    for c = 1 : sum(grid_n.inside)
        label{c,1} = ['S' num2str(c)]; 
    end
    
    source.label = label;
    
    % for each trial, apply filters to the recorded data
    for j = 1 : numel(epoch_data.trial) 
        source.trial{1,j} = single(filters*epoch_data.trial{1,j}); 
    end
    
    % remembered trials
    cfg = [];
    cfg.trials = find(epoch_data.subAss==1 & epoch_data.subInd==1);
    sourceInf = ft_selectdata(cfg,source);
        
    % forgotten trials
    cfg = [];
    cfg.trials = find(epoch_data.subAss==1 & epoch_data.subInd==0);
    sourceNInf = ft_selectdata(cfg,source);
    
    if ~isempty(sourceInf.subInd) && ~isempty(sourceNInf.subInd)   

        cfg=[];
        cfg.method='wavelet';
        cfg.output='fourier';
        cfg.toi=-2:0.05:10;
        cfg.foi=1:0.5:30;
        cfg.width=5;
        cfg.pad='nextpow2';
        freqInf=ft_freqanalysis(cfg,sourceInf);
        freqNInf=ft_freqanalysis(cfg,sourceNInf);
        twsmpl   = sum(freqInf.time>=freqInf.time(1) & freqInf.time <= freqInf.time(1) + tw)-1;
    
        plv_Inf           = rmfield(freqInf,{'dimord','fourierspctrm','cumtapcnt'});
        plv_Inf.dimord    = 'chan_freq_time';
        plv_Inf.plvspctrm = nan(numel(freqInf.label),length(freqInf.freq));
        plvspctrm_Inf = nan(size(freqInf.fourierspctrm)); 
        
        plv_NInf          = rmfield(freqNInf,{'dimord','fourierspctrm','cumtapcnt'});
        plv_NInf.dimord    = 'chan_freq_time';
        plv_NInf.plvspctrm = nan(numel(freqNInf.label),length(freqNInf.freq));
        plvspctrm_NInf = nan(size(freqNInf.fourierspctrm)); 
        for ch=1:numel(freqInf.label)
            tempphdiff_Inf = angle(freqInf.fourierspctrm(:,ch,:,:)) - angle(freqInf.fourierspctrm(:,refidx,:,:));
            tempphdiff_NInf = angle(freqNInf.fourierspctrm(:,ch,:,:)) - angle(freqNInf.fourierspctrm(:,refidx,:,:));
            for tp = 1:length(freqInf.time)
                if tp <= length(freqInf.time)-twsmpl
                    tempsync = abs(mean(exp(1i*tempphdiff_Inf(:,:,:,tp:tp+twsmpl)),4));
                    plvspctrm_Inf(:,ch,:,tp) = tempsync;   
                    clear tempsync

                    tempsync = abs(mean(exp(1i*tempphdiff_NInf(:,:,:,tp:tp+twsmpl)),4));
                    plvspctrm_NInf(:,ch,:,tp) = tempsync;   
                    clear tempsync
                end
            end
            clear tempphdiff_Inf tempphdiff_NInf
        end
        plv_Inf.plvspctrm  = squeeze(mean(plvspctrm_Inf,1)); 
        plv_NInf.plvspctrm = squeeze(mean(plvspctrm_NInf,1)); 
        clear plvspctrm_Inf plvspctrm_NInf 
    
        cfg             = [];
        cfg.frequency   = [3 7];
        cfg.avgoverfreq = 'yes';
        cfg.latency     = [0 8];
        cfg.avgovertime = 'yes';
        plv_infmean     = ft_selectdata(cfg, plv_Inf);
        plv_ninfmean    = ft_selectdata(cfg, plv_NInf);

        enc_call{1,pc} = plv_infmean;
        enc_call{2,pc} = plv_ninfmean;
    
    end

    % subsequent memory effect
    cfg = [];
    cfg.trials = find(epoch_data.subAss==1);
    subAss_data     = ft_selectdata(cfg, source);
    
    cfg = [];
    cfg.trials = find(epoch_data.subAss==0);
    subNAss_data    = ft_selectdata(cfg, source);
    
    if ~isempty(subAss_data.subAss) && ~isempty(subNAss_data.subAss)
        
        cfg=[];
        cfg.method='wavelet';
        cfg.output='fourier';
        cfg.toi=-2:0.05:10;
        cfg.foi=1:0.5:30;
        cfg.width=5;
        cfg.pad='nextpow2';
        freq_ass = ft_freqanalysis(cfg, subAss_data);
        freq_nass = ft_freqanalysis(cfg, subNAss_data);
        
        twsmpl   = sum(freq_ass.time>=freq_ass.time(1) & freq_ass.time <= freq_ass.time(1) + tw)-1;
    
        plv_ass           = rmfield(freq_ass,{'dimord','fourierspctrm','cumtapcnt'});
        plv_ass.dimord    = 'chan_freq_time';
        plv_ass.plvspctrm = nan(numel(freq_ass.label),length(freq_ass.freq));
        plvspctrm_ass     = nan(size(freq_ass.fourierspctrm)); 
        
        plv_nass           = rmfield(freq_nass,{'dimord','fourierspctrm','cumtapcnt'});
        plv_nass.dimord    = 'chan_freq_time';
        plv_nass.plvspctrm = nan(numel(freq_nass.label),length(freq_nass.freq));
        plvspctrm_nass     = nan(size(freq_nass.fourierspctrm)); 
        for ch=1:numel(freq_ass.label)
            tempphdiff_ass = angle(freq_ass.fourierspctrm(:,ch,:,:)) - angle(freq_ass.fourierspctrm(:,refidx,:,:));
            tempphdiff_nass = angle(freq_nass.fourierspctrm(:,ch,:,:)) - angle(freq_nass.fourierspctrm(:,refidx,:,:));
            for tp = 1:length(freq_ass.time)
                if tp <= length(freq_ass.time)-twsmpl
                    tempsync = abs(mean(exp(1i*tempphdiff_ass(:,:,:,tp:tp+twsmpl)),4));
                    plvspctrm_ass(:,ch,:,tp) = tempsync;   
                    clear tempsync

                    tempsync = abs(mean(exp(1i*tempphdiff_nass(:,:,:,tp:tp+twsmpl)),4));
                    plvspctrm_nass(:,ch,:,tp) = tempsync;   
                    clear tempsync
                end
            end
            clear tempphdiff_ass tempphdiff_nass
        end
        plv_ass.plvspctrm  = squeeze(mean(plvspctrm_ass,1)); 
        plv_nass.plvspctrm = squeeze(mean(plvspctrm_nass,1)); 
        clear plvspctrm_ass plvspctrm_nass 
    
        cfg             = [];
        cfg.frequency   = [3 7];
        cfg.avgoverfreq = 'yes';
        cfg.latency     = [0 8];
        cfg.avgovertime = 'yes';
        plv_assmean     = ft_selectdata(cfg, plv_ass);
        plv_nassmean    = ft_selectdata(cfg, plv_nass);

        enc_call{3,pc} = plv_assmean;
        enc_call{4,pc} = plv_nassmean;
    end

    cfg=[];
    cfg.method='wavelet';
    cfg.output='fourier';
    cfg.keeptrials = 'yes';
    cfg.toi=-2:0.05:10;
    cfg.foi=1:0.5:30;
    cfg.width=5;
    cfg.pad='nextpow2';
    freq            = ft_freqanalysis(cfg, source);
    
    twsmpl   = sum(freq.time>=freq.time(1) & freq.time <= freq.time(1) + tw)-1;
    
    % plv between the reference channel and all the other channel combinations   
    plv = rmfield(freq,{'fourierspctrm','cumtapcnt'});
    plv.dimord = 'chan_freq_time';   
    plvspctrm = nan(size(freq.fourierspctrm)); 
    for ch=1:numel(freq.label)
        tempphdiff = angle(freq.fourierspctrm(:,ch,:,:)) - angle(freq.fourierspctrm(:,refidx,:,:));
        for tp = 1:length(freq.time)
            if tp <= length(freq.time)-twsmpl
                tempsync = abs(mean(exp(1i*tempphdiff(:,:,:,tp:tp+twsmpl)),4));
                plvspctrm(:,ch,:,tp) = tempsync;   
                clear tempsync
            end
        end
        clear tempphdiff
    end
    plv.plvspctrm = squeeze(mean(plvspctrm,1)); 
    clear plvspctrm 

    cfg             = [];
    cfg.frequency   = [3 7];
    cfg.avgoverfreq = 'yes';
    cfg.latency     = [0 8];
    cfg.avgovertime = 'yes';
    plv_mean        = ft_selectdata(cfg, plv);
    
    enc_call{5,pc} = plv_mean;

end


%% group level stats: 0-8 s encoding control vs PIP
source_path = 'D:\Projects\PIP_Data\EEG_analyses\source_results';
ft_path     = 'C:\Users\Danying Wang\Documents\MATLAB\toolbox\fieldtrip-20201229';
atlas       = ft_read_atlas([ft_path,'/template/atlas/aal/ROI_MNI_V4.nii']);
load([source_path,'\headmodel\template_grid.mat'])
load([ft_path,'\template\headmodel\standard_mri']);
load([source_path,'\encoding_3_7Hz_lcmv_plv_frontal_seed_allSME.mat'])

% group level stats: inference effect
enc_csinf = enc_call(1:2,[2:5 7:9]);

sourceTmpl                         = [];
sourceTmpl.inside                  = template_grid.inside;
sourceTmpl.dim                     = template_grid.dim;
sourceTmpl.pos                     = template_grid.pos;
sourceTmpl.unit                    = template_grid.unit;
sourceTmpl.plvspctrm               = nan(size(template_grid.pos,1),1);  

grandavgCInf = cell(1,size(enc_csinf,2));
grandavgCNInf = cell(1,size(enc_csinf,2));
grandavgCsinf = cell(1,size(enc_csinf,2));
% apply this source 'template' to ga data
for p = 1: size(enc_csinf,2)
    grandavgCInf{p} =  sourceTmpl;
    grandavgCInf{p}.plvspctrm(sourceTmpl.inside)  = enc_csinf{1,p}.plvspctrm; % mean(enc_csinf{1,p}.plvspctrm(:,5:13),2,'omitnan'); % 
    grandavgCNInf{p} =  sourceTmpl;
    grandavgCNInf{p}.plvspctrm(sourceTmpl.inside) = enc_csinf{2,p}.plvspctrm; % mean(enc_csinf{2,p}.plvspctrm(:,5:13),2,'omitnan'); % 
    grandavgCsinf{p} =  sourceTmpl;
    grandavgCsinf{p}.plvspctrm(sourceTmpl.inside) = enc_csinf{1,p}.plvspctrm - enc_csinf{2,p}.plvspctrm; % mean(enc_csinf{1,p}.plvspctrm(:,5:13),2,'omitnan') - mean(enc_csinf{2,p}.plvspctrm(:,5:13),2,'omitnan'); % 
end

% run statistics over subjects %
cfg=[];
cfg.dim              = grandavgCInf{1}.dim;
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.parameter        = 'plvspctrm';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(enc_csinf,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, grandavgCInf{:}, grandavgCNInf{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_stat_csinf    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_stat_csinf.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
cfg.funcolorlim    = [-6 6];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.atlas = atlas;
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_stat_csinf);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%%
sourceTmpl                         = [];
sourceTmpl.inside                  = template_grid.inside;
sourceTmpl.dim                     = template_grid.dim;
sourceTmpl.pos                     = template_grid.pos;
sourceTmpl.unit                    = template_grid.unit;
sourceTmpl.plvspctrm              = nan(size(template_grid.pos,1),1);  

enc_psinf = enc_pall(1:2,[1 2 4:9]);

% apply this source 'template' to ga data
grandavgPInf = cell(1,size(enc_psinf,2));
grandavgPNInf = cell(1,size(enc_psinf,2));
grandavgPsinf = cell(1,size(enc_psinf,2));
for p = 1: size(enc_psinf,2)
    grandavgPInf{p} =  sourceTmpl;
    grandavgPInf{p}.plvspctrm(sourceTmpl.inside)  = enc_psinf{1,p}.plvspctrm; % mean(enc_psinf{1,p}.plvspctrm(:,5:13),2,'omitnan'); % 
    grandavgPNInf{p} =  sourceTmpl;
    grandavgPNInf{p}.plvspctrm(sourceTmpl.inside) = enc_psinf{2,p}.plvspctrm; % mean(enc_psinf{2,p}.plvspctrm(:,5:13),2,'omitnan'); % 
    grandavgPsinf{p} =  sourceTmpl;
    grandavgPsinf{p}.plvspctrm(sourceTmpl.inside) = enc_psinf{1,p}.plvspctrm - enc_psinf{2,p}.plvspctrm; % mean(enc_psinf{1,p}.plvspctrm(:,5:13),2,'omitnan') - mean(enc_psinf{2,p}.plvspctrm(:,5:13),2,'omitnan'); % 
end

% run statistics over subjects %
cfg=[];
cfg.dim              = grandavgPInf{1}.dim;
cfg.parameter        = 'plvspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(enc_psinf,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, grandavgPInf{:}, grandavgPNInf{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_stat_psinf    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_stat_psinf.coordsys = 'mni';
cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
cfg.funcolorlim    = [-6 6];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.atlas = atlas;
cfg.axis = 'off';
cfg.location = 'min';
ft_sourceplot(cfg, sourceData_stat_psinf);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% interaction of inference effect
cfg=[];
cfg.dim              = grandavgCsinf{1}.dim;
cfg.parameter        = 'plvspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_indepsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

design = zeros(1,size(enc_csinf,2) + size(enc_psinf,2));
design(1,1:size(enc_csinf,2)) = 1;
design(1,(size(enc_csinf,2)+1):(size(enc_csinf,2)+...
size(enc_psinf,2))) = 2;
cfg.design           = design;
cfg.ivar             = 1;

stat = ft_sourcestatistics(cfg, grandavgCsinf{:}, grandavgPsinf{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_statdiff    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_statdiff.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
cfg.funcolorlim    = [-6 6];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.atlas = atlas;
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_statdiff);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% ROI analysis: bilateral Hippocampus
atlas = ft_convert_units(atlas, 'cm');

cfg = [];
cfg.atlas = atlas;
cfg.roi = {'Hippocampus_R'}; 
template_grid.coordsys = 'mni';
grid_maskMTL = ft_volumelookup(cfg, template_grid);

grid2 = template_grid;
grid_MTL = reshape(grid_maskMTL,length(grid2.pos),1);

sourceTmpl                         = [];
sourceTmpl.inside                  = zeros(length(grid2.pos),1);
sourceTmpl.inside(template_grid.inside(find(ismember(template_grid.inside,find(grid_MTL))))) = 1;
sourceTmpl.inside                  = logical(sourceTmpl.inside);
sourceTmpl.dim                     = grid2.dim;
sourceTmpl.pos                     = grid2.pos;
sourceTmpl.unit                    = grid2.unit;
sourceTmpl.plvspctrm               = nan(size(grid2.pos,1),1);  

%% control condition: subsequent inference effect
GA_MTLCinf  = cell(1,size(enc_csinf,2));
GA_MTLCNinf = cell(1,size(enc_csinf,2));
GA_MTLCsinf = cell(1,size(enc_csinf,2));
for p = 1: size(enc_csinf,2)
    GA_MTLCinf{p} =  sourceTmpl;
    GA_MTLCinf{p}.plvspctrm(sourceTmpl.inside) = enc_csinf{1,p}.plvspctrm(grid_MTL(template_grid.inside));
    GA_MTLCNinf{p} =  sourceTmpl;
    GA_MTLCNinf{p}.plvspctrm(sourceTmpl.inside) = enc_csinf{2,p}.plvspctrm(grid_MTL(template_grid.inside));
    GA_MTLCsinf{p} =  sourceTmpl;
    GA_MTLCsinf{p}.plvspctrm(sourceTmpl.inside) = enc_csinf{1,p}.plvspctrm(grid_MTL(template_grid.inside)) - enc_csinf{2,p}.plvspctrm(grid_MTL(template_grid.inside));
end

cfg                  = [];
cfg.dim              = GA_MTLCinf{1}.dim;
cfg.parameter        = 'plvspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 1; 

nsubj=size(enc_csinf,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

statconinf = ft_sourcestatistics(cfg, GA_MTLCinf{:}, GA_MTLCNinf{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_statCMTL    = ft_sourceinterpolate(cfg, statconinf, mri);     % interpolate the source data and the MRI    

sourceData_statCMTL.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
% cfg.funcolorlim    = 'zeromax';            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.crosshair = 'no';
cfg.axis = 'off';
cfg.atlas = atlas;
ft_sourceplot(cfg, sourceData_statCMTL);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% PIP
% apply this source 'template' to ga data
GA_MTLPinf  = cell(1,size(enc_psinf,2));
GA_MTLPNinf = cell(1,size(enc_psinf,2));
GA_MTLPsinf = cell(1,size(enc_psinf,2));
for p = 1: size(enc_psinf,2)
    GA_MTLPinf{p} =  sourceTmpl;
    GA_MTLPinf{p}.plvspctrm(sourceTmpl.inside) = enc_psinf{1,p}.plvspctrm(grid_MTL(template_grid.inside));
    GA_MTLPNinf{p} =  sourceTmpl;
    GA_MTLPNinf{p}.plvspctrm(sourceTmpl.inside) = enc_psinf{2,p}.plvspctrm(grid_MTL(template_grid.inside));
    GA_MTLPsinf{p} =  sourceTmpl;
    GA_MTLPsinf{p}.plvspctrm(sourceTmpl.inside) = enc_psinf{1,p}.plvspctrm(grid_MTL(template_grid.inside)) - enc_psinf{2,p}.plvspctrm(grid_MTL(template_grid.inside));
end

cfg                  = [];
cfg.dim              = GA_MTLPinf{1}.dim;
cfg.parameter        = 'plvspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = -1;

nsubj=size(enc_psinf,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, GA_MTLPinf{:}, GA_MTLPNinf{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_statPMTL    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_statPMTL.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
cfg.funcolorlim    = 'minzero';
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.axis = 'off';
cfg.atlas = atlas;
ft_sourceplot(cfg, sourceData_statPMTL);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% interaction of susbsequent inference
cfg=[];
cfg.dim              = GA_MTLCinf{1}.dim;
cfg.parameter        = 'plvspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_indepsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.05; % note that this only implies single-sided testing
cfg.tail             = 1;

design = zeros(1,size(enc_csinf,2) + size(enc_psinf,2));
design(1,1:size(enc_csinf,2)) = 1;
design(1,(size(enc_csinf,2)+1):(size(enc_csinf,2)+...
size(enc_psinf,2))) = 2;
cfg.design           = design;
cfg.ivar             = 1;

stat = ft_sourcestatistics(cfg, GA_MTLCsinf{:}, GA_MTLPsinf{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_statdiffMTL    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_statdiffMTL.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
% cfg.funcolorlim    = [-3 3];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.atlas = atlas;
cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_statdiffMTL);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% bar chart to illustrate the interaction between groups and subsequent inference
inf_con = cell2mat(cellfun(@(x) mean(x.plvspctrm,'omitnan'), GA_MTLCinf, 'UniformOutput', false));
ninf_con = cell2mat(cellfun(@(x) mean(x.plvspctrm,'omitnan'), GA_MTLCNinf, 'UniformOutput', false));
inf_pip = cell2mat(cellfun(@(x) mean(x.plvspctrm,'omitnan'), GA_MTLPinf, 'UniformOutput', false));
ninf_pip = cell2mat(cellfun(@(x) mean(x.plvspctrm,'omitnan'), GA_MTLPNinf, 'UniformOutput', false));

meaninf_con = mean(inf_con);
steinf_con = std(inf_con)./sqrt(length(inf_con)); 
meanninf_con = mean(ninf_con);
steninf_con = std(ninf_con)./sqrt(length(ninf_con)); 

meaninf_pip = mean(inf_pip);
steinf_pip = std(inf_pip)./sqrt(length(inf_pip)); 
meanninf_pip = mean(ninf_pip);
steninf_pip = std(ninf_pip)./sqrt(length(ninf_pip)); 

group_con = [meaninf_con meanninf_con; steinf_con steninf_con];
group_pip = [meaninf_pip meanninf_pip; steinf_pip steninf_pip];

figHPCsinf = figure;
b1 = bar(1, group_con(1,:), 'BarWidth',1,'FaceColor',[0.39 0.83 0.075]);
xBar1 = nan(size(b1));
for i = 1:length(xBar1)
    xBar1(i) = b1(i).XEndPoints;
end
hold
errorbar(xBar1, group_con(1,:),group_con(2,:),'Color',[0 0 0],'LineStyle','None','Marker','None','CapSize',5,'LineWidth',2);
b2 = bar(2, group_pip(1,:), 'BarWidth',1,'FaceColor',[0 0 1]);
xBar2 = nan(size(b2));
for i = 1:length(xBar2)
    xBar2(i) = b2(i).XEndPoints;
end
errorbar(xBar2, group_pip(1,:),group_pip(2,:),'Color',[0 0 0],'LineStyle','None','Marker','None','CapSize',5,'LineWidth',2);
legend([b1(1) b2(1)],'Control','PIP','Location','NorthEastOutside')
xticks([xBar1 xBar2])
xticklabels({'Inf.','Dir.','Inf.','Dir.'})
ylabel('PLV')
title([{'PLV averaged across voxels'}, {'within the Hippocampus ROI'}]);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
ax.TickDir = 'none';
box(ax,'off')

savefig(figHPCsinf, [figpath,filesep,'fig_inf_v_ninf_group_contrast_encoding_plv_8s_barchart_biHPC.fig'])

