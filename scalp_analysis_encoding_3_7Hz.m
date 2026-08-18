%% scalp analysis: encoding
% group effect
clearvars
close all

datapath = 'D:\Projects\PIP_Data';
figpath = 'D:\Projects\PIP_Data\EEG_analyses\summary\Figures';
resultspath = 'D:\Projects\PIP_Data\EEG_analyses\scalp_results';

pip_part = [2201 2203 2212 2214 2217 2218 2221 2222 2230];
con_part = [1934 2002 2107 2204 2210 2213 2228 2231 2303];

% frequency of interest
foi      = [3 7];

enc_pall = cell(2, length(pip_part));

pc    = 0;
pcsme = 0;
pcinf = 0;

for p = pip_part

    load([datapath,filesep,'PIP\Part',num2str(p),'_FTData_enc.mat'])
    
    pc = pc + 1;

    cfg=[];
    cfg.method='wavelet';
    cfg.output='pow';
    cfg.toi=-2:0.05:10;
    cfg.foi=1:0.5:30;
    cfg.width=5;
    cfg.pad='nextpow2';
    tfr=ft_freqanalysis(cfg,epoch_data);
    
    % baseline correct the TFR data
    cfg = [];
    cfg.baseline = [-1 -0.5];
    cfg.baselinetype = 'db';
    cfg.parameter = 'powspctrm';
    tfr_db = ft_freqbaseline(cfg, tfr);

    cfg             = [];
    cfg.nanmean     = 'yes';
    cfg.frequency   = foi;
    cfg.avgoverfreq = 'yes';
    tfr_mean        = ft_selectdata(cfg, tfr_db);

    enc_pall{1,pc} = tfr_db;
    enc_pall{2,pc} = tfr_mean;

    % subsequent memory effect
    cfg = [];
    cfg.trials = find(epoch_data.subAss==1);
    subAss_data     = ft_selectdata(cfg, epoch_data);
    
    cfg = [];
    cfg.trials = find(epoch_data.subAss==0);
    subNAss_data     = ft_selectdata(cfg, epoch_data);
    
    if ~isempty(subAss_data.subAss) && ~isempty(subNAss_data.subAss)
        pcsme = pcsme + 1;
    
        cfg=[];
        cfg.method='wavelet';
        cfg.output='pow';
        cfg.toi=-2:0.05:10;
        cfg.foi=1:0.5:30;
        cfg.width=5;
        cfg.pad='nextpow2';
        tfr_as=ft_freqanalysis(cfg,subAss_data);
        tfr_nas = ft_freqanalysis(cfg,subNAss_data);
        
        % baseline correct the TFR data
        cfg = [];
        cfg.baseline = [-1 -0.5];
        cfg.baselinetype = 'db';
        cfg.parameter = 'powspctrm';
        tfr_asdb = ft_freqbaseline(cfg, tfr_as);
        tfr_nasdb = ft_freqbaseline(cfg, tfr_nas);
        
        cfg             = [];
        cfg.nanmean     = 'yes';
        cfg.frequency   = foi;
        cfg.avgoverfreq = 'yes';
        tfr_asmean        = ft_selectdata(cfg, tfr_asdb);
        tfr_nasmean        = ft_selectdata(cfg, tfr_nasdb);

        cfg             = [];
        cfg.nanmean     = 'yes';
        cfg.latency     = [0 8];
        cfg.avgovertime = 'yes';
        tfr_asmtime      = ft_selectdata(cfg, tfr_asdb);
        tfr_nasmtime     = ft_selectdata(cfg, tfr_nasdb);

        enc_psme{1,pcsme} = tfr_asmean;
        enc_psme{2,pcsme} = tfr_nasmean;
        enc_psme{3,pcsme} = tfr_asdb;
        enc_psme{4,pcsme} = tfr_nasdb;
        enc_psme{5,pcsme} = tfr_asmtime;
        enc_psme{6,pcsme} = tfr_nasmtime;
        
    end

    % subsequent inference effect    
    load([datapath,filesep,'PIP\Part',num2str(p),'_FTData_enc_s.mat'])

    cfg = [];
    cfg.trials = find(epoch_data.subAss==1 & epoch_data.subInd==1);
    subInf_data     = ft_selectdata(cfg, epoch_data);
    
    cfg = [];
    cfg.trials = find(epoch_data.subAss==1 & epoch_data.subInd==0);
    subNInf_data     = ft_selectdata(cfg, epoch_data);
    
    if ~isempty(subInf_data.subInd) && ~isempty(subNInf_data.subInd)
        pcinf = pcinf + 1;
    
        cfg=[];
        cfg.method='wavelet';
        cfg.output='pow';
        cfg.toi=-2:0.05:10;
        cfg.foi=1:0.5:30;
        cfg.width=5;
        cfg.pad='nextpow2';
        tfr_inf=ft_freqanalysis(cfg,subInf_data);
        tfr_ninf = ft_freqanalysis(cfg,subNInf_data);
        
        % baseline correct the TFR data
        cfg = [];
        cfg.baseline = [-1 -0.5];
        cfg.baselinetype = 'db';
        cfg.parameter = 'powspctrm';
        tfr_infdb = ft_freqbaseline(cfg, tfr_inf);
        tfr_ninfdb = ft_freqbaseline(cfg, tfr_ninf);
        
        cfg             = [];
        cfg.nanmean     = 'yes';
        cfg.frequency   = foi;
        cfg.avgoverfreq = 'yes';
        tfr_infmean        = ft_selectdata(cfg, tfr_infdb);
        tfr_ninfmean        = ft_selectdata(cfg, tfr_ninfdb);

        enc_psinf{1,pcinf} = tfr_infmean;
        enc_psinf{2,pcinf} = tfr_ninfmean;

        enc_psinf{3,pcinf} = tfr_infdb;
        enc_psinf{4,pcinf} = tfr_ninfdb;
    end

    clear epoch_data
end

enc_call = cell(2, length(con_part));

pc = 0;
pcsme = 0;
pcinf = 0;

for p = con_part
    % p = part;
    
    load([datapath,filesep,'Control\Part',num2str(p),'_FTData_enc.mat'])

    pc = pc + 1;

    cfg=[];
    cfg.method='wavelet';
    cfg.output='pow';
    cfg.toi=-2:0.05:10;
    cfg.foi=1:0.5:30;
    cfg.width=5;
    cfg.pad='nextpow2';
    tfr=ft_freqanalysis(cfg,epoch_data);
    
    % baseline correct the TFR data
    cfg = [];
    cfg.baseline = [-1 -0.5];
    cfg.baselinetype = 'db';
    cfg.parameter = 'powspctrm';
    tfr_db = ft_freqbaseline(cfg, tfr);

    cfg             = [];
    cfg.nanmean     = 'yes';
    cfg.frequency   = foi;
    cfg.avgoverfreq = 'yes';
    tfr_mean        = ft_selectdata(cfg, tfr_db);

    enc_call{1,pc} = tfr_db;
    enc_call{2,pc} = tfr_mean;

    % subsequent memory effect
    cfg = [];
    cfg.trials = find(epoch_data.subAss==1);
    subAss_data     = ft_selectdata(cfg, epoch_data);
    
    cfg = [];
    cfg.trials = find(epoch_data.subAss==0);
    subNAss_data     = ft_selectdata(cfg, epoch_data);
    
    if ~isempty(subAss_data.subAss) && ~isempty(subNAss_data.subAss)
        pcsme = pcsme + 1;
    
        cfg=[];
        cfg.method='wavelet';
        cfg.output='pow';
        cfg.toi=-2:0.05:10;
        cfg.foi=1:0.5:30;
        cfg.width=5;
        cfg.pad='nextpow2';
        tfr_as=ft_freqanalysis(cfg,subAss_data);
        tfr_nas = ft_freqanalysis(cfg,subNAss_data);
        
        % baseline correct the TFR data
        cfg = [];
        cfg.baseline = [-1 -0.5];
        cfg.baselinetype = 'db';
        cfg.parameter = 'powspctrm';
        tfr_asdb = ft_freqbaseline(cfg, tfr_as);
        tfr_nasdb = ft_freqbaseline(cfg, tfr_nas);
        
        cfg             = [];
        cfg.nanmean     = 'yes';
        cfg.frequency   = foi;
        cfg.avgoverfreq = 'yes';
        tfr_asmean        = ft_selectdata(cfg, tfr_asdb);
        tfr_nasmean        = ft_selectdata(cfg, tfr_nasdb);

        cfg             = [];
        cfg.nanmean     = 'yes';
        cfg.latency     = [0 8];
        cfg.avgovertime = 'yes';
        tfr_asmtime      = ft_selectdata(cfg, tfr_asdb);
        tfr_nasmtime     = ft_selectdata(cfg, tfr_nasdb);

        enc_csme{1,pcsme} = tfr_asmean;
        enc_csme{2,pcsme} = tfr_nasmean;
        enc_csme{3,pcsme} = tfr_asdb;
        enc_csme{4,pcsme} = tfr_nasdb;
        enc_csme{5,pcsme} = tfr_asmtime;
        enc_csme{6,pcsme} = tfr_nasmtime;
        
    end

    % subsequent inference effect
    load([datapath,filesep,'Control\Part',num2str(p),'_FTData_enc_s.mat'])

    cfg = [];
    cfg.trials = find(epoch_data.subAss==1 & epoch_data.subInd==1);
    subInf_data     = ft_selectdata(cfg, epoch_data);
    
    cfg = [];
    cfg.trials = find(epoch_data.subAss==1 & epoch_data.subInd==0);
    subNInf_data     = ft_selectdata(cfg, epoch_data);
    
    if ~isempty(subInf_data.subInd) && ~isempty(subNInf_data.subInd)
        pcinf = pcinf + 1;
    
        cfg=[];
        cfg.method='wavelet';
        cfg.output='pow';
        cfg.toi=-2:0.05:10;
        cfg.foi=1:0.5:30;
        cfg.width=5;
        cfg.pad='nextpow2';
        tfr_inf=ft_freqanalysis(cfg,subInf_data);
        tfr_ninf = ft_freqanalysis(cfg,subNInf_data);
        
        % baseline correct the TFR data
        cfg = [];
        cfg.baseline = [-1 -0.5];
        cfg.baselinetype = 'db';
        cfg.parameter = 'powspctrm';
        tfr_infdb = ft_freqbaseline(cfg, tfr_inf);
        tfr_ninfdb = ft_freqbaseline(cfg, tfr_ninf);
        
        cfg             = [];
        cfg.nanmean     = 'yes';
        cfg.frequency   = foi;
        cfg.avgoverfreq = 'yes';
        tfr_infmean        = ft_selectdata(cfg, tfr_infdb);
        tfr_ninfmean        = ft_selectdata(cfg, tfr_ninfdb);

        enc_csinf{1,pcinf} = tfr_infmean;
        enc_csinf{2,pcinf} = tfr_ninfmean;

        enc_csinf{3,pcinf} = tfr_infdb;
        enc_csinf{4,pcinf} = tfr_ninfdb;

    end

    clear epoch_data
end

cfg = [];
cfg.parameter = 'powspctrm';
cfg.keepindividual = 'yes';
GA_pall = ft_freqgrandaverage(cfg, enc_pall{2,:});   
GA_call = ft_freqgrandaverage(cfg, enc_call{2,:});   
GA_pas  = ft_freqgrandaverage(cfg, enc_psme{1,:});   
GA_pnas = ft_freqgrandaverage(cfg, enc_psme{2,:});   
GA_cas  = ft_freqgrandaverage(cfg, enc_csme{1,:});   
GA_cnas = ft_freqgrandaverage(cfg, enc_csme{2,:});   
GA_pinf = ft_freqgrandaverage(cfg, enc_psinf{1,:});   
GA_pninf = ft_freqgrandaverage(cfg, enc_psinf{2,:});   
GA_cinf = ft_freqgrandaverage(cfg, enc_csinf{1,:});   
GA_cninf = ft_freqgrandaverage(cfg, enc_csinf{2,:});   
GA_past  = ft_freqgrandaverage(cfg, enc_psme{5,:});   
GA_pnast = ft_freqgrandaverage(cfg, enc_psme{6,:});   
GA_cast  = ft_freqgrandaverage(cfg, enc_csme{5,:});   
GA_cnast = ft_freqgrandaverage(cfg, enc_csme{6,:});   

cfg = [];
cfg.parameter = 'powspctrm';
cfg.operation = 'subtract';
GAsme_pip  = ft_math(cfg, GA_pas, GA_pnas);
GAsme_con  = ft_math(cfg, GA_cas, GA_cnas);
GAsinf_pip = ft_math(cfg, GA_pinf, GA_pninf);
GAsinf_con = ft_math(cfg, GA_cinf, GA_cninf);
GAsme_pipt  = ft_math(cfg, GA_past, GA_pnast);
GAsme_cont  = ft_math(cfg, GA_cast, GA_cnast);

cfg = [];
cfg.elec = tfr_asdb.elec;
cfg.rotate = 90;
lay = ft_prepare_layout(cfg);

%% stats: control post-stimulus vs baseline
cfg = [];
cfg.latency          = [0 8];
cfg.avgovertime      = 'yes';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.clusteralpha     = 0.05;
cfg.clusterstatistic = 'maxsum';
cfg.minnbchan        = 2;
cfg.tail             = 0;
cfg.clustertail      = 0;
cfg.alpha            = 0.025;
cfg.numrandomization = 5000;
% specifies with which sensors other sensors can form clusters
cfg_neighb.method    = 'triangulation';
cfg_neighb.layout    = lay;
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GA_call);

design      = zeros(2,size(GA_call.powspctrm,1)*2);
design(1,:) = repmat(1:size(GA_call.powspctrm,1),[1 2]);
design(2,:) = [ones(1,size(GA_call.powspctrm,1)),ones(1,size(GA_call.powspctrm,1))+1];
cfg.design  = design;
cfg.uvar    = 1;
cfg.ivar    = 2;

null_hyp = rmfield(GA_call,'powspctrm');
null_hyp.powspctrm = zeros(size(GA_call.powspctrm));

[stat_enc_con] = ft_freqstatistics(cfg, GA_call, null_hyp);

%% stats: PIP post-stimulus vs baseline
cfg = [];
cfg.latency          = [0 8];
cfg.avgovertime      = 'yes';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.clusteralpha     = 0.05;
cfg.clusterstatistic = 'maxsum';
cfg.minnbchan        = 2;
cfg.tail             = 0;
cfg.clustertail      = 0;
cfg.alpha            = 0.025;
cfg.numrandomization = 5000;
% specifies with which sensors other sensors can form clusters
cfg_neighb.method    = 'triangulation';
cfg_neighb.layout    = lay;
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GA_pall);

design      = zeros(2,size(GA_pall.powspctrm,1)*2);
design(1,:) = repmat(1:size(GA_pall.powspctrm,1),[1 2]);
design(2,:) = [ones(1,size(GA_pall.powspctrm,1)),ones(1,size(GA_pall.powspctrm,1))+1];
cfg.design   = design;
cfg.uvar     = 1;
cfg.ivar     = 2;

null_hyp = rmfield(GA_pall,'powspctrm');
null_hyp.powspctrm = zeros(size(GA_pall.powspctrm));

[stat_enc_pip] = ft_freqstatistics(cfg, GA_pall, null_hyp);

%% stats: across group post-stimulus vs baseline
% concatenate
enc_all = [enc_call(2,:) enc_pall(2,:)];

cfg = [];
cfg.parameter = 'powspctrm';
cfg.keepindividual = 'yes';
GA_enc = ft_freqgrandaverage(cfg, enc_all{:});   

cfg = [];
cfg.latency          = [0 8];
cfg.avgovertime      = 'yes';
% cfg.avgoverchan      = 'yes';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.clusteralpha     = 0.05;
cfg.clusterstatistic = 'maxsum';
cfg.minnbchan        = 2;
cfg.tail             = 0;
cfg.clustertail      = 0;
cfg.alpha            = 0.025;
cfg.numrandomization = 5000;
% specifies with which sensors other sensors can form clusters
cfg_neighb.method    = 'triangulation';
cfg_neighb.layout    = lay;
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GA_enc);

design      = zeros(2,size(GA_enc.powspctrm,1)*2);
design(1,:) = repmat(1:size(GA_enc.powspctrm,1),[1 2]);
design(2,:) = [ones(1,size(GA_enc.powspctrm,1)),ones(1,size(GA_enc.powspctrm,1))+1];
cfg.design   = design;
cfg.uvar     = 1;
cfg.ivar     = 2;

null_hyp = rmfield(GA_enc,'powspctrm');
null_hyp.powspctrm = zeros(size(GA_enc.powspctrm));

[stat_enc] = ft_freqstatistics(cfg, GA_enc, null_hyp);

%% Figure 3A: plot TFR for mean across all channels
% concatenate
enc_TFRall = [enc_call(1,:) enc_pall(1,:)];

cfg = [];
cfg.parameter = 'powspctrm';
cfg.keepindividual = 'yes';
GA_TFRenc = ft_freqgrandaverage(cfg, enc_TFRall{:});   

cfg             = [];
cfg.avgoverchan = 'yes';
GA_enc_allch    = ft_selectdata(cfg, GA_TFRenc);

fig3a = figure;
pcolor(GA_enc_allch.time, GA_enc_allch.freq, squeeze(mean(GA_enc_allch.powspctrm,1)));
hold on;
xline(0,'LineWidth',2,'LineStyle','--');
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title([{'Encoding: all groups'}, {'average across all channels'}]);
xlim([-1 7.5])
colorbar;
axis xy;
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
box(ax,'off');
c = colorbar;
c.Label.String = 'Power (dB)';
shading(ax,'interp');

savefig(fig3a, [figpath,filesep,'fig3a_encoding_allgroups.fig'])

%% Figure 3ASup: use ft_topoplotTFR to plot the cluster
cfg=[];
cfg.layout=lay;
cfg.xlim  = [0 8];
% cfg.zlim  = [-1 4];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
cfg.highlight = 'on';
cfg.highlightsize = 10;
[cfg.highlightchannel,~] = find(squeeze(stat_enc.mask)==1);
fig3as = figure; 
ft_topoplotTFR(cfg,stat_enc);
title([{'Post-stimulus theta'},{'Average across 0 and 8 s'}])
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(fig3as, [figpath,filesep,'fig3as_post_stimulus_3_7Hz_power_topo.fig'])

%% average across all sensors and all 8 s time window for ANOVA
cfg             = [];
cfg.latency     = [0 8];
cfg.avgovertime = 'yes';
cfg.avgoverchan = 'yes';
GA_call_anova    = ft_selectdata(cfg, GA_call);
GA_pall_anova    = ft_selectdata(cfg, GA_pall);

encoding_anova = array2table([GA_call_anova.powspctrm ones(size(GA_call_anova.powspctrm,1),1); GA_pall_anova.powspctrm ones(size(GA_pall_anova.powspctrm,1),1)*2], ...
    'VariableNames',{'post_stim_theta_power','group'});

writetable(encoding_anova,[resultspath,'\encoding_poststim_',num2str(foi(1)),'_',num2str(foi(2)),...
    'Hz_',num2str(cfg.latency(1)),'_',num2str(cfg.latency(2)),'s_anova.csv'],'Delimiter',',');

%% stats: PIP vs Control sme
cfg = [];
cfg.latency          = [0 8];
cfg.avgovertime      = 'yes';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_indepsamplesT';
cfg.correctm         = 'cluster';
cfg.clusteralpha     = 0.05;
cfg.clusterstatistic = 'maxsum';
cfg.minnbchan        = 2;
cfg.tail             = 0;
cfg.clustertail      = 0;
cfg.alpha            = 0.025;
cfg.numrandomization = 5000;
% specifies with which sensors other sensors can form clusters
cfg_neighb.method    = 'triangulation';
cfg_neighb.layout    = lay;
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GAsme_con);

design = zeros(1,size(GAsme_con.powspctrm,1) + size(GAsme_pip.powspctrm,1));
design(1,1:size(GAsme_con.powspctrm,1)) = 1;
design(1,(size(GAsme_con.powspctrm,1)+1):(size(GAsme_con.powspctrm,1)+...
size(GAsme_pip.powspctrm,1))) = 2;

cfg.design           = design;
cfg.ivar             = 1;

[stat_sme_diff] = ft_freqstatistics(cfg, GAsme_con, GAsme_pip);

%% Figure 3B: plot TFR for mean across all channels
cfg = [];
cfg.parameter = 'powspctrm';
cfg.keepindividual = 'yes';
GA_pasdb  = ft_freqgrandaverage(cfg, enc_psme{3,:});   
GA_pnasdb = ft_freqgrandaverage(cfg, enc_psme{4,:});   
GA_casdb  = ft_freqgrandaverage(cfg, enc_csme{3,:});   
GA_cnasdb = ft_freqgrandaverage(cfg, enc_csme{4,:});   

cfg = [];
cfg.parameter = 'powspctrm';
cfg.operation = 'subtract';
GAsme_pipdb  = ft_math(cfg, GA_pasdb, GA_pnasdb);
GAsme_condb  = ft_math(cfg, GA_casdb, GA_cnasdb);

cfg             = [];
cfg.avgoverchan = 'yes';
GA_psme_allch    = ft_selectdata(cfg, GAsme_pipdb);
GA_csme_allch    = ft_selectdata(cfg, GAsme_condb);

fig3b = figure('Position', [10 10 1450 500]);
subplot(1,2,1)
pcolor(GA_csme_allch.time, GA_csme_allch.freq, squeeze(mean(GA_csme_allch.powspctrm,1)));
hold on;
xline(0,'LineWidth',2,'LineStyle','--');
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title([{'Control: SME'}, {'average across all channels'}]);
xlim([-1 7.5])
clim([-2 4])
colorbar;
axis xy;
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
box(ax,'off');
c = colorbar;
c.Label.String = 'Power (dB)';
shading(ax,'interp');

subplot(1,2,2)
pcolor(GA_psme_allch.time, GA_psme_allch.freq, squeeze(mean(GA_psme_allch.powspctrm,1)));
hold on;
xline(0,'LineWidth',2,'LineStyle','--');
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title([{'PIP: SME'}, {'average across all channels'}]);
xlim([-1 7.5])
clim([-2 4])
colorbar;
axis xy;
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
box(ax,'off');
c = colorbar;
c.Label.String = 'Power (dB)';
shading(ax,'interp');

savefig(fig3b, [figpath,filesep,'fig3b_group_contrast_SME_tfr.fig'])

%% Control SME: stats 
cfg = [];
cfg.latency          = [0 8];
cfg.avgovertime      = 'yes';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.clusteralpha     = 0.05;
cfg.clusterstatistic = 'maxsum';
cfg.minnbchan        = 2;
cfg.tail             = 0;
cfg.clustertail      = 0;
cfg.alpha            = 0.025;
cfg.numrandomization = 5000;
% specifies with which sensors other sensors can form clusters
cfg_neighb.method    = 'triangulation';
cfg_neighb.layout    = lay;
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GA_cas);

design      = zeros(2,size(GA_cas.powspctrm,1)*2);
design(1,:) = repmat(1:size(GA_cas.powspctrm,1),[1 2]);
design(2,:) = [ones(1,size(GA_cas.powspctrm,1)),ones(1,size(GA_cas.powspctrm,1))+1];
cfg.design  = design;
cfg.uvar    = 1;
cfg.ivar    = 2;

[stat_sme_con] = ft_freqstatistics(cfg, GA_cas, GA_cnas);

%% PIP SME: stats 
cfg = [];
cfg.latency          = [0 8];
cfg.avgovertime      = 'yes';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.clusteralpha     = 0.05;
cfg.clusterstatistic = 'maxsum';
cfg.minnbchan        = 2;
cfg.tail             = 0;
cfg.clustertail      = 0;
cfg.alpha            = 0.025;
cfg.numrandomization = 5000;
% specifies with which sensors other sensors can form clusters
cfg_neighb.method    = 'triangulation';
cfg_neighb.layout    = lay;
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GA_pas);

design      = zeros(2,size(GA_pas.powspctrm,1)*2);
design(1,:) = repmat(1:size(GA_pas.powspctrm,1),[1 2]);
design(2,:) = [ones(1,size(GA_pas.powspctrm,1)),ones(1,size(GA_pas.powspctrm,1))+1];
cfg.design   = design;
cfg.uvar     = 1;
cfg.ivar     = 2;

[stat_sme_pip] = ft_freqstatistics(cfg, GA_pas, GA_pnas);

%% Figure 3C: use ft_topoplotTFR to plot the cluster
cfg=[];
cfg.layout=lay;
cfg.xlim  = [0 8];
cfg.zlim  = [-1 4];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
cfg.highlight = 'on';
cfg.highlightsize = 10;
[cfg.highlightchannel,~] = find(squeeze(stat_sme_diff.posclusterslabelmat)==1);
fig3c3 = figure; 
ft_topoplotTFR(cfg,stat_sme_diff);
title([{'Group difference'},{'Average across 0 and 8 s'}])
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(fig3c3, [figpath,filesep,'fig3c_group_contrast_SME_topo.fig'])

cfg=[];
cfg.layout=lay;
cfg.xlim  = [0 8];
cfg.zlim  = [-1 4];
cfg.parameter='stat';
cfg.comment  = 'no';
cfg.marker    = 'off';
cfg.highlight = 'on';
cfg.highlightsize = 10;
[cfg.highlightchannel,~] = find(squeeze(stat_sme_con.posclusterslabelmat)==1);
fig3c1 = figure;
ft_topoplotTFR(cfg,stat_sme_con);
title('SME control group: 0 to 8 s')
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(fig3c1, [figpath,filesep,'fig3c_control_SME_topo.fig'])

cfg=[];
cfg.layout=lay;
cfg.xlim  = [0 8];
cfg.zlim  = [-1 4];
cfg.parameter='stat';
cfg.comment  = 'no';
cfg.marker    = 'off';
fig3c2 = figure;
ft_topoplotTFR(cfg,stat_sme_pip);
title('SME pip group: 0 to 8 s')
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(fig3c2, [figpath,filesep,'fig3c_pip_SME_topo.fig'])

%% Figure 3D: use ft_topoplotTFR to plot the cluster
% stats: PIP vs Control sme: no average across the whole 8 s
cfg = [];
cfg.latency          = [0 8];
cfg.avgovertime      = 'yes';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_indepsamplesT';
cfg.correctm         = 'cluster';
cfg.clusteralpha     = 0.05;
cfg.clusterstatistic = 'maxsum';
cfg.minnbchan        = 2;
cfg.tail             = 0;
cfg.clustertail      = 0;
cfg.alpha            = 0.025;
cfg.numrandomization = 5000;
% specifies with which sensors other sensors can form clusters
cfg_neighb.method    = 'triangulation';
cfg_neighb.layout    = lay;
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GAsme_con);

design = zeros(1,size(GAsme_con.powspctrm,1) + size(GAsme_pip.powspctrm,1));
design(1,1:size(GAsme_con.powspctrm,1)) = 1;
design(1,(size(GAsme_con.powspctrm,1)+1):(size(GAsme_con.powspctrm,1)+...
size(GAsme_pip.powspctrm,1))) = 2;

cfg.design           = design;
cfg.ivar             = 1;
[stat_sme_diff]      = ft_freqstatistics(cfg, GAsme_con, GAsme_pip);

[~,timeidx2] = find(squeeze(stat_sme_diff.posclusterslabelmat)==1);
timelim2     = stat_sme_diff.time(unique(timeidx2));

[~,timeidx1] = find(squeeze(stat_sme_diff.posclusterslabelmat)==2);
timelim1     = stat_sme_diff.time(unique(timeidx1));

cfg=[];
cfg.layout=lay;
cfg.xlim  = [min(timelim1) max(timelim1)];
cfg.zlim  = [0 4];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
cfg.highlight = 'on';
cfg.highlightsize = 10;
[cfg.highlightchannel,~] = find(squeeze(stat_sme_diff.posclusterslabelmat)==2);
fig3d1 = figure;
ft_topoplotTFR(cfg,stat_sme_diff);
title([num2str(min(timelim1)),' to ', num2str(max(timelim1)),'s'])
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(fig3d1, [figpath,filesep,'fig3d_group_contrast_SME_cluster1_topo.fig'])

cfg=[];
cfg.layout=lay;
cfg.xlim  = [min(timelim2) max(timelim2)];
cfg.zlim  = [0 4];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
cfg.highlight = 'on';
cfg.highlightsize = 10;
[cfg.highlightchannel,~] = find(squeeze(stat_sme_diff.posclusterslabelmat)==1);
fig3d2 = figure;
ft_topoplotTFR(cfg,stat_sme_diff);
title([num2str(min(timelim2)),' to ', num2str(max(timelim2)),'s'])
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(fig3d2, [figpath,filesep,'fig3d_group_contrast_SME_cluster2_topo.fig'])

%% average across all sensors and all 8 s time window for 2x2 ANOVA
cfg             = [];
cfg.latency     = [0 8];
cfg.avgovertime = 'yes';
cfg.avgoverchan = 'yes';
GA_cas_anova    = ft_selectdata(cfg, GA_cas);
GA_cnas_anova   = ft_selectdata(cfg, GA_cnas);
GA_pas_anova    = ft_selectdata(cfg, GA_pas);
GA_pnas_anova   = ft_selectdata(cfg, GA_pnas);

sme_anova = array2table([GA_cas_anova.powspctrm GA_cnas_anova.powspctrm ones(size(enc_csme,2),1); GA_pas_anova.powspctrm GA_pnas_anova.powspctrm ones(size(enc_psme,2),1)*2], ...
    'VariableNames',{'theta_power_hit','theta_power_missed','group'});

writetable(sme_anova,[resultspath,'\encoding_sme_',num2str(foi(1)),'_',num2str(foi(2)),'Hz_',num2str(cfg.latency(1)),...
    '_',num2str(cfg.latency(2)),'s_anova.csv'],'Delimiter',',');

% bar chart
meanR_con = mean(GA_cas_anova.powspctrm);
steR_con = std(GA_cas_anova.powspctrm)./sqrt(length(GA_cas_anova.powspctrm)); 
meanF_con = mean(GA_cnas_anova.powspctrm);
steF_con = std(GA_cnas_anova.powspctrm)./sqrt(length(GA_cnas_anova.powspctrm)); 

meanR_pip = mean(GA_pas_anova.powspctrm);
steR_pip = std(GA_pas_anova.powspctrm)./sqrt(length(GA_pas_anova.powspctrm)); 
meanF_pip = mean(GA_pnas_anova.powspctrm);
steF_pip = std(GA_pnas_anova.powspctrm)./sqrt(length(GA_pnas_anova.powspctrm)); 

group_con = [meanR_con meanF_con; steR_con steF_con];
group_pip = [meanR_pip meanF_pip; steR_pip steF_pip];

figbarSME = figure;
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
legend([b1(1) b2(1)],'Control','PIP','location','southeast')
xticks([xBar1 xBar2])
xticklabels({'Hit','Missed','Hit','Missed'})
ylabel('Power (dB)')
title([{'Power averaged across channels'}, {'and 0 and 8 s'}]);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
ax.TickDir = 'none';
box(ax,'off')
savefig(figbarSME, [figpath,filesep,'fig3c_encoding_sme_group_contrast_barchart.fig'])

%% stats: across group subsequently remembered vs. forgotten
% concatenate
as_all = [enc_csme(1,:) enc_psme(1,:)];
nas_all = [enc_csme(2,:) enc_psme(2,:)];

cfg = [];
cfg.parameter = 'powspctrm';
cfg.keepindividual = 'yes';
GA_as = ft_freqgrandaverage(cfg, as_all{:});   
GA_nas = ft_freqgrandaverage(cfg, nas_all{:});   

cfg = [];
cfg.latency          = [0 8];
cfg.avgovertime      = 'yes';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.clusteralpha     = 0.05;
cfg.clusterstatistic = 'maxsum';
cfg.minnbchan        = 2;
cfg.tail             = 0;
cfg.clustertail      = 0;
cfg.alpha            = 0.025;
cfg.numrandomization = 5000;
% specifies with which sensors other sensors can form clusters
cfg_neighb.method    = 'triangulation';
cfg_neighb.layout    = lay;
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GA_as);

design      = zeros(2,size(GA_as.powspctrm,1)*2);
design(1,:) = repmat(1:size(GA_as.powspctrm,1),[1 2]);
design(2,:) = [ones(1,size(GA_as.powspctrm,1)),ones(1,size(GA_as.powspctrm,1))+1];
cfg.design   = design;
cfg.uvar     = 1;
cfg.ivar     = 2;

[stat_sme_all] = ft_freqstatistics(cfg, GA_as, GA_nas);

%% Control subsequent inference: stats 
cfg = [];
cfg.latency          = [0 8];
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.clusteralpha     = 0.05;
cfg.clusterstatistic = 'maxsum';
cfg.minnbchan        = 2;
cfg.tail             = 0;
cfg.clustertail      = 0;
cfg.alpha            = 0.025;
cfg.numrandomization = 5000;
% specifies with which sensors other sensors can form clusters
cfg_neighb.method    = 'triangulation';
cfg_neighb.layout    = lay;
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GA_cinf);

design      = zeros(2,size(GA_cinf.powspctrm,1)*2);
design(1,:) = repmat(1:size(GA_cinf.powspctrm,1),[1 2]);
design(2,:) = [ones(1,size(GA_cinf.powspctrm,1)),ones(1,size(GA_cinf.powspctrm,1))+1];
cfg.design   = design;
cfg.uvar     = 1;
cfg.ivar     = 2;

[stat_sinf_con] = ft_freqstatistics(cfg, GA_cinf, GA_cninf);

%% Figure 3F: use ft_topoplotTFR to plot the cluster
% control
[~,timeidx] = find(squeeze(stat_sinf_con.posclusterslabelmat)==1);
timelim     = stat_sinf_con.time(unique(timeidx));

cfg=[];
cfg.layout=lay;
cfg.xlim  = [min(timelim) max(timelim)];
cfg.zlim  = [-1.5 2.5];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
cfg.highlight = 'on';
cfg.highlightsize = 10;
[cfg.highlightchannel,~] = find(squeeze(stat_sinf_con.posclusterslabelmat)==1);
fig3f1 = figure; 
ft_topoplotTFR(cfg,stat_sinf_con);
title([num2str(min(timelim)),' to ', num2str(max(timelim)), 's'])
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(fig3f1, [figpath,filesep,'fig3f_control_Inf_topo.fig'])

%% PIP subsequent inference: stats 
cfg = [];
cfg.latency          = [0 8];
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.clusteralpha     = 0.05;
cfg.clusterstatistic = 'maxsum';
cfg.minnbchan        = 2;
cfg.tail             = 0;
cfg.clustertail      = 0;
cfg.alpha            = 0.025;
cfg.numrandomization = 5000;
% specifies with which sensors other sensors can form clusters
cfg_neighb.method    = 'triangulation';
cfg_neighb.layout    = lay;
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GA_pinf);

design      = zeros(2,size(GA_pinf.powspctrm,1)*2);
design(1,:) = repmat(1:size(GA_pinf.powspctrm,1),[1 2]);
design(2,:) = [ones(1,size(GA_pinf.powspctrm,1)),ones(1,size(GA_pinf.powspctrm,1))+1];
cfg.design   = design;
cfg.uvar     = 1;
cfg.ivar     = 2;

[stat_sinf_pip] = ft_freqstatistics(cfg, GA_pinf, GA_pninf);

%% stats: PIP vs Control inf
cfg = [];
cfg.latency          = [min(timelim) max(timelim)];
cfg.avgovertime      = 'yes';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_indepsamplesT';
cfg.correctm         = 'cluster';
cfg.clusteralpha     = 0.05;
cfg.clusterstatistic = 'maxsum';
cfg.minnbchan        = 2;
cfg.tail             = 0;
cfg.clustertail      = 0;
cfg.alpha            = 0.025;
cfg.numrandomization = 5000;
% specifies with which sensors other sensors can form clusters
cfg_neighb.method    = 'triangulation';
cfg_neighb.layout    = lay;
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GAsinf_con);

design = zeros(1,size(GAsinf_con.powspctrm,1) + size(GAsinf_pip.powspctrm,1));
design(1,1:size(GAsinf_con.powspctrm,1)) = 1;
design(1,(size(GAsinf_con.powspctrm,1)+1):(size(GAsinf_con.powspctrm,1)+...
size(GAsinf_pip.powspctrm,1))) = 2;

cfg.design           = design;
cfg.ivar             = 1;

[stat_sinf_diff] = ft_freqstatistics(cfg, GAsinf_con, GAsinf_pip);


%% Figure 3D: control vs PIP
cfg=[];
cfg.layout=lay;
cfg.xlim  = [min(timelim) max(timelim)];
cfg.zlim  = [-1.5 2.5];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
cfg.highlight = 'on';
cfg.highlightsize = 10;
[cfg.highlightchannel,~] = find(squeeze(stat_sinf_diff.posclusterslabelmat)==1);
fig3f2 = figure; 
ft_topoplotTFR(cfg,stat_sinf_diff);
title([num2str(min(timelim)),' to ', num2str(max(timelim)), 's'])
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(fig3f2, [figpath,filesep,'fig3d_group_contrast_Inf_topo.fig'])

%% average across all sensors and all 8 s time window for 2x2 ANOVA
cfg             = [];
cfg.latency     = [0 8];
cfg.avgovertime = 'yes';
cfg.avgoverchan = 'yes';
GA_cinf_anova   = ft_selectdata(cfg, GA_cinf);
GA_cninf_anova  = ft_selectdata(cfg, GA_cninf);
GA_pinf_anova   = ft_selectdata(cfg, GA_pinf);
GA_pninf_anova  = ft_selectdata(cfg, GA_pninf);

sme_anova = array2table([GA_cinf_anova.powspctrm GA_cninf_anova.powspctrm ones(size(enc_csinf,2),1); GA_pinf_anova.powspctrm GA_pninf_anova.powspctrm ones(size(enc_psinf,2),1)*2], ...
    'VariableNames',{'theta_power_inf','theta_power_ninf','group'});

writetable(sme_anova,[resultspath,'\encoding_sinf_',num2str(foi(1)),'_',num2str(foi(2)),'Hz_',num2str(cfg.latency(1)),'_',...
    num2str(cfg.latency(2)),'s_anova.csv'],'Delimiter',',');

% bar chart
meanInf_con = mean(GA_cinf_anova.powspctrm);
steInf_con = std(GA_cinf_anova.powspctrm)./sqrt(length(GA_cinf_anova.powspctrm)); 
meanNInf_con = mean(GA_cninf_anova.powspctrm);
steNInf_con = std(GA_cninf_anova.powspctrm)./sqrt(length(GA_cninf_anova.powspctrm)); 

meanInf_pip = mean(GA_pinf_anova.powspctrm);
steInf_pip = std(GA_pinf_anova.powspctrm)./sqrt(length(GA_pinf_anova.powspctrm)); 
meanNInf_pip = mean(GA_pninf_anova.powspctrm);
steNInf_pip = std(GA_pninf_anova.powspctrm)./sqrt(length(GA_pninf_anova.powspctrm)); 

group_con = [meanInf_con meanNInf_con; steInf_con steNInf_con];
group_pip = [meanInf_pip meanNInf_pip; steInf_pip steNInf_pip];

figbarSInf = figure;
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
legend([b1(1) b2(1)],'Control','PIP','location','southeast')
xticks([xBar1 xBar2])
xticklabels({'Inferred correct','Incorrect','Inferred correct','Incorrect'})
ylabel('Power (dB)')
title([{'Power averaged across channels'}, {'and 0 and 8 s'}]);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
ax.TickDir = 'none';
box(ax,'off')
savefig(figbarSInf, [figpath,filesep,'fig3d_encoding_sinf_group_contrast_barchart.fig'])
