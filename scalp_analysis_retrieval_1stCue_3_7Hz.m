%% scalp analysis: retrieval
clearvars
close all

datapath = 'D:\Projects\PIP_Data';
resultspath = 'D:\Projects\PIP_Data\EEG_analyses\scalp_results';
figpath = 'D:\Projects\PIP_Data\EEG_analyses\summary\Figures';

pip_part = [2201 2203 2212 2214 2217 2218 2221 2222 2230];
con_part = [1934 2002 2107 2204 2210 2213 2228 2231 2303];

% frequency of interest
foi      = [3 7];

test_pall = cell(2, length(pip_part));

pc = 0;
pcacc = 0;
pcinf = 0;

for p = pip_part
    
    load([datapath,filesep,'PIP\Part',num2str(p),'_FTData_test.mat'])
    
    pc = pc + 1;

    cfg=[];
    cfg.method='wavelet';
    cfg.output='pow';
    cfg.toi=-2:0.05:5;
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

    test_pall{1,pc} = tfr_db;
    test_pall{2,pc} = tfr_mean;
 
    cfg = [];
    cfg.trials = find(epoch_data.assCor==1);
    assCor_data     = ft_selectdata(cfg, epoch_data);
    
    cfg = [];
    cfg.trials = find(epoch_data.assCor==0);
    assInCor_data     = ft_selectdata(cfg, epoch_data);
    
    if ~isempty(assCor_data.assCor) && ~isempty(assInCor_data.assCor)
        pcacc = pcacc + 1;
    
        cfg=[];
        cfg.method='wavelet';
        cfg.output='pow';
        cfg.toi=-2:0.05:5;
        cfg.foi=1:0.5:30;
        cfg.width=5;
        cfg.pad='nextpow2';
        tfr_as=ft_freqanalysis(cfg,assCor_data);
        tfr_nas = ft_freqanalysis(cfg,assInCor_data);
        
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

        test_pacc{1,pcacc} = tfr_asmean;
        test_pacc{2,pcacc} = tfr_nasmean;

        test_pacc{3,pcacc} = tfr_asdb;
        test_pacc{4,pcacc} = tfr_nasdb;

    end
    
    cfg = [];
    cfg.trials = find(epoch_data.infTrl==1 & epoch_data.assCor==1);
    subInf_data     = ft_selectdata(cfg, epoch_data);
    
    cfg = [];
    cfg.trials = find(epoch_data.infTrl==0 & epoch_data.assCor==1);
    subNInf_data     = ft_selectdata(cfg, epoch_data);
    
    if ~isempty(subInf_data.infTrl) && ~isempty(subNInf_data.infTrl)
        pcinf = pcinf + 1;
    
        cfg=[];
        cfg.method='wavelet';
        cfg.output='pow';
        cfg.toi=-2:0.05:5;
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

        test_pinf{1,pcinf} = tfr_infmean;
        test_pinf{2,pcinf} = tfr_ninfmean;

    end

    clear epoch_data

end

test_call = cell(2, length(con_part));

pc = 0;
pcacc = 0;
pcinf = 0;

for p = con_part
    
    load([datapath,filesep,'Control\Part',num2str(p),'_FTData_test.mat'])
    
    pc = pc + 1;

    cfg=[];
    cfg.method='wavelet';
    cfg.output='pow';
    cfg.toi=-2:0.05:5;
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

    test_call{1,pc} = tfr_db;
    test_call{2,pc} = tfr_mean;
 
    cfg = [];
    cfg.trials = find(epoch_data.assCor==1);
    assCor_data     = ft_selectdata(cfg, epoch_data);
    
    cfg = [];
    cfg.trials = find(epoch_data.assCor==0);
    assInCor_data     = ft_selectdata(cfg, epoch_data);
    
    if ~isempty(assCor_data.assCor) && ~isempty(assInCor_data.assCor)
        pcacc = pcacc + 1;
    
        cfg=[];
        cfg.method='wavelet';
        cfg.output='pow';
        cfg.toi=-2:0.05:5;
        cfg.foi=1:0.5:30;
        cfg.width=5;
        cfg.pad='nextpow2';
        tfr_as=ft_freqanalysis(cfg,assCor_data);
        tfr_nas = ft_freqanalysis(cfg,assInCor_data);
        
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

        test_cacc{1,pcacc} = tfr_asmean;
        test_cacc{2,pcacc} = tfr_nasmean;

        test_cacc{3,pcacc} = tfr_asdb;
        test_cacc{4,pcacc} = tfr_nasdb;

    end
    
    cfg = [];
    cfg.trials = find(epoch_data.infTrl==1 & epoch_data.assCor==1);
    subInf_data     = ft_selectdata(cfg, epoch_data);
    
    cfg = [];
    cfg.trials = find(epoch_data.infTrl==0 & epoch_data.assCor==1);
    subNInf_data     = ft_selectdata(cfg, epoch_data);
    
    if ~isempty(subInf_data.infTrl) && ~isempty(subNInf_data.infTrl)
        pcinf = pcinf + 1;
    
        cfg=[];
        cfg.method='wavelet';
        cfg.output='pow';
        cfg.toi=-2:0.05:5;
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

        test_cinf{1,pcinf} = tfr_infmean;
        test_cinf{2,pcinf} = tfr_ninfmean;

    end

    clear epoch_data

end

cfg = [];
cfg.parameter = 'powspctrm';
cfg.keepindividual = 'yes';
GA_pall = ft_freqgrandaverage(cfg, test_pall{2,:});   
GA_call = ft_freqgrandaverage(cfg, test_call{2,:});   
GA_pas  = ft_freqgrandaverage(cfg, test_pacc{1,:});   
GA_pnas = ft_freqgrandaverage(cfg, test_pacc{2,:});   
GA_cas  = ft_freqgrandaverage(cfg, test_cacc{1,:});   
GA_cnas = ft_freqgrandaverage(cfg, test_cacc{2,:});   
GA_pinf = ft_freqgrandaverage(cfg, test_pinf{1,:});   
GA_pninf = ft_freqgrandaverage(cfg, test_pinf{2,:});   
GA_cinf = ft_freqgrandaverage(cfg, test_cinf{1,:});   
GA_cninf = ft_freqgrandaverage(cfg, test_cinf{2,:});   

cfg = [];
cfg.parameter = 'powspctrm';
cfg.operation = 'subtract';
GAacc_pip  = ft_math(cfg, GA_pas, GA_pnas);
GAacc_con  = ft_math(cfg, GA_cas, GA_cnas);
GAinf_pip = ft_math(cfg, GA_pinf, GA_pninf);
GAinf_con = ft_math(cfg, GA_cinf, GA_cninf);

cfg = [];
cfg.elec = tfr_asdb.elec;
cfg.rotate = 90;
lay = ft_prepare_layout(cfg);



%% stats: across group post-stimulus vs baseline
% concatenate
test_all = [test_call(2,:) test_pall(2,:)];

cfg = [];
cfg.parameter = 'powspctrm';
cfg.keepindividual = 'yes';
GA_test = ft_freqgrandaverage(cfg, test_all{:});   

cfg = [];
cfg.latency          = [0 2];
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
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GA_test);

design      = zeros(2,size(GA_test.powspctrm,1)*2);
design(1,:) = repmat(1:size(GA_test.powspctrm,1),[1 2]);
design(2,:) = [ones(1,size(GA_test.powspctrm,1)),ones(1,size(GA_test.powspctrm,1))+1];
cfg.design   = design;
cfg.uvar     = 1;
cfg.ivar     = 2;

null_hyp = rmfield(GA_test,'powspctrm');
null_hyp.powspctrm = zeros(size(GA_test.powspctrm));

[stat_test] = ft_freqstatistics(cfg, GA_test, null_hyp);

%% average across all sensors and all 2 s time window for ANOVA
cfg             = [];
cfg.latency     = [0 2];
cfg.avgovertime = 'yes';
cfg.avgoverchan = 'yes';
GA_call_anova    = ft_selectdata(cfg, GA_call);
GA_pall_anova    = ft_selectdata(cfg, GA_pall);

group_anova = array2table([GA_call_anova.powspctrm ones(size(test_call,2),1); GA_pall_anova.powspctrm ones(size(test_pall,2),1)*2], ...
    'VariableNames',{'post_stim_theta_power','group'});

writetable(group_anova,[resultspath,'\retrieval_cue1_poststim_',num2str(foi(1)),'_',num2str(foi(2)),...
    'Hz_',num2str(cfg.latency(1)),'_',num2str(cfg.latency(2)),'s_anova.csv'],'Delimiter',',');

%% plot TFR for mean across all channels
% concatenate
test_TFRall = [test_call(1,:) test_pall(1,:)];

cfg = [];
cfg.parameter = 'powspctrm';
cfg.keepindividual = 'yes';
GA_TFRtest = ft_freqgrandaverage(cfg, test_TFRall{:});   

cfg             = [];
cfg.avgoverchan = 'yes';
GA_test_allch    = ft_selectdata(cfg, GA_TFRtest);

figtestcue1 = figure;
pcolor(GA_test_allch.time, GA_test_allch.freq, squeeze(mean(GA_test_allch.powspctrm,1)));
hold on;
xline(0,'LineWidth',2,'LineStyle','--');
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title([{'Retrieval: all groups'}, {'average across all channels'}]);
xlim([-1 4])
clim([-1 1])
colorbar;
axis xy;
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
box(ax,'off');
c = colorbar;
c.Label.String = 'Power (dB)';
shading(ax,'interp');

savefig(figtestcue1, [figpath,filesep,'fig_test_cue1_all_groups_TFR.fig'])

%% stats: Control post-stimulus vs baseline
cfg = [];
cfg.latency          = [0 2];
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
cfg.design   = design;
cfg.uvar     = 1;
cfg.ivar     = 2;

null_hyp = rmfield(GA_call,'powspctrm');
null_hyp.powspctrm = zeros(size(GA_call.powspctrm));

[stat_test_con] = ft_freqstatistics(cfg, GA_call, null_hyp);

%% stats: PIP post-stimulus vs baseline
cfg = [];
cfg.latency          = [0 2];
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

[stat_test_pip] = ft_freqstatistics(cfg, GA_pall, null_hyp);

%% average across all sensors and all 2 s time window for 2x2 ANOVA: inference
cfg             = [];
cfg.latency     = [0 2];
cfg.avgovertime = 'yes';
cfg.avgoverchan = 'yes';
GA_cinf_anova   = ft_selectdata(cfg, GA_cinf);
GA_cninf_anova  = ft_selectdata(cfg, GA_cninf);
GA_pinf_anova   = ft_selectdata(cfg, GA_pinf);
GA_pninf_anova  = ft_selectdata(cfg, GA_pninf);

inf_anova = array2table([GA_cinf_anova.powspctrm GA_cninf_anova.powspctrm ones(size(test_cinf,2),1); GA_pinf_anova.powspctrm GA_pninf_anova.powspctrm ones(size(test_pinf,2),1)*2], ...
    'VariableNames',{'theta_power_inf','theta_power_not_inf','group'});

writetable(inf_anova,[resultspath,'\retrieval_testCue1_inf_',num2str(foi(1)),'_',num2str(foi(2)),...
    'Hz_',num2str(cfg.latency(1)),'_',num2str(cfg.latency(2)),'s_anova.csv'],'Delimiter',',');

%% average across all sensors and all 2 s time window for 2x2 ANOVA: associative memory
cfg             = [];
cfg.latency     = [0 2];
cfg.avgovertime = 'yes';
cfg.avgoverchan = 'yes';
GA_cas_anova = ft_selectdata(cfg, GA_cas);
GA_cnas_anova = ft_selectdata(cfg, GA_cnas);
GA_pas_anova = ft_selectdata(cfg, GA_pas);
GA_pnas_anova = ft_selectdata(cfg, GA_pnas);

assoc_anova = array2table([GA_cas_anova.powspctrm GA_cnas_anova.powspctrm ones(size(test_cacc,2),1); GA_pas_anova.powspctrm GA_pnas_anova.powspctrm ones(size(test_pacc,2),1)*2], ...
    'VariableNames',{'theta_power_correct','theta_power_incorrect','group'});

writetable(assoc_anova,[resultspath,'\retrieval_testCue1_acc_',num2str(foi(1)),'_',num2str(foi(2)),...
    'Hz_',num2str(cfg.latency(1)),'_',num2str(cfg.latency(2)),'s_anova.csv'],'Delimiter',',');

%% topoplot for all groups accuracy
% concatenate
test_all = [test_cacc(1:2,:) test_pacc(1:2,:)];

cfg = [];
cfg.parameter = 'powspctrm';
cfg.keepindividual = 'yes';
GA_asall = ft_freqgrandaverage(cfg, test_all{1,:});   
GA_nasall = ft_freqgrandaverage(cfg, test_all{2,:});   

cfg = [];
cfg.latency          = [0 2];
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
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GA_asall);

design      = zeros(2,size(GA_asall.powspctrm,1)*2);
design(1,:) = repmat(1:size(GA_asall.powspctrm,1),[1 2]);
design(2,:) = [ones(1,size(GA_asall.powspctrm,1)),ones(1,size(GA_nasall.powspctrm,1))+1];
cfg.design   = design;
cfg.uvar     = 1;
cfg.ivar     = 2;

[stat_acc_all] = ft_freqstatistics(cfg, GA_asall, GA_nasall);

% average across 2 s
cfg=[];
cfg.layout=lay;
cfg.xlim  = [0 2];
cfg.zlim  = [0 5];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
cfg.highlight = 'on';
cfg.highlightsize = 10;
[cfg.highlightchannel,~] = find(squeeze(stat_acc_all.posclusterslabelmat)==1);
figtestacc_all = figure; 
ft_topoplotTFR(cfg,stat_acc_all);
title('All Participants: correct vs incorrect')
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(figtestacc_all, [figpath,filesep,'fig_test_cue1_correct_vs_incorrect_allgroups_topo.fig'])

%% plot TFR for mean across all channels
% concatenate
test_all_tfr = [test_cacc(3:4,:) test_pacc(3:4,:)];

cfg = [];
cfg.parameter = 'powspctrm';
cfg.keepindividual = 'yes';
GA_asall = ft_freqgrandaverage(cfg, test_all_tfr{1,:});   
GA_nasall = ft_freqgrandaverage(cfg, test_all_tfr{2,:});   

cfg             = [];
cfg.avgoverchan = 'yes';
GA_asall_allch = ft_selectdata(cfg, GA_asall);   
GA_nasall_allch = ft_selectdata(cfg, GA_nasall);   

figtestacc_all = figure;
pcolor(GA_asall_allch.time, GA_asall_allch.freq, squeeze(mean(GA_asall_allch.powspctrm,1)-mean(GA_nasall_allch.powspctrm,1)));
hold on;
xline(0,'LineWidth',2,'LineStyle','--');
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title([{'Correct v incorrect: all participants'}, {'average across all channels'}]);
xlim([-1 4])
clim([-1 2])
colorbar;
axis xy;
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
box(ax,'off');
c = colorbar;
c.Label.String = 'Power (dB)';
shading(ax,'interp');
savefig(figtestacc_all, [figpath,filesep,'fig_test_cue1_correct_v_incorrect_allgroups_TFR.fig'])
