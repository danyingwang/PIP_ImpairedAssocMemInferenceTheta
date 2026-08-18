%% scalp analysis: retrieval
clearvars
close all

datapath = 'D:\Projects\PIP_Data';
resultspath = 'D:\Projects\PIP_Data\EEG_analyses\scalp_results';
figpath = 'D:\Projects\PIP_Data\EEG_analyses\summary\Figures';

pip_part = [2201 2203 2212 2214 2217 2218 2221 2222 2230];
% for 2nd cue period there is no 2002 but instead 2306
con_part = [1934 2107 2204 2210 2213 2228 2231 2303 2306];

% frequency of interest
foi      = [3 7];

test_pall = cell(2, length(pip_part));

pc = 0;
pcacc = 0;
pcinf = 0;

for p = pip_part
    
    load([datapath,filesep,'PIP\Part',num2str(p),'_FTData_testCue2.mat'])
    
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
    cfg.baseline = [1 1.5];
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
        cfg.baseline = [1 1.5];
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
        cfg.baseline = [1 1.5];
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
        test_pinf{3,pcinf} = tfr_infdb;
        test_pinf{4,pcinf} = tfr_ninfdb;

    end

    clear epoch_data

end

test_call = cell(2, length(con_part));

pc = 0;
pcacc = 0;
pcinf = 0;

for p = con_part
    
    load([datapath,filesep,'Control\Part',num2str(p),'_FTData_testCue2.mat'])
    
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
    cfg.baseline = [1 1.5];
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
        cfg.baseline = [1 1.5];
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
        cfg.baseline = [1 1.5];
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
        test_cinf{3,pcinf} = tfr_infdb;
        test_cinf{4,pcinf} = tfr_ninfdb;

    end

    clear epoch_data

end

cfg = [];
cfg.parameter = 'powspctrm';
cfg.keepindividual = 'yes';
GA_pall_raw = ft_freqgrandaverage(cfg, test_pall{1,:});   
GA_call_raw = ft_freqgrandaverage(cfg, test_call{1,:});   
GA_pall = ft_freqgrandaverage(cfg, test_pall{2,:});   
GA_call = ft_freqgrandaverage(cfg, test_call{2,:});   
GA_pas  = ft_freqgrandaverage(cfg, test_pacc{1,:});   
GA_pnas = ft_freqgrandaverage(cfg, test_pacc{2,:});   
GA_cas  = ft_freqgrandaverage(cfg, test_cacc{1,:});   
GA_cnas = ft_freqgrandaverage(cfg, test_cacc{2,:});   
GA_pas_raw = ft_freqgrandaverage(cfg, test_pacc{3,:});   
GA_pnas_raw = ft_freqgrandaverage(cfg, test_pacc{4,:});   
GA_cas_raw = ft_freqgrandaverage(cfg, test_cacc{3,:});   
GA_cnas_raw = ft_freqgrandaverage(cfg, test_cacc{4,:});   
GA_pinf = ft_freqgrandaverage(cfg, test_pinf{1,:});   
GA_pninf = ft_freqgrandaverage(cfg, test_pinf{2,:});   
GA_cinf = ft_freqgrandaverage(cfg, test_cinf{1,:});   
GA_cninf = ft_freqgrandaverage(cfg, test_cinf{2,:});   
GA_pinf_raw = ft_freqgrandaverage(cfg, test_pinf{3,:});   
GA_pninf_raw = ft_freqgrandaverage(cfg, test_pinf{4,:});   
GA_cinf_raw = ft_freqgrandaverage(cfg, test_cinf{3,:});   
GA_cninf_raw = ft_freqgrandaverage(cfg, test_cinf{4,:});   

cfg = [];
cfg.parameter = 'powspctrm';
cfg.operation = 'subtract';
GAacc_pip  = ft_math(cfg, GA_pas, GA_pnas);
GAacc_con  = ft_math(cfg, GA_cas, GA_cnas);
GAinf_pip = ft_math(cfg, GA_pinf, GA_pninf);
GAinf_con = ft_math(cfg, GA_cinf, GA_cninf);
GAacc_pip_raw = ft_math(cfg, GA_pas_raw, GA_pnas_raw);
GAacc_con_raw = ft_math(cfg, GA_cas_raw, GA_cnas_raw);
GAinf_pip_raw = ft_math(cfg, GA_pinf_raw, GA_pninf_raw);
GAinf_con_raw = ft_math(cfg, GA_cinf_raw, GA_cninf_raw);

cfg = [];
cfg.elec = tfr_asdb.elec;
cfg.rotate = 90;
lay = ft_prepare_layout(cfg);

%% stats: PIP vs Control retrieval theta
cfg = [];
cfg.latency          = [2 4];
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
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GA_call);

design = zeros(1,size(GA_call.powspctrm,1) + size(GA_pall.powspctrm,1));
design(1,1:size(GA_call.powspctrm,1)) = 1;
design(1,(size(GA_call.powspctrm,1)+1):(size(GA_call.powspctrm,1)+...
size(GA_pall.powspctrm,1))) = 2;

cfg.design           = design;
cfg.ivar             = 1;

[stat_test_diff] = ft_freqstatistics(cfg, GA_call, GA_pall);

%% use ft_topoplotTFR to plot the cluster
[~,timeidx] = find(squeeze(stat_test_diff.posclusterslabelmat)==1);
timelim     = stat_test_diff.time(unique(timeidx));
cfg=[];
cfg.layout=lay;
cfg.xlim  = [min(timelim) max(timelim)];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
cfg.highlight = 'on';
cfg.highlightsize = 10;
[cfg.highlightchannel,~] = find(squeeze(stat_test_diff.posclusterslabelmat)==1);
fig4b3 = figure; 
ft_topoplotTFR(cfg,stat_test_diff);
title('Average between 2 and 4 s')
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

savefig(fig4b3, [figpath,filesep,'fig4b_group_contrast_testCue2_topo.fig'])

%% stats: control post-stimulus vs baseline
cfg = [];
cfg.latency          = [2 4];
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

[stat_test_control] = ft_freqstatistics(cfg, GA_call, null_hyp);

design      = zeros(2,size(GA_pall.powspctrm,1)*2);
design(1,:) = repmat(1:size(GA_pall.powspctrm,1),[1 2]);
design(2,:) = [ones(1,size(GA_pall.powspctrm,1)),ones(1,size(GA_pall.powspctrm,1))+1];
cfg.design   = design;

null_hyp = rmfield(GA_pall,'powspctrm');
null_hyp.powspctrm = zeros(size(GA_pall.powspctrm));
[stat_test_pip]     = ft_freqstatistics(cfg, GA_pall, null_hyp);

%% use ft_topoplotTFR to plot the cluster for each group
cfg=[];
cfg.layout=lay;
cfg.xlim  = [2 4];
cfg.zlim  = [-0.5 11];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
cfg.highlight = 'on';
cfg.highlightsize = 10;
[cfg.highlightchannel,~] = find(squeeze(stat_test_control.posclusterslabelmat)==1);
fig4b1 = figure;
ft_topoplotTFR(cfg,stat_test_control);
title('Control: between 2 and 4 s')
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(fig4b1, [figpath,filesep,'fig4b_control_testCue2_topo.fig'])

cfg=[];
cfg.layout=lay;
cfg.xlim  = [2 4];
cfg.zlim  = [-0.5 11];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
fig4b2 = figure;
ft_topoplotTFR(cfg,stat_test_pip);
title('PIP: between 2 and 4 s')
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(fig4b2, [figpath,filesep,'fig4b_pip_testCue2_topo.fig'])

%% plot TFR for mean across all channels
fig4a = figure('Position', [10 10 1450 500]);
subplot(1,2,1)
pcolor(GA_call_raw.time, GA_call_raw.freq, squeeze(mean(mean(GA_call_raw.powspctrm,1),2)));
hold on;
xline(2,'LineWidth',2,'LineStyle','--');
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title('Control: average across all channels');
xlim([0 4])
clim([-2 2.5])
colorbar;
axis xy;
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
box(ax,'off');
c = colorbar;
c.Label.String = 'Power (dB)';
shading(ax,'interp');

subplot(1,2,2)
pcolor(GA_pall_raw.time, GA_pall_raw.freq, squeeze(mean(mean(GA_pall_raw.powspctrm,1),2)));
hold on;
xline(2,'LineWidth',2,'LineStyle','--');
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title('PIP: average across all channels');
xlim([0 4])
clim([-2 2.5])
colorbar;
axis xy;
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
box(ax,'off');
c = colorbar;
c.Label.String = 'Power (dB)';
shading(ax,'interp');

savefig(fig4a, [figpath,filesep,'fig4a_group_contrast_testCue2_tfr.fig'])

%% average across all sensors and all 2 s time window for ANOVA
cfg             = [];
cfg.latency     = [2 4];
cfg.avgovertime = 'yes';
cfg.avgoverchan = 'yes';
GA_call_anova    = ft_selectdata(cfg, GA_call);
GA_pall_anova    = ft_selectdata(cfg, GA_pall);

group_anova = array2table([GA_call_anova.powspctrm ones(size(test_call,2),1); GA_pall_anova.powspctrm ones(size(test_pall,2),1)*2], ...
    'VariableNames',{'post_stim_theta_power','group'});

writetable(group_anova, [resultspath,'\retrieval_cue2_poststim_3_7Hz_2_4s_anova.csv'],'Delimiter',',');%,'QuoteStrings',true);

% bar chart
mean_con = mean(GA_call_anova.powspctrm);
ste_con = std(GA_call_anova.powspctrm)./sqrt(length(GA_call_anova.powspctrm)); 

mean_pip = mean(GA_pall_anova.powspctrm);
ste_pip = std(GA_pall_anova.powspctrm)./sqrt(length(GA_pall_anova.powspctrm)); 

group_con = [mean_con; ste_con];
group_pip = [mean_pip; ste_pip];

figbarGroup = figure;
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
xticks([xBar1 xBar2])
xticklabels({'Control', 'PIP'})
ylabel('Power (dB)')
title([{'Post-stimulus power averaged across channels'}, {'and 2 and 4 s'}]);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
ax.TickDir = 'none';
box(ax,'off')
savefig(figbarGroup, [figpath,filesep,'fig5_testCue2_poststim_group_contrast_barchart.fig'])

%% stats: PIP vs Control inf
cfg = [];
cfg.latency          = [2 4];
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
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GAinf_con);

design = zeros(1,size(GAinf_con.powspctrm,1) + size(GAinf_pip.powspctrm,1));
design(1,1:size(GAinf_con.powspctrm,1)) = 1;
design(1,(size(GAinf_con.powspctrm,1)+1):(size(GAinf_con.powspctrm,1)+...
size(GAinf_pip.powspctrm,1))) = 2;

cfg.design           = design;
cfg.ivar             = 1;

[stat_inf_diff] = ft_freqstatistics(cfg, GAinf_con, GAinf_pip);

%% use ft_topoplotTFR to plot the cluster
cfg=[];
cfg.layout=lay;
cfg.xlim  = [2 4];
cfg.zlim  = [-1 5];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
cfg.highlight = 'on';
cfg.highlightsize = 10;
[cfg.highlightchannel,~] = find(squeeze(stat_inf_diff.posclusterslabelmat)==1);
fig4d1 = figure; 
ft_topoplotTFR(cfg,stat_inf_diff);
title('Average between 2 and 4 s')
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(fig4d1, [figpath,filesep,'fig4d_group_contrast_inf_testCue2_topo.fig'])

%% Control inference: stats 
cfg = [];
cfg.latency          = [2 4];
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
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GA_cinf);

design      = zeros(2,size(GA_cinf.powspctrm,1)*2);
design(1,:) = repmat(1:size(GA_cinf.powspctrm,1),[1 2]);
design(2,:) = [ones(1,size(GA_cinf.powspctrm,1)),ones(1,size(GA_cinf.powspctrm,1))+1];
cfg.design   = design;
cfg.uvar     = 1;
cfg.ivar     = 2;

[stat_sinf_con] = ft_freqstatistics(cfg, GA_cinf, GA_cninf);

%% PIP inference: stats 
cfg = [];
cfg.latency          = [2 4];
% cfg.avgovertime     = 'yes';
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

%% use ft_topoplotTFR to plot the cluster for each group
cfg=[];
cfg.layout=lay;
cfg.xlim  = [2 4];
cfg.zlim  = [-1 5];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
cfg.highlight = 'on';
cfg.highlightsize = 10;
[cfg.highlightchannel,~] = find(squeeze(stat_sinf_con.posclusterslabelmat)==1);
figconinf = figure;
ft_topoplotTFR(cfg,stat_sinf_con);
title('Control: between 2 and 4 s')
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(figconinf, [figpath,filesep,'fig_control_inf_testCue2_2_4s_topo.fig'])

cfg=[];
cfg.layout=lay;
cfg.xlim  = [2 4];
cfg.zlim  = [-1 5];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
figpipinf = figure;
ft_topoplotTFR(cfg,stat_sinf_pip);
title('PIP: between 2 and 4 s')
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(figpipinf, [figpath,filesep,'fig_pip_inf_testCue2_2_4s_topo.fig'])

%% plot TFR for mean across all channels
fig4d2 = figure('Position', [10 10 2100 500]);
subplot(1,3,1)
pcolor(GAinf_con_raw.time, GAinf_con_raw.freq, squeeze(mean(mean(GAinf_con_raw.powspctrm,1),2)-mean(mean(GAinf_pip_raw.powspctrm,1),2)));
hold on;
xline(0,'LineWidth',2,'LineStyle','--');
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title([{'Control v PIP Inference effect:'}, {'average across all channels'}]);
xlim([-1 4])
clim([-3 4])
colorbar;
axis xy;
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
box(ax,'off');
c = colorbar;
c.Label.String = 'Power (dB)';
shading(ax,'interp');

subplot(1,3,2)
pcolor(GAinf_con_raw.time, GAinf_con_raw.freq, squeeze(mean(mean(GAinf_con_raw.powspctrm,1),2)));
hold on;
xline(0,'LineWidth',2,'LineStyle','--');
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title([{'Control Inference effect:'}, {'average across all channels'}]);
xlim([-1 4])
clim([-3 4])
colorbar;
axis xy;
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
box(ax,'off');
c = colorbar;
c.Label.String = 'Power (dB)';
shading(ax,'interp');

subplot(1,3,3)
pcolor(GAinf_pip_raw.time, GAinf_pip_raw.freq, squeeze(mean(mean(GAinf_pip_raw.powspctrm,1),2)));
hold on;
xline(0,'LineWidth',2,'LineStyle','--');
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title([{'PIP Inference effect:'}, {'average across all channels'}]);
xlim([-1 4])
clim([-3 4])
colorbar;
axis xy;
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
box(ax,'off');
c = colorbar;
c.Label.String = 'Power (dB)';
shading(ax,'interp');

savefig(fig4d2, [figpath,filesep,'fig4d_group_contrast_inf_testCue2_tfr.fig'])

%% bar chart to illustrate the interaction between groups and inference
cfg             = [];
cfg.latency     = [2 4];
cfg.avgovertime = 'yes';
cfg.channel     = find(squeeze(stat_inf_diff.posclusterslabelmat)==1);
cfg.avgoverchan = 'yes';
GA_cinf_sigclus = ft_selectdata(cfg, GA_cinf);
GA_cninf_sigclus = ft_selectdata(cfg, GA_cninf);
GA_pinf_sigclus = ft_selectdata(cfg, GA_pinf);
GA_pninf_sigclus = ft_selectdata(cfg, GA_pninf);

inf_con  = GA_cinf_sigclus.powspctrm;
ninf_con = GA_cninf_sigclus.powspctrm;
inf_pip  = GA_pinf_sigclus.powspctrm;
ninf_pip = GA_pninf_sigclus.powspctrm;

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

figbarSigClus = figure;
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
legend([b1(1) b2(1)],'Control','PIP')
xticks([xBar1 xBar2])
xticklabels({'Inf.','Dir.','Inf.','Dir.'})
ylabel('Power (dB)')
title([{'Power averaged across channels'}, {'within the cluster'}]);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
ax.TickDir = 'none';
box(ax,'off')

savefig(figbarSigClus, [figpath,filesep,'fig_test_cue2_inf_group_contrast_barchart_SigClus.fig'])

%% average across all sensors and all 2 s time window for 2x2 ANOVA: inference
cfg             = [];
cfg.latency     = [2 4];
cfg.avgovertime = 'yes';
cfg.avgoverchan = 'yes';
GA_cinf_anova   = ft_selectdata(cfg, GA_cinf);
GA_cninf_anova  = ft_selectdata(cfg, GA_cninf);
GA_pinf_anova   = ft_selectdata(cfg, GA_pinf);
GA_pninf_anova  = ft_selectdata(cfg, GA_pninf);

inf_anova = array2table([GA_cinf_anova.powspctrm GA_cninf_anova.powspctrm ones(size(test_cinf,2),1); GA_pinf_anova.powspctrm GA_pninf_anova.powspctrm ones(size(test_pinf,2),1)*2], ...
    'VariableNames',{'theta_power_inf','theta_power_not_inf','group'});

writetable(inf_anova, [resultspath,'\retrieval_testCue2_inf_3_7Hz_2_4s_anova.csv'],'Delimiter',',');%,'QuoteStrings',true);

inf_con  = GA_cinf_anova.powspctrm;
ninf_con = GA_cninf_anova.powspctrm;
inf_pip  = GA_pinf_anova.powspctrm;
ninf_pip = GA_pninf_anova.powspctrm;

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

figbarInf = figure;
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
legend([b1(1) b2(1)],'Control','PIP')
xticks([xBar1 xBar2])
xticklabels({'Inf.','Dir.','Inf.','Dir.'})
ylabel('Power (dB)')
title([{'Power averaged across channels'}, {'and 2 and 4 s'}]);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
ax.TickDir = 'none';
box(ax,'off')

savefig(figbarInf, [figpath,filesep,'fig5_test_cue2_inf_group_contrast_barchart.fig'])

%% stats: PIP vs Control accuracy
cfg = [];
cfg.latency          = [2 4];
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
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GAacc_con);

design = zeros(1,size(GAacc_con.powspctrm,1) + size(GAacc_pip.powspctrm,1));
design(1,1:size(GAacc_con.powspctrm,1)) = 1;
design(1,(size(GAacc_con.powspctrm,1)+1):(size(GAacc_con.powspctrm,1)+...
size(GAacc_pip.powspctrm,1))) = 2;

cfg.design           = design;
cfg.ivar             = 1;

[stat_acc_diff] = ft_freqstatistics(cfg, GAacc_con, GAacc_pip);

%% Control associative accuracy: stats 
cfg = [];
cfg.latency          = [2 4];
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
cfg.design   = design;
cfg.uvar     = 1;
cfg.ivar     = 2;

[stat_acc_con] = ft_freqstatistics(cfg, GA_cas, GA_cnas);

%% PIP subsequent inference: stats 
cfg = [];
cfg.latency          = [2 4];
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

[stat_acc_pip] = ft_freqstatistics(cfg, GA_pas, GA_pnas);

%% use ft_topoplotTFR to plot the cluster for each group
cfg=[];
cfg.layout=lay;
cfg.xlim  = [2 4];
cfg.zlim  = [-1.5 5];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
cfg.highlight = 'on';
cfg.highlightsize = 10;
[cfg.highlightchannel,~] = find(squeeze(stat_acc_diff.posclusterslabelmat)==1);
figdiff_acc=figure;
ft_topoplotTFR(cfg,stat_acc_diff);
title('Control v PIP: between 2 and 4 s')
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(figdiff_acc, [figpath,filesep,'fig_group_contrast_acc_testCue2_2_4s_topo.fig'])

cfg=[];
cfg.layout=lay;
cfg.xlim  = [2 4];
cfg.zlim  = [-1.5 5];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
cfg.highlight = 'on';
cfg.highlightsize = 10;
[cfg.highlightchannel,~] = find(squeeze(stat_acc_con.posclusterslabelmat)==1);
figcon_acc=figure;
ft_topoplotTFR(cfg,stat_acc_con);
title('Control: between 2 and 4 s')
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(figcon_acc, [figpath,filesep,'fig_group_control_acc_testCue2_2_4s_topo.fig'])

cfg=[];
cfg.layout=lay;
cfg.xlim  = [2 4];
cfg.zlim  = [-1.5 5];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
figpip_acc=figure;
ft_topoplotTFR(cfg,stat_acc_pip);
title('PIP: between 2 and 4 s')
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(figpip_acc, [figpath,filesep,'fig_group_pip_acc_testCue2_2_4s_topo.fig'])

%% plot TFR for mean across all channels
figtfracc = figure('Position', [10 10 1450 500]);
subplot(1,2,1)
pcolor(GAacc_con_raw.time, GAacc_con_raw.freq, squeeze(mean(mean(GAacc_con_raw.powspctrm,1),2)));
hold on;
xline(0,'LineWidth',2,'LineStyle','--');
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title([{'Control correct v incorrect:'}, {'average across all channels'}]);
xlim([-1 4])
clim([-1 2.5])
colorbar;
axis xy;
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
box(ax,'off');
c = colorbar;
c.Label.String = 'Power (dB)';
shading(ax,'interp');

subplot(1,2,2)
pcolor(GAacc_pip_raw.time, GAacc_pip_raw.freq, squeeze(mean(mean(GAacc_pip_raw.powspctrm,1),2)));
hold on;
xline(0,'LineWidth',2,'LineStyle','--');
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title([{'PIP correct v incorrect:'}, {'average across all channels'}]);
xlim([-1 4])
clim([-1 2.5])
colorbar;
axis xy;
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
box(ax,'off');
c = colorbar;
c.Label.String = 'Power (dB)';
shading(ax,'interp');
savefig(figtfracc, [figpath,filesep,'fig_acc_testCue2_2_4s_tfr.fig'])

%% average across all sensors and all 2 s time window for 2x2 ANOVA: associative memory
cfg             = [];
cfg.latency     = [2 4];
cfg.avgovertime = 'yes';
% cfg.channel     = find(stat_acc_diff.posclusterslabelmat);
cfg.avgoverchan = 'yes';
GA_cas_anova = ft_selectdata(cfg, GA_cas);
GA_cnas_anova = ft_selectdata(cfg, GA_cnas);
GA_pas_anova = ft_selectdata(cfg, GA_pas);
GA_pnas_anova = ft_selectdata(cfg, GA_pnas);

assoc_anova = array2table([GA_cas_anova.powspctrm GA_cnas_anova.powspctrm ones(size(test_cacc,2),1); GA_pas_anova.powspctrm GA_pnas_anova.powspctrm ones(size(test_pacc,2),1)*2], ...
    'VariableNames',{'theta_power_correct','theta_power_incorrect','group'});

writetable(assoc_anova, [resultspath,'\retrieval_testCue2_acc_3_7Hz_2_4s_anova.csv'],'Delimiter',',');%,'QuoteStrings',true);

as_con  = GA_cas_anova.powspctrm;
nas_con = GA_cnas_anova.powspctrm;
as_pip  = GA_pas_anova.powspctrm;
nas_pip = GA_pnas_anova.powspctrm;

meanas_con = mean(as_con);
steas_con = std(as_con)./sqrt(length(as_con)); 
meannas_con = mean(nas_con);
stenas_con = std(nas_con)./sqrt(length(nas_con)); 

meanas_pip = mean(as_pip);
steas_pip = std(as_pip)./sqrt(length(as_pip)); 
meannas_pip = mean(nas_pip);
stenas_pip = std(nas_pip)./sqrt(length(nas_pip)); 

group_con = [meanas_con meannas_con; steas_con stenas_con];
group_pip = [meanas_pip meannas_pip; steas_pip stenas_pip];

figbarAssoc = figure;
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
legend([b1(1) b2(1)],'Control','PIP')
xticks([xBar1 xBar2])
xticklabels({'Cor.','Incor.','Cor.','Incor.'})
ylabel('Power (dB)')
title([{'Power averaged across channels'}, {'and 2 and 4 s'}]);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
ax.TickDir = 'none';
box(ax,'off')

savefig(figbarAssoc, [figpath,filesep,'fig5_test_cue2_assoc_group_contrast_barchart.fig'])

%% topoplot for all groups
% concatenate
test_acc_all = [test_cacc(1:2,:) test_pacc(1:2,:)];

cfg = [];
cfg.parameter = 'powspctrm';
cfg.keepindividual = 'yes';
GA_asall = ft_freqgrandaverage(cfg, test_acc_all{1,:});   
GA_nasall = ft_freqgrandaverage(cfg, test_acc_all{2,:}); 

cfg = [];
cfg.latency          = [2 4];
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
design(2,:) = [ones(1,size(GA_asall.powspctrm,1)),ones(1,size(GA_asall.powspctrm,1))+1];
cfg.design   = design;
cfg.uvar     = 1;
cfg.ivar     = 2;

[stat_acc_all] = ft_freqstatistics(cfg, GA_asall, GA_nasall);

% average across 2 s
cfg=[];
cfg.layout=lay;
cfg.xlim  = [2 4];
cfg.zlim  = [-1 4];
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

savefig(figtestacc_all, [figpath,filesep,'fig_test_cue2_2_4s_accuracy_allgroups_topo.fig'])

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
title([{'Correct vs incorrect: all participants'}, {'average across all channels'}]);
xlim([-1 4])
% clim([-1 0.5])
colorbar;
axis xy;
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
box(ax,'off');
c = colorbar;
c.Label.String = 'Power (dB)';
shading(ax,'interp');
savefig(figtestacc_all, [figpath,filesep,'fig_test_cue2_2_4s_accuracy_allgroups_TFR.fig'])
