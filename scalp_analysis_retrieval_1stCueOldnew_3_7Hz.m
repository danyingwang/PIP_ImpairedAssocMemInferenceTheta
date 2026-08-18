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

test_pall = cell(4, length(pip_part));

pc = 0;

for p = pip_part
    
    load([datapath,filesep,'PIP\Part',num2str(p),'_FTData_test.mat'])
    
    pc = pc + 1;

    cfg = [];
    cfg.trials = find(epoch_data.oldNew==0 & epoch_data.recCor == 1);
    hits_data     = ft_selectdata(cfg, epoch_data);
    
    cfg = [];
    cfg.trials = find(epoch_data.oldNew==1 & epoch_data.recCor == 1);
    CRs_data     = ft_selectdata(cfg, epoch_data);
    
    if ~isempty(hits_data.oldNew) && ~isempty(CRs_data.oldNew)
        
        cfg=[];
        cfg.method='wavelet';
        cfg.output='pow';
        cfg.toi=-2:0.05:5;
        cfg.foi=1:0.5:30;
        cfg.width=5;
        cfg.pad='nextpow2';
        tfr_hits=ft_freqanalysis(cfg,hits_data);
        tfr_CRs = ft_freqanalysis(cfg,CRs_data);
        
        % baseline correct the TFR data
        cfg = [];
        cfg.baseline = [-1 -0.5];
        cfg.baselinetype = 'db';
        cfg.parameter = 'powspctrm';
        tfr_hitsdb = ft_freqbaseline(cfg, tfr_hits);
        tfr_CRsdb = ft_freqbaseline(cfg, tfr_CRs);
        
        cfg             = [];
        cfg.nanmean     = 'yes';
        cfg.frequency   = foi;
        cfg.avgoverfreq = 'yes';
        tfr_hitsmean    = ft_selectdata(cfg, tfr_hitsdb);
        tfr_CRsmean     = ft_selectdata(cfg, tfr_CRsdb);

        test_pall{1,pc} = tfr_hitsmean;
        test_pall{2,pc} = tfr_CRsmean;
 
        test_pall{3,pc} = tfr_hitsdb;
        test_pall{4,pc} = tfr_CRsdb;
 
    end
    
    clear epoch_data

end

test_call = cell(4, length(con_part));

pc = 0;

for p = con_part
    
    load([datapath,filesep,'Control\Part',num2str(p),'_FTData_test.mat'])
    
    pc = pc + 1;

    cfg = [];
    cfg.trials = find(epoch_data.oldNew==0 & epoch_data.recCor == 1);
    hits_data     = ft_selectdata(cfg, epoch_data);
    
    cfg = [];
    cfg.trials = find(epoch_data.oldNew==1 & epoch_data.recCor == 1);
    CRs_data     = ft_selectdata(cfg, epoch_data);
    
    if ~isempty(hits_data.oldNew) && ~isempty(CRs_data.oldNew)
        
        cfg=[];
        cfg.method='wavelet';
        cfg.output='pow';
        cfg.toi=-2:0.05:5;
        cfg.foi=1:0.5:30;
        cfg.width=5;
        cfg.pad='nextpow2';
        tfr_hits=ft_freqanalysis(cfg,hits_data);
        tfr_CRs = ft_freqanalysis(cfg,CRs_data);
        
        % baseline correct the TFR data
        cfg = [];
        cfg.baseline = [-1 -0.5];
        cfg.baselinetype = 'db';
        cfg.parameter = 'powspctrm';
        tfr_hitsdb = ft_freqbaseline(cfg, tfr_hits);
        tfr_CRsdb = ft_freqbaseline(cfg, tfr_CRs);
        
        cfg             = [];
        cfg.nanmean     = 'yes';
        cfg.frequency   = foi;
        cfg.avgoverfreq = 'yes';
        tfr_hitsmean    = ft_selectdata(cfg, tfr_hitsdb);
        tfr_CRsmean     = ft_selectdata(cfg, tfr_CRsdb);

        test_call{1,pc} = tfr_hitsmean;
        test_call{2,pc} = tfr_CRsmean;
 
        test_call{3,pc} = tfr_hitsdb;
        test_call{4,pc} = tfr_CRsdb;
 
    end
    
    clear epoch_data

end

cfg = [];
cfg.parameter = 'powspctrm';
cfg.keepindividual = 'yes';
GA_phits = ft_freqgrandaverage(cfg, test_pall{1,:});   
GA_pCRs  = ft_freqgrandaverage(cfg, test_pall{2,:});   
GA_chits = ft_freqgrandaverage(cfg, test_call{1,:});   
GA_cCRs  = ft_freqgrandaverage(cfg, test_call{2,:});   
GA_rphits = ft_freqgrandaverage(cfg, test_pall{3,:});   
GA_rpCRs  = ft_freqgrandaverage(cfg, test_pall{4,:});   
GA_rchits = ft_freqgrandaverage(cfg, test_call{3,:});   
GA_rcCRs  = ft_freqgrandaverage(cfg, test_call{4,:});   

cfg = [];
cfg.parameter = 'powspctrm';
cfg.operation = 'subtract';
GAacc_pip  = ft_math(cfg, GA_phits, GA_pCRs);
GAacc_con  = ft_math(cfg, GA_chits, GA_cCRs);
GAacc_rpip  = ft_math(cfg, GA_rphits, GA_rpCRs);
GAacc_rcon  = ft_math(cfg, GA_rchits, GA_rcCRs);

cfg = [];
cfg.elec = tfr_hitsdb.elec;
cfg.rotate = 90;
lay = ft_prepare_layout(cfg);


%% stats: PIP vs Control accuracy
cfg = [];
cfg.latency          = [0 2];
cfg.avgovertime     = 'yes';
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

%% topoplot the significant time window
cfg             = [];
cfg.latency     = [0 2];
cfg.avgovertime = 'yes';
GA_cacc_mtime   = ft_selectdata(cfg, GAacc_con);
GA_pacc_mtime   = ft_selectdata(cfg, GAacc_pip);

% average across 2 s
cfg=[];
cfg.layout=lay;
cfg.xlim  = [0 2];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
figoldnewdiff = figure; ft_topoplotTFR(cfg,stat_acc_diff);
title('0 to 2 s')
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

savefig(figoldnewdiff, [figpath,filesep,'fig_test_cue1_oldnew_group_contrast_topo.fig'])

%% stats: control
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
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GA_chits);

design      = zeros(2,size(GA_chits.powspctrm,1)*2);
design(1,:) = repmat(1:size(GA_chits.powspctrm,1),[1 2]);
design(2,:) = [ones(1,size(GA_chits.powspctrm,1)),ones(1,size(GA_chits.powspctrm,1))+1];
cfg.design   = design;
cfg.uvar     = 1;
cfg.ivar     = 2;

[stat_acc_con] = ft_freqstatistics(cfg, GA_chits, GA_cCRs);

%% stats: pip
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
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GA_phits);

design      = zeros(2,size(GA_phits.powspctrm,1)*2);
design(1,:) = repmat(1:size(GA_phits.powspctrm,1),[1 2]);
design(2,:) = [ones(1,size(GA_phits.powspctrm,1)),ones(1,size(GA_phits.powspctrm,1))+1];
cfg.design   = design;
cfg.uvar     = 1;
cfg.ivar     = 2;

[stat_acc_pip] = ft_freqstatistics(cfg, GA_phits, GA_pCRs);

%% test the main effect of old-new
% concatenate
test_all = [test_call(1:2,:) test_pall(1:2,:)];

cfg = [];
cfg.parameter = 'powspctrm';
cfg.keepindividual = 'yes';
GA_oldall = ft_freqgrandaverage(cfg, test_all{1,:});   
GA_newall = ft_freqgrandaverage(cfg, test_all{2,:});   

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
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb,GA_oldall);

design      = zeros(2,size(GA_oldall.powspctrm,1)*2);
design(1,:) = repmat(1:size(GA_oldall.powspctrm,1),[1 2]);
design(2,:) = [ones(1,size(GA_oldall.powspctrm,1)),ones(1,size(GA_newall.powspctrm,1))+1];
cfg.design   = design;
cfg.uvar     = 1;
cfg.ivar     = 2;

[stat_acc_all] = ft_freqstatistics(cfg, GA_oldall, GA_newall);

%% topoplot for each group
% average across 2 s
cfg=[];
cfg.layout=lay;
cfg.xlim  = [0 2];
cfg.zlim  = [-0.5 4];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
cfg.highlight = 'on';
cfg.highlightsize = 10;
[cfg.highlightchannel,~] = find(squeeze(stat_acc_con.mask)~=0);
figtestoldnew_con = figure; 
ft_topoplotTFR(cfg,stat_acc_con);
title('Control: 0 to 2 s')
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(figtestoldnew_con, [figpath,filesep,'fig_test_cue1_oldnew_control_topo.fig'])

cfg=[];
cfg.layout=lay;
cfg.xlim  = [0 2];
cfg.zlim  = [-0.5 4];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
figtestoldnew_pip = figure;
ft_topoplotTFR(cfg,stat_acc_pip);
title('PIP: 0 to 2 s')
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(figtestoldnew_pip, [figpath,filesep,'fig_test_cue1_oldnew_pip_topo.fig'])

%% plot TFR for mean across all channels
cfg             = [];
cfg.avgoverchan = 'yes';
GA_acc_con_allch    = ft_selectdata(cfg, GAacc_rcon);
GA_acc_pip_allch    = ft_selectdata(cfg, GAacc_rpip);

figtestoldnew_tfr = figure('Position', [10 10 1450 500]);
subplot(1,2,1)
pcolor(GA_acc_con_allch.time, GA_acc_con_allch.freq, squeeze(mean(GA_acc_con_allch.powspctrm,1)));
hold on;
xline(0,'LineWidth',2,'LineStyle','--');
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title([{'Old new effect: control'}, {'average across all channels'}]);
xlim([-1 4])
clim([-1.5 1])
colorbar;
axis xy;
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
box(ax,'off');
c = colorbar;
c.Label.String = 'Power (dB)';
shading(ax,'interp');

subplot(1,2,2)
pcolor(GA_acc_pip_allch.time, GA_acc_pip_allch.freq, squeeze(mean(GA_acc_pip_allch.powspctrm,1)));
hold on;
xline(0,'LineWidth',2,'LineStyle','--');
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title([{'Old new effect: PIP'}, {'average across all channels'}]);
xlim([-1 4])
clim([-1.5 1])
colorbar;
axis xy;
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
box(ax,'off');
c = colorbar;
c.Label.String = 'Power (dB)';
shading(ax,'interp');
savefig(figtestoldnew_tfr, [figpath,filesep,'fig_test_cue1_oldnew_groups_TFR.fig'])

%% average across all sensors and all 2 s time window for 2x2 ANOVA
cfg             = [];
cfg.latency     = [0 2];
cfg.avgovertime = 'yes';
cfg.channel     = find(stat_acc_con.posclusterslabelmat);
cfg.avgoverchan = 'yes';
GA_chits_anova  = ft_selectdata(cfg, GA_chits);
GA_cCRs_anova   = ft_selectdata(cfg, GA_cCRs);
GA_phits_anova  = ft_selectdata(cfg, GA_phits);
GA_pCRs_anova   = ft_selectdata(cfg, GA_pCRs);

oldnew_anova = array2table([GA_chits_anova.powspctrm GA_cCRs_anova.powspctrm ones(size(test_call,2),1); GA_phits_anova.powspctrm GA_pCRs_anova.powspctrm ones(size(test_pall,2),1)*2], ...
    'VariableNames',{'theta_power_hit','theta_power_CR','group'});

writetable(oldnew_anova, [resultspath,'\retrieval_oldnew_3_7Hz_0_2s_sig_clus_anova.csv'],'Delimiter',',');%,'QuoteStrings',true);

% bar chart
meanH_con = mean(GA_chits_anova.powspctrm);
steH_con = std(GA_chits_anova.powspctrm)./sqrt(length(GA_chits_anova.powspctrm)); 
meanCR_con = mean(GA_cCRs_anova.powspctrm);
steCR_con = std(GA_cCRs_anova.powspctrm)./sqrt(length(GA_cCRs_anova.powspctrm)); 

meanH_pip = mean(GA_phits_anova.powspctrm);
steH_pip = std(GA_phits_anova.powspctrm)./sqrt(length(GA_phits_anova.powspctrm)); 
meanCR_pip = mean(GA_pCRs_anova.powspctrm);
steCR_pip = std(GA_pCRs_anova.powspctrm)./sqrt(length(GA_pCRs_anova.powspctrm)); 

group_con = [meanH_con meanCR_con; steH_con steCR_con];
group_pip = [meanH_pip meanCR_pip; steH_pip steCR_pip];

figbaroldnew = figure;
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
xticklabels({'Hit','Correctly rejected','Hit','Correctly rejected'})
ylabel('Power (dB)')
title([{'Power averaged across channels'}, {'and 0 and 2 s'}]);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
ax.TickDir = 'none';
box(ax,'off')
savefig(figbaroldnew, [figpath,filesep,'fig4_retrieval_oldnew_group_contrast_barchart.fig'])

%% topoplot for each group
% average across 2 s
cfg=[];
cfg.layout=lay;
cfg.xlim  = [0 2];
cfg.zlim  = [-1 2];
cfg.parameter='stat';
cfg.colorbar = 'yes';
cfg.colorbartext = 't value';
cfg.comment  = 'no';
cfg.marker    = 'off';
figtestoldnew_all = figure; 
ft_topoplotTFR(cfg,stat_acc_all);
title('All Participants: correct old vs new')
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
savefig(figtestoldnew_all, [figpath,filesep,'fig_test_cue1_oldnew_allgroups_topo.fig'])

%% plot TFR for mean across all channels
% concatenate
test_all_tfr = [test_call(3:4,:) test_pall(3:4,:)];

cfg = [];
cfg.parameter = 'powspctrm';
cfg.keepindividual = 'yes';
GA_oldall = ft_freqgrandaverage(cfg, test_all_tfr{1,:});   
GA_newall = ft_freqgrandaverage(cfg, test_all_tfr{2,:});   

cfg             = [];
cfg.avgoverchan = 'yes';
GA_oldall_allch = ft_selectdata(cfg, GA_oldall);   
GA_newall_allch = ft_selectdata(cfg, GA_newall);   

figtestoldnew_all = figure;
pcolor(GA_oldall_allch.time, GA_oldall_allch.freq, squeeze(mean(GA_oldall_allch.powspctrm,1)-mean(GA_newall_allch.powspctrm,1)));
hold on;
xline(0,'LineWidth',2,'LineStyle','--');
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title([{'Old new effect: all participants'}, {'average across all channels'}]);
xlim([-1 4])
clim([-1 0.5])
colorbar;
axis xy;
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
box(ax,'off');
c = colorbar;
c.Label.String = 'Power (dB)';
shading(ax,'interp');
savefig(figtestoldnew_all, [figpath,filesep,'fig_test_cue1_oldnew_allgroups_TFR.fig'])
