clc
clearvars
close all

datapath = 'D:\Projects\PIP_Data';
source_path = 'D:\Projects\PIP_Data\EEG_analyses\source_results\headmodel';

pip_part = [2201 2203 2212 2214 2217 2218 2221 2222 2230];
con_part = [1934 2002 2107 2204 2210 2213 2228 2231 2303];

all_part = [pip_part con_part];

enc_all = cell(3, length(all_part));

pc = 0;

for p = all_part
    
    pc = pc + 1;
    
    if ismember(p, pip_part)
        load([datapath,filesep,'PIP\Part',num2str(p),'_FTData_enc_s.mat'])
    elseif ismember(p, con_part)
        load([datapath,filesep,'Control\Part',num2str(p),'_FTData_enc_s.mat'])
    end

    if ismember(p,[2201 2214 2218 2221 2222 2213 2231])

        load([source_path,filesep,num2str(p),filesep,num2str(p),'_vol.mat']);
        load([source_path,filesep,num2str(p),filesep,num2str(p),'_sourcemodel.mat']);
        load([source_path,filesep,num2str(p),filesep,num2str(p),'_grid_n.mat']);
    else
        load([source_path, '\sourcemodel_template.mat'])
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
    % cfg.keeptrials      = 'yes';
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
    source.subAss     = epoch_data.subAss;     % transfer trial information
    source.subRec     = epoch_data.subRec;     % transfer trial information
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
    
    cfg=[];
    cfg.method='wavelet';
    cfg.output='pow';
    cfg.toi=-2:0.05:10;
    cfg.foi=1:0.5:30;
    cfg.width=5;
    cfg.pad='nextpow2';
    tfr=ft_freqanalysis(cfg,source);
    
    % baseline correct the TFR data
    cfg = [];
    cfg.baseline = [-1 -0.5];
    cfg.baselinetype = 'db';
    cfg.parameter = 'powspctrm';
    tfr_db = ft_freqbaseline(cfg, tfr);
    
    % averaging 
    cfg = [];
    cfg.latency     = [0 8];
    cfg.avgovertime = 'yes';
    cfg.frequency   = [3 7];
    cfg.avgoverfreq = 'yes';
    tfr = ft_selectdata(cfg,tfr_db);
    
    enc_all{1,pc} = tfr;

    % remembered trials
    cfg = [];
    cfg.trials = find(source.subAss==1);
    sourceR = ft_selectdata(cfg,source);
        
    % forgotten trials
    cfg = [];
    cfg.trials = find(source.subAss==0);
    sourceF = ft_selectdata(cfg,source);    

    if ~isempty(sourceR.subAss) && ~isempty(sourceF.subAss)
     
        cfg=[];
        cfg.method='wavelet';
        cfg.output='pow';
        cfg.toi=-2:0.05:10;
        cfg.foi=1:0.5:30;
        cfg.width=5;
        cfg.pad='nextpow2';
        tfrR=ft_freqanalysis(cfg,sourceR);
        tfrF=ft_freqanalysis(cfg,sourceF);
        
        % baseline correct the TFR data
        cfg = [];
        cfg.baseline = [-1 -0.5];
        cfg.baselinetype = 'db';
        cfg.parameter = 'powspctrm';
        tfrR_db = ft_freqbaseline(cfg, tfrR);
        tfrF_db = ft_freqbaseline(cfg, tfrF);
        
        % averaging 
        cfg = [];
        cfg.latency     = [0 8];
        cfg.avgovertime = 'yes';
        cfg.frequency   = [3 7];
        cfg.avgoverfreq = 'yes';
        tfrR = ft_selectdata(cfg,tfrR_db);
        tfrF = ft_selectdata(cfg,tfrF_db);
    
        enc_all{2,pc} = tfrR;
        enc_all{3,pc} = tfrF;
    end

end

save('D:\Projects\PIP_Data\EEG_analyses\source_results\encoding_lcmv_sme_source_3_7Hz_allparts','enc_all')

%%
ft_path = '/Users/danyingwang/Documents/MATLAB/toolbox/fieldtrip-20201229';
source_path = 'D:\Projects\PIP_Data\EEG_analyses\source_results';
atlas = ft_read_atlas([ft_path,'/template/atlas/aal/ROI_MNI_V4.nii']);
load([ft_path, '/template/headmodel/standard_mri']);
load([source_path '\encoding_lcmv_sme_source_3_7Hz_allparts.mat'])
load([source_path '\headmodel\template_grid.mat'])
atlas = ft_convert_units(atlas, 'cm');

% group level stats: subsequent memory effect
all_sme = enc_all(2:3,[1:14 16:17]);

% ROI analysis
cfg = [];
cfg.atlas = atlas;
cfg.roi = {'Frontal_Sup_L','Frontal_Sup_R','Frontal_Sup_Medial_L','Frontal_Sup_Medial_R','Cingulum_Ant_L','Cingulum_Ant_R'}; %,... %bilateral mPFC
%'Hippocampus_L', 'Hippocampus_R'}; %bilateral hippocampus
template_grid.coordsys = 'mni';
grid_mask = ft_volumelookup(cfg, template_grid);

grid2 = template_grid;
grid_ROI = reshape(grid_mask,length(grid2.pos),1);

sourceTmpl                         = [];
sourceTmpl.inside                  = zeros(length(grid2.pos),1);
sourceTmpl.inside(template_grid.inside(find(ismember(template_grid.inside,find(grid_ROI))))) = 1;
sourceTmpl.inside                  = logical(sourceTmpl.inside);
sourceTmpl.dim                     = grid2.dim;
sourceTmpl.pos                     = grid2.pos;
sourceTmpl.unit                    = grid2.unit;
sourceTmpl.powspctrm               = nan(size(grid2.pos,1),1);  

% subsequent memory effect
GA_ROIR = cell(1,size(all_sme,2));
GA_ROIF = cell(1,size(all_sme,2));
% apply this source 'template' to ga data
for p = 1: size(all_sme,2)
    GA_ROIR{p} =  sourceTmpl;
    GA_ROIR{p}.powspctrm(sourceTmpl.inside) = all_sme{1,p}.powspctrm(grid_ROI(template_grid.inside));
    GA_ROIF{p} =  sourceTmpl;
    GA_ROIF{p}.powspctrm(sourceTmpl.inside) = all_sme{2,p}.powspctrm(grid_ROI(template_grid.inside));
end

cfg                  = [];
cfg.dim              = GA_ROIR{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.parameter        = 'powspctrm';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(all_sme,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, GA_ROIR{:}, GA_ROIF{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_stat_smeROI    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_stat_smeROI.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
% cfg.funcolorlim    = 'zeromax';            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.axis = 'off';
cfg.crosshair = 'no';
ft_sourceplot(cfg, stat);
cfg.atlas = atlas;
ft_sourceplot(cfg, sourceData_stat_smeROI);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
annotation('textbox',...
    [0.186 0.78 0.08 0.09],...
    'Color',[1 0 0],...
    'String','+',...
    'FontWeight','bold',...
    'FontSize',18,...
    'EdgeColor','none');
annotation('textbox',...
    [0.757 0.78 0.082 0.09],...
    'Color',[1 0 0],...
    'String','+',...
    'FontWeight','bold',...
    'FontSize',18,...
    'EdgeColor','none');
annotation('textbox',...
    [0.186 0.33 0.08 0.09],...
    'Color',[1 0 0],...
    'String','+',...
    'FontWeight','bold',...
    'FontSize',18,...
    'EdgeColor','none');
