clc
clearvars
close all

datapath = 'D:\Projects\PIP_Data';
source_path = 'D:\Projects\PIP_Data\EEG_analyses\source_results\headmodel';
save_path = 'D:\Projects\PIP_Data\EEG_analyses\source_results';

pip_part = [2201 2203 2212 2214 2217 2218 2221 2222 2230];
% for 2nd cue period there is no 2002 but instead 2306
con_part = [1934 2107 2204 2210 2213 2228 2231 2303 2306];

test_pall = cell(5, length(pip_part));

pc = 0;

for p = pip_part
    
    pc = pc + 1;
    
    % subsequent inference effect    
    load([datapath,filesep,'PIP\Part',num2str(p),'_FTData_testCue2.mat'])

    if ismember(p,[2201 2214 2218 2221 2222])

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
    
    filters               = cell2mat(source_tmp.avg.filter(source_tmp.inside)); % keep filters
    
    % create a data structure for the source data
    source            = [];
    source.time       = epoch_data.time;    % transfer time information
    source.oldNew     = epoch_data.oldNew;  % transfer trial information
    source.recCor     = epoch_data.recCor;  % transfer trial information
    source.assCor     = epoch_data.assCor;  % transfer trial information
    source.confRt     = epoch_data.confRt;  % transfer trial information
    source.infTrl     = epoch_data.infTrl;  % transfer trial information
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
    
    cfg = [];
    cfg.trials      = find(source.infTrl==1 & source.assCor==1);
    subInf_data     = ft_selectdata(cfg, source);
    
    cfg = [];
    cfg.trials      = find(source.infTrl==0 & source.assCor==1);
    subNInf_data    = ft_selectdata(cfg, source);
    
    cfg = [];
    cfg.trials      = find(source.assCor==1);
    corr_data       = ft_selectdata(cfg, source);
    
    cfg = [];
    cfg.trials      = find(source.assCor==0);
    incorr_data     = ft_selectdata(cfg, source);
    
    cfg=[];
    cfg.method='wavelet';
    cfg.output='pow';
    cfg.toi=-2:0.05:5;
    cfg.foi=1:0.5:30;
    cfg.width=5;
    cfg.pad='nextpow2';
    tfr =ft_freqanalysis(cfg,source);

    % baseline correct the TFR data
    cfg = [];
    cfg.baseline = [1 1.5];
    cfg.baselinetype = 'db';
    cfg.parameter = 'powspctrm';
    tfr_db  = ft_freqbaseline(cfg,tfr);
    
    % averaging 
    cfg = [];
    cfg.latency     = [2 4]; 
    cfg.avgovertime = 'yes';
    cfg.frequency   = [3 7];
    cfg.avgoverfreq = 'yes';
    tfrm = ft_selectdata(cfg,tfr_db);
    
    test_pall{1,pc} = tfrm;
    
    if ~isempty(subInf_data.infTrl) && ~isempty(subNInf_data.infTrl)
        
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
        cfg.latency     = [2 4]; 
        cfg.avgovertime = 'yes';
        cfg.frequency   = [3 7];
        cfg.avgoverfreq = 'yes';
        tfr_infmean     = ft_selectdata(cfg, tfr_infdb);
        tfr_ninfmean    = ft_selectdata(cfg, tfr_ninfdb);

        test_pall{2,pc} = tfr_infmean;
        test_pall{3,pc} = tfr_ninfmean;
    end

    if ~isempty(corr_data.assCor) && ~isempty(incorr_data.assCor)
        
        cfg=[];
        cfg.method='wavelet';
        cfg.output='pow';
        cfg.toi=-2:0.05:5;
        cfg.foi=1:0.5:30;
        cfg.width=5;
        cfg.pad='nextpow2';
        tfr_corr=ft_freqanalysis(cfg,corr_data);
        tfr_incorr = ft_freqanalysis(cfg,incorr_data);
        
        % baseline correct the TFR data
        cfg = [];
        cfg.baseline = [1 1.5];
        cfg.baselinetype = 'db';
        cfg.parameter = 'powspctrm';
        tfr_corrdb = ft_freqbaseline(cfg, tfr_corr);
        tfr_incorrdb = ft_freqbaseline(cfg, tfr_incorr);
        
        cfg             = [];
        cfg.latency     = [2 4]; 
        cfg.avgovertime = 'yes';
        cfg.frequency   = [3 7];
        cfg.avgoverfreq = 'yes';
        tfr_corrmean     = ft_selectdata(cfg, tfr_corrdb);
        tfr_incorrmean    = ft_selectdata(cfg, tfr_incorrdb);

        test_pall{4,pc} = tfr_corrmean;
        test_pall{5,pc} = tfr_incorrmean;
    end

end

test_call = cell(5, length(con_part));

pc = 0;

for p = con_part
    
    pc = pc + 1;
    
    % subsequent inference effect    
    load([datapath,filesep,'Control\Part',num2str(p),'_FTData_testCue2.mat'])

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
    
    filters               = cell2mat(source_tmp.avg.filter(source_tmp.inside)); % keep filters
    
    % create a data structure for the source data
    source            = [];
    source.time       = epoch_data.time;    % transfer time information
    source.oldNew     = epoch_data.oldNew;  % transfer trial information
    source.recCor     = epoch_data.recCor;  % transfer trial information
    source.assCor     = epoch_data.assCor;  % transfer trial information
    source.confRt     = epoch_data.confRt;  % transfer trial information
    source.infTrl     = epoch_data.infTrl;  % transfer trial information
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
    
    cfg = [];
    cfg.trials      = find(source.infTrl==1 & source.assCor==1);
    subInf_data     = ft_selectdata(cfg, source);
    
    cfg = [];
    cfg.trials      = find(source.infTrl==0 & source.assCor==1);
    subNInf_data    = ft_selectdata(cfg, source);
    
    cfg = [];
    cfg.trials      = find(source.assCor==1);
    corr_data       = ft_selectdata(cfg, source);
    
    cfg = [];
    cfg.trials      = find(source.assCor==0);
    incorr_data     = ft_selectdata(cfg, source);
    
    cfg=[];
    cfg.method='wavelet';
    cfg.output='pow';
    cfg.toi=-2:0.05:5;
    cfg.foi=1:0.5:30;
    cfg.width=5;
    cfg.pad='nextpow2';
    tfr =ft_freqanalysis(cfg,source);

    % baseline correct the TFR data
    cfg = [];
    cfg.baseline = [1 1.5];
    cfg.baselinetype = 'db';
    cfg.parameter = 'powspctrm';
    tfr_db  = ft_freqbaseline(cfg,tfr);
    
    % averaging 
    cfg = [];
    cfg.latency     = [2 4]; 
    cfg.avgovertime = 'yes';
    cfg.frequency   = [3 7];
    cfg.avgoverfreq = 'yes';
    tfrm = ft_selectdata(cfg,tfr_db);
    
    test_call{1,pc} = tfrm;
    
    if ~isempty(subInf_data.infTrl) && ~isempty(subNInf_data.infTrl)
        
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
        cfg.latency     = [2 4]; 
        cfg.avgovertime = 'yes';
        cfg.frequency   = [3 7];
        cfg.avgoverfreq = 'yes';
        tfr_infmean     = ft_selectdata(cfg, tfr_infdb);
        tfr_ninfmean    = ft_selectdata(cfg, tfr_ninfdb);

        test_call{2,pc} = tfr_infmean;
        test_call{3,pc} = tfr_ninfmean;
    end
    
    if ~isempty(corr_data.assCor) && ~isempty(incorr_data.assCor)
        
        cfg=[];
        cfg.method='wavelet';
        cfg.output='pow';
        cfg.toi=-2:0.05:5;
        cfg.foi=1:0.5:30;
        cfg.width=5;
        cfg.pad='nextpow2';
        tfr_corr=ft_freqanalysis(cfg,corr_data);
        tfr_incorr = ft_freqanalysis(cfg,incorr_data);
        
        % baseline correct the TFR data
        cfg = [];
        cfg.baseline = [1 1.5];
        cfg.baselinetype = 'db';
        cfg.parameter = 'powspctrm';
        tfr_corrdb = ft_freqbaseline(cfg, tfr_corr);
        tfr_incorrdb = ft_freqbaseline(cfg, tfr_incorr);
        
        cfg             = [];
        cfg.latency     = [2 4]; 
        cfg.avgovertime = 'yes';
        cfg.frequency   = [3 7];
        cfg.avgoverfreq = 'yes';
        tfr_corrmean     = ft_selectdata(cfg, tfr_corrdb);
        tfr_incorrmean    = ft_selectdata(cfg, tfr_incorrdb);

        test_call{4,pc} = tfr_corrmean;
        test_call{5,pc} = tfr_incorrmean;
    end

end

save([save_path,'\retrieval_testCue2_lcmv_source_3_7Hz'],'test_call','test_pall')

%% group level stats
load([save_path,'\retrieval_testCue2_lcmv_source_3_7Hz.mat'])
load([source_path,'\template_grid.mat'])
load standard_mri;
ft_path = 'C:\Users\Danying Wang\Documents\MATLAB\toolbox\fieldtrip-20201229';
atlas = ft_read_atlas([ft_path,'\template\atlas\aal\ROI_MNI_V4.nii']);

sourceTmpl                         = [];
sourceTmpl.inside                  = template_grid.inside;
sourceTmpl.dim                     = template_grid.dim;
sourceTmpl.pos                     = template_grid.pos;
sourceTmpl.unit                    = template_grid.unit;
sourceTmpl.powspctrm               = nan(size(template_grid.pos,1),1);  

% apply this source 'template' to ga data
grandavgC = cell(1,size(test_call,2));
for p = 1: size(test_call,2)
    grandavgC{p} =  sourceTmpl;
    grandavgC{p}.powspctrm(sourceTmpl.inside) = test_call{1,p}.powspctrm;   
end

grandavgP = cell(1,size(test_pall,2));
for p = 1: size(test_pall,2)
    grandavgP{p} =  sourceTmpl;
    grandavgP{p}.powspctrm(sourceTmpl.inside) = test_pall{1,p}.powspctrm;   
end

% between group statistics
cfg=[];
cfg.dim              = grandavgC{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_indepsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

design = zeros(1,size(test_call,2) + size(test_pall,2));
design(1,1:size(test_call,2)) = 1;
design(1,(size(test_call,2)+1):(size(test_call,2)+...
size(test_pall,2))) = 2;
cfg.design           = design;
cfg.ivar             = 1;

stat = ft_sourcestatistics(cfg, grandavgC{:}, grandavgP{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_statdiff    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_statdiff.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
% cfg.funcolorlim    = [-4 4];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.atlas = atlas;
% cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_statdiff);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% apply this source 'template' to ga data: PIP
grandavgPSInf = cell(1,size(test_pall,2));
grandavgPNInf = cell(1,size(test_pall,2));
grandavgPInf = cell(1,size(test_pall,2));
for p = 1: size(test_pall,2)
    grandavgPSInf{p} =  sourceTmpl;
    grandavgPSInf{p}.powspctrm(sourceTmpl.inside) = test_pall{2,p}.powspctrm;
    grandavgPNInf{p} =  sourceTmpl;
    grandavgPNInf{p}.powspctrm(sourceTmpl.inside) = test_pall{3,p}.powspctrm;
    grandavgPInf{p} =  sourceTmpl;
    grandavgPInf{p}.powspctrm(sourceTmpl.inside) = test_pall{2,p}.powspctrm - test_pall{3,p}.powspctrm;
end

cfg=[];
cfg.dim              = grandavgPSInf{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.parameter        = 'powspctrm';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(test_pall,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, grandavgPSInf{:}, grandavgPNInf{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_stat_pinf    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_stat_pinf.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
cfg.funcolorlim    = [-4 4];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.atlas = atlas;
cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_stat_pinf);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% apply this source 'template' to ga data: Control
grandavgCSInf = cell(1,size(test_call,2));
grandavgCNInf = cell(1,size(test_call,2));
grandavgCInf = cell(1,size(test_call,2));
for p = 1: size(test_call,2)
    grandavgCSInf{p} =  sourceTmpl;
    grandavgCSInf{p}.powspctrm(sourceTmpl.inside) = test_call{2,p}.powspctrm;
    grandavgCNInf{p} =  sourceTmpl;
    grandavgCNInf{p}.powspctrm(sourceTmpl.inside) = test_call{3,p}.powspctrm;
    grandavgCInf{p} =  sourceTmpl;
    grandavgCInf{p}.powspctrm(sourceTmpl.inside) = test_call{2,p}.powspctrm - test_call{3,p}.powspctrm;
end

% run statistics over subjects %
cfg=[];
cfg.dim              = grandavgCSInf{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.parameter        = 'powspctrm';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(test_call,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, grandavgCSInf{:}, grandavgCNInf{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_stat_cinf    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_stat_cinf.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
cfg.funcolorlim    = [-4 4];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.atlas = atlas;
% cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_stat_cinf);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% interaction of Inference effect
cfg=[];
cfg.dim              = grandavgCInf{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_indepsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.05; % note that this only implies single-sided testing
cfg.tail             = 1;

design = zeros(1,size(test_call,2) + size(test_pall,2));
design(1,1:size(test_call,2)) = 1;
design(1,(size(test_call,2)+1):(size(test_call,2)+...
size(test_pall,2))) = 2;
cfg.design           = design;
cfg.ivar             = 1;

stat = ft_sourcestatistics(cfg, grandavgCInf{:}, grandavgPInf{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_statdiff_inf    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_statdiff_inf.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
cfg.funcolorlim    = [-4 4];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.atlas = atlas;
% cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_statdiff_inf);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% apply this source 'template' to ga data: PIP
grandavgPcorr = cell(1,size(test_pall,2));
grandavgPincorr = cell(1,size(test_pall,2));
grandavgPacc = cell(1,size(test_pall,2));
for p = 1: size(test_pall,2)
    grandavgPcorr{p} =  sourceTmpl;
    grandavgPcorr{p}.powspctrm(sourceTmpl.inside) = test_pall{4,p}.powspctrm;
    grandavgPincorr{p} =  sourceTmpl;
    grandavgPincorr{p}.powspctrm(sourceTmpl.inside) = test_pall{5,p}.powspctrm;
    grandavgPacc{p} =  sourceTmpl;
    grandavgPacc{p}.powspctrm(sourceTmpl.inside) = test_pall{4,p}.powspctrm - test_pall{5,p}.powspctrm;
end

% run statistics over subjects %
cfg=[];
cfg.dim              = grandavgPcorr{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.parameter        = 'powspctrm';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(test_pall,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, grandavgPcorr{:}, grandavgPincorr{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_stat_pacc    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_stat_pacc.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
cfg.funcolorlim    = [-4 4];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.atlas = atlas;
% cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_stat_pacc);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% apply this source 'template' to ga data: Control
acc_call = test_call([4 5],[1:4 6:9]);
grandavgCcorr = cell(1,size(acc_call,2));
grandavgCincorr = cell(1,size(acc_call,2));
grandavgCacc = cell(1,size(acc_call,2));
for p = 1: size(acc_call,2)
    grandavgCcorr{p} =  sourceTmpl;
    grandavgCcorr{p}.powspctrm(sourceTmpl.inside) = acc_call{1,p}.powspctrm;
    grandavgCincorr{p} =  sourceTmpl;
    grandavgCincorr{p}.powspctrm(sourceTmpl.inside) = acc_call{2,p}.powspctrm;
    grandavgCacc{p} =  sourceTmpl;
    grandavgCacc{p}.powspctrm(sourceTmpl.inside) = acc_call{1,p}.powspctrm - acc_call{2,p}.powspctrm;
end

% run statistics over subjects %
cfg=[];
cfg.dim              = grandavgCcorr{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.parameter        = 'powspctrm';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(acc_call,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, grandavgCcorr{:}, grandavgCincorr{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_stat_cacc    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_stat_cacc.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
cfg.funcolorlim    = [-4 4];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.atlas = atlas;
% cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_stat_cacc);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% interaction of associative memory effect
cfg=[];
cfg.dim              = grandavgCcorr{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_indepsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

design = zeros(1,size(acc_call,2) + size(test_pall,2));
design(1,1:size(acc_call,2)) = 1;
design(1,(size(acc_call,2)+1):(size(acc_call,2)+...
size(test_pall,2))) = 2;
cfg.design           = design;
cfg.ivar             = 1;

stat = ft_sourcestatistics(cfg, grandavgCacc{:}, grandavgPacc{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_statdiff_acc    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_statdiff_acc.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
cfg.funcolorlim    = [-4 4];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.atlas = atlas;
% cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_statdiff_acc);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% all groups accuracy
test_callval = test_call(4:5, cell2mat(cellfun(@(x) ~isempty(x), test_call(4,:), 'UniformOutput', false)));
test_all  = [test_callval(1:2,:) test_pall(4:5,:)];
GA_allcorr   = cell(1,size(test_all,2));
GA_allincorr    = cell(1,size(test_all,2));
% apply this source 'template' to ga data
for p = 1: size(test_all,2)
    GA_allcorr{p} =  sourceTmpl;
    GA_allcorr{p}.powspctrm(sourceTmpl.inside) = test_all{1,p}.powspctrm;
    GA_allincorr{p} =  sourceTmpl;
    GA_allincorr{p}.powspctrm(sourceTmpl.inside) = test_all{2,p}.powspctrm;
end

% run statistics over subjects %
cfg=[];
cfg.dim              = GA_allcorr{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.parameter        = 'powspctrm';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(test_all,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, GA_allcorr{:}, GA_allincorr{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_statdiff   = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_statdiff.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
% cfg.funcolorlim    = [-4 4];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.atlas = atlas;
% cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_statdiff);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% ROI analysis: inference effect: bilateral Hippocampus
atlas = ft_convert_units(atlas, 'cm');

cfg = [];
cfg.atlas = atlas;
cfg.roi = {'Hippocampus_L', 'Hippocampus_R'};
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
sourceTmpl.powspctrm               = nan(size(grid2.pos,1),1);  

% control condition: apply this source 'template' to ga data
GA_MTLCinf  = cell(1,size(test_call,2));
GA_MTLCNinf = cell(1,size(test_call,2));
GA_MTLCsinf = cell(1,size(test_call,2));
for p = 1: size(test_call,2)
    GA_MTLCinf{p} =  sourceTmpl;
    GA_MTLCinf{p}.powspctrm(sourceTmpl.inside) = test_call{2,p}.powspctrm(grid_MTL(template_grid.inside));
    GA_MTLCNinf{p} =  sourceTmpl;
    GA_MTLCNinf{p}.powspctrm(sourceTmpl.inside) = test_call{3,p}.powspctrm(grid_MTL(template_grid.inside));
    GA_MTLCsinf{p} =  sourceTmpl;
    GA_MTLCsinf{p}.powspctrm(sourceTmpl.inside) = test_call{2,p}.powspctrm(grid_MTL(template_grid.inside)) - test_call{3,p}.powspctrm(grid_MTL(template_grid.inside));
end

cfg                  = [];
cfg.dim              = GA_MTLCinf{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.05; % for presentation only
cfg.tail             = 0;

nsubj=size(test_call,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, GA_MTLCinf{:}, GA_MTLCNinf{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_statCMTL    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_statCMTL.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
% cfg.funcolorlim    = [-3 3];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
ft_sourceplot(cfg, stat);
cfg.atlas = atlas;
% cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_statCMTL);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% PIP
% apply this source 'template' to ga data
GA_MTLPinf  = cell(1,size(test_pall,2));
GA_MTLPNinf = cell(1,size(test_pall,2));
GA_MTLPsinf = cell(1,size(test_pall,2));
for p = 1: size(test_pall,2)
    GA_MTLPinf{p} =  sourceTmpl;
    GA_MTLPinf{p}.powspctrm(sourceTmpl.inside) = test_pall{2,p}.powspctrm(grid_MTL(template_grid.inside));
    GA_MTLPNinf{p} =  sourceTmpl;
    GA_MTLPNinf{p}.powspctrm(sourceTmpl.inside) = test_pall{3,p}.powspctrm(grid_MTL(template_grid.inside));
    GA_MTLPsinf{p} =  sourceTmpl;
    GA_MTLPsinf{p}.powspctrm(sourceTmpl.inside) = test_pall{2,p}.powspctrm(grid_MTL(template_grid.inside)) - test_pall{3,p}.powspctrm(grid_MTL(template_grid.inside));
end

cfg                  = [];
cfg.dim              = GA_MTLPinf{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(test_pall,2);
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
% cfg.funcolorlim    = 'zeromax';            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
% ft_sourceplot(cfg, stat);
cfg.atlas = atlas;
ft_sourceplot(cfg, sourceData_statPMTL);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% bilateral Hippocampus: interaction of susbsequent inference
cfg=[];
cfg.dim              = GA_MTLCinf{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_indepsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

design = zeros(1,size(test_call,2) + size(test_pall,2));
design(1,1:size(test_call,2)) = 1;
design(1,(size(test_call,2)+1):(size(test_call,2)+...
size(test_pall,2))) = 2;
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
ft_sourceplot(cfg, stat);
cfg.atlas = atlas;
% cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_statdiffMTL);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% bar chart to illustrate the interaction between groups and inference
inf_con = cell2mat(cellfun(@(x) mean(x.powspctrm,'omitnan'), GA_MTLCinf, 'UniformOutput', false));
ninf_con = cell2mat(cellfun(@(x) mean(x.powspctrm,'omitnan'), GA_MTLCNinf, 'UniformOutput', false));
inf_pip = cell2mat(cellfun(@(x) mean(x.powspctrm,'omitnan'), GA_MTLPinf, 'UniformOutput', false));
ninf_pip = cell2mat(cellfun(@(x) mean(x.powspctrm,'omitnan'), GA_MTLPNinf, 'UniformOutput', false));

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

figbarHPC = figure;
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
title([{'Power averaged across voxels'}, {'within the Hippocampus ROI'}]);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
ax.TickDir = 'none';
box(ax,'off')

savefig(figbarHPC, [figpath,filesep,'fig_test_cue2_inf_group_contrast_barchart_HPC.fig'])

%% Associative memory accuracy: Control
% control condition: apply this source 'template' to ga data
GA_MTLCacc  = cell(1,size(acc_call,2));
GA_MTLCNacc = cell(1,size(acc_call,2));
GA_MTLCsacc = cell(1,size(acc_call,2));
for p = 1: size(acc_call,2)
    GA_MTLCacc{p} =  sourceTmpl;
    GA_MTLCacc{p}.powspctrm(sourceTmpl.inside) = acc_call{1,p}.powspctrm(grid_MTL(template_grid.inside));
    GA_MTLCNacc{p} =  sourceTmpl;
    GA_MTLCNacc{p}.powspctrm(sourceTmpl.inside) = acc_call{2,p}.powspctrm(grid_MTL(template_grid.inside));
    GA_MTLCsacc{p} =  sourceTmpl;
    GA_MTLCsacc{p}.powspctrm(sourceTmpl.inside) = acc_call{1,p}.powspctrm(grid_MTL(template_grid.inside)) - acc_call{2,p}.powspctrm(grid_MTL(template_grid.inside));
end

cfg                  = [];
cfg.dim              = GA_MTLCacc{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(acc_call,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, GA_MTLCacc{:}, GA_MTLCNacc{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_statCMTL    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_statCMTL.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
% cfg.funcolorlim    = 'zeromax';            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
% ft_sourceplot(cfg, stat);
cfg.atlas = atlas;
ft_sourceplot(cfg, sourceData_statCMTL);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% Associative memory accuracy: PIP
% apply this source 'template' to ga data
GA_MTLPacc  = cell(1,size(test_pall,2));
GA_MTLPNacc = cell(1,size(test_pall,2));
GA_MTLPsacc = cell(1,size(test_pall,2));
for p = 1: size(test_pall,2)
    GA_MTLPacc{p} =  sourceTmpl;
    GA_MTLPacc{p}.powspctrm(sourceTmpl.inside) = test_pall{4,p}.powspctrm(grid_MTL(template_grid.inside));
    GA_MTLPNacc{p} =  sourceTmpl;
    GA_MTLPNacc{p}.powspctrm(sourceTmpl.inside) = test_pall{5,p}.powspctrm(grid_MTL(template_grid.inside));
    GA_MTLPsacc{p} =  sourceTmpl;
    GA_MTLPsacc{p}.powspctrm(sourceTmpl.inside) = test_pall{4,p}.powspctrm(grid_MTL(template_grid.inside)) - test_pall{5,p}.powspctrm(grid_MTL(template_grid.inside));
end

cfg                  = [];
cfg.dim              = GA_MTLPacc{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(test_pall,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, GA_MTLPacc{:}, GA_MTLPNacc{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_statPMTL    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_statPMTL.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
% cfg.funcolorlim    = 'zeromax';            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
% ft_sourceplot(cfg, stat);
cfg.atlas = atlas;
ft_sourceplot(cfg, sourceData_statPMTL);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% bilateral Hippocampus: interaction of associative memory
cfg=[];
cfg.dim              = GA_MTLCacc{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_indepsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

design = zeros(1,size(acc_call,2) + size(test_pall,2));
design(1,1:size(acc_call,2)) = 1;
design(1,(size(acc_call,2)+1):(size(acc_call,2)+...
size(test_pall,2))) = 2;
cfg.design           = design;
cfg.ivar             = 1;

stat = ft_sourcestatistics(cfg, GA_MTLCsacc{:}, GA_MTLPsacc{:});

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
% ft_sourceplot(cfg, stat);
cfg.atlas = atlas;
% cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_statdiffMTL);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% Associative memory accuracy: all groups
GA_MTLacc  = cell(1,size(test_all,2));
GA_MTLNacc = cell(1,size(test_all,2));
for p = 1: size(test_all,2)
    GA_MTLacc{p} =  sourceTmpl;
    GA_MTLacc{p}.powspctrm(sourceTmpl.inside) = test_all{1,p}.powspctrm(grid_MTL(template_grid.inside));
    GA_MTLNacc{p} =  sourceTmpl;
    GA_MTLNacc{p}.powspctrm(sourceTmpl.inside) = test_all{2,p}.powspctrm(grid_MTL(template_grid.inside));
end

cfg                  = [];
cfg.dim              = GA_MTLacc{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(test_all,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, GA_MTLacc{:}, GA_MTLNacc{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_statMTL    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_statMTL.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
% cfg.funcolorlim    = 'zeromax';            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
% ft_sourceplot(cfg, stat);
cfg.atlas = atlas;
ft_sourceplot(cfg, sourceData_statMTL);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% bar chart to illustrate the interaction between groups and associative memory accuracy
acc_con = cell2mat(cellfun(@(x) mean(x.powspctrm,'omitnan'), GA_MTLCacc, 'UniformOutput', false));
nacc_con = cell2mat(cellfun(@(x) mean(x.powspctrm,'omitnan'), GA_MTLCNacc, 'UniformOutput', false));
acc_pip = cell2mat(cellfun(@(x) mean(x.powspctrm,'omitnan'), GA_MTLPacc, 'UniformOutput', false));
nacc_pip = cell2mat(cellfun(@(x) mean(x.powspctrm,'omitnan'), GA_MTLPNacc, 'UniformOutput', false));

meanacc_con = mean(acc_con);
steacc_con = std(acc_con)./sqrt(length(acc_con)); 
meannacc_con = mean(nacc_con);
stenacc_con = std(nacc_con)./sqrt(length(nacc_con)); 

meanacc_pip = mean(acc_pip);
steacc_pip = std(acc_pip)./sqrt(length(acc_pip)); 
meannacc_pip = mean(nacc_pip);
stenacc_pip = std(nacc_pip)./sqrt(length(nacc_pip)); 

group_con = [meanacc_con meannacc_con; steacc_con stenacc_con];
group_pip = [meanacc_pip meannacc_pip; steacc_pip stenacc_pip];

figbarHPC = figure;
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
title([{'Power averaged across voxels'}, {'within the Hippocampus ROI'}]);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
ax.TickDir = 'none';
box(ax,'off')

% savefig(figbarHPC, [figpath,filesep,'fig_test_cue2_inf_group_contrast_barchart_HPC.fig'])

%% bilateral Hippocampus: group contrast
GA_MTLCon = cell(1,size(test_call,2));
for p = 1: size(test_call,2)
    GA_MTLCon{p} =  sourceTmpl;
    GA_MTLCon{p}.powspctrm(sourceTmpl.inside) = test_call{1,p}.powspctrm(grid_MTL(template_grid.inside));
end

GA_MTLPip = cell(1,size(test_pall,2));
for p = 1: size(test_pall,2)
    GA_MTLPip{p} =  sourceTmpl;
    GA_MTLPip{p}.powspctrm(sourceTmpl.inside) = test_pall{1,p}.powspctrm(grid_MTL(template_grid.inside));
end

cfg=[];
cfg.dim              = GA_MTLCon{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_indepsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

design = zeros(1,size(test_call,2) + size(test_pall,2));
design(1,1:size(test_call,2)) = 1;
design(1,(size(test_call,2)+1):(size(test_call,2)+...
size(test_pall,2))) = 2;
cfg.design           = design;
cfg.ivar             = 1;

stat = ft_sourcestatistics(cfg, GA_MTLCon{:}, GA_MTLPip{:});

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
ft_sourceplot(cfg, stat);
cfg.atlas = atlas;
% cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_statdiffMTL);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% ROI analysis: inference effect: bilateral mPFC
cfg = [];
cfg.atlas = atlas;
cfg.roi = {'Frontal_Sup_L','Frontal_Sup_R','Frontal_Sup_Medial_L','Frontal_Sup_Medial_R','Cingulum_Ant_L','Cingulum_Ant_R'}; %,... %bilateral mPFC
template_grid.coordsys = 'mni';
grid_maskPFC = ft_volumelookup(cfg, template_grid);

grid2 = template_grid;
grid_mPFC = reshape(grid_maskPFC,length(grid2.pos),1);

sourceTmpl                         = [];
sourceTmpl.inside                  = zeros(length(grid2.pos),1);
sourceTmpl.inside(template_grid.inside(find(ismember(template_grid.inside,find(grid_mPFC))))) = 1;
sourceTmpl.inside                  = logical(sourceTmpl.inside);
sourceTmpl.dim                     = grid2.dim;
sourceTmpl.pos                     = grid2.pos;
sourceTmpl.unit                    = grid2.unit;
sourceTmpl.powspctrm               = nan(size(grid2.pos,1),1);  

%% Associative memory accuracy: Control
% control condition: apply this source 'template' to ga data
GA_PFCCacc  = cell(1,size(acc_call,2));
GA_PFCCNacc = cell(1,size(acc_call,2));
GA_PFCCsacc = cell(1,size(acc_call,2));
for p = 1: size(acc_call,2)
    GA_PFCCacc{p} =  sourceTmpl;
    GA_PFCCacc{p}.powspctrm(sourceTmpl.inside) = acc_call{1,p}.powspctrm(grid_mPFC(template_grid.inside));
    GA_PFCCNacc{p} =  sourceTmpl;
    GA_PFCCNacc{p}.powspctrm(sourceTmpl.inside) = acc_call{2,p}.powspctrm(grid_mPFC(template_grid.inside));
    GA_PFCCsacc{p} =  sourceTmpl;
    GA_PFCCsacc{p}.powspctrm(sourceTmpl.inside) = acc_call{1,p}.powspctrm(grid_mPFC(template_grid.inside)) - acc_call{2,p}.powspctrm(grid_mPFC(template_grid.inside));
end

cfg                  = [];
cfg.dim              = GA_PFCCacc{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(acc_call,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, GA_PFCCacc{:}, GA_PFCCNacc{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_statCPFC    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_statCPFC.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
% cfg.funcolorlim    = 'zeromax';            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
% ft_sourceplot(cfg, stat);
cfg.atlas = atlas;
ft_sourceplot(cfg, sourceData_statCPFC);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% Associative memory accuracy: PIP
% apply this source 'template' to ga data
GA_PFCPacc  = cell(1,size(test_pall,2));
GA_PFCPNacc = cell(1,size(test_pall,2));
GA_PFCPsacc = cell(1,size(test_pall,2));
for p = 1: size(test_pall,2)
    GA_PFCPacc{p} =  sourceTmpl;
    GA_PFCPacc{p}.powspctrm(sourceTmpl.inside) = test_pall{4,p}.powspctrm(grid_mPFC(template_grid.inside));
    GA_PFCPNacc{p} =  sourceTmpl;
    GA_PFCPNacc{p}.powspctrm(sourceTmpl.inside) = test_pall{5,p}.powspctrm(grid_mPFC(template_grid.inside));
    GA_PFCPsacc{p} =  sourceTmpl;
    GA_PFCPsacc{p}.powspctrm(sourceTmpl.inside) = test_pall{4,p}.powspctrm(grid_mPFC(template_grid.inside)) - test_pall{5,p}.powspctrm(grid_mPFC(template_grid.inside));
end

cfg                  = [];
cfg.dim              = GA_PFCPacc{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(test_pall,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, GA_PFCPacc{:}, GA_PFCPNacc{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_statPPFC    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_statPPFC.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
% cfg.funcolorlim    = 'zeromax';            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
% ft_sourceplot(cfg, stat);
cfg.atlas = atlas;
ft_sourceplot(cfg, sourceData_statPPFC);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% bilateral mPFC: interaction of associative memory
cfg=[];
cfg.dim              = GA_PFCCacc{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_indepsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

design = zeros(1,size(acc_call,2) + size(test_pall,2));
design(1,1:size(acc_call,2)) = 1;
design(1,(size(acc_call,2)+1):(size(acc_call,2)+...
size(test_pall,2))) = 2;
cfg.design           = design;
cfg.ivar             = 1;

stat = ft_sourcestatistics(cfg, GA_PFCCsacc{:}, GA_PFCPsacc{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_statdiffPFC    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_statdiffPFC.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
% cfg.funcolorlim    = [-3 3];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
% ft_sourceplot(cfg, stat);
cfg.atlas = atlas;
% cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_statdiffPFC);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% Associative memory accuracy: all groups
GA_PFCacc  = cell(1,size(test_all,2));
GA_PFCNacc = cell(1,size(test_all,2));
for p = 1: size(test_all,2)
    GA_PFCacc{p} =  sourceTmpl;
    GA_PFCacc{p}.powspctrm(sourceTmpl.inside) = test_all{1,p}.powspctrm(grid_mPFC(template_grid.inside));
    GA_PFCNacc{p} =  sourceTmpl;
    GA_PFCNacc{p}.powspctrm(sourceTmpl.inside) = test_all{2,p}.powspctrm(grid_mPFC(template_grid.inside));
end

cfg                  = [];
cfg.dim              = GA_PFCacc{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(test_all,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, GA_PFCacc{:}, GA_PFCNacc{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_statPFC    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_statPFC.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
% cfg.funcolorlim    = 'zeromax';            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
% ft_sourceplot(cfg, stat);
cfg.atlas = atlas;
ft_sourceplot(cfg, sourceData_statPFC);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';
