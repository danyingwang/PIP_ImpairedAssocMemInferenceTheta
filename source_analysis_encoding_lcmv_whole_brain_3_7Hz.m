clc
clearvars
close all

datapath = 'D:\Projects\PIP_Data';
source_path = 'D:\Projects\PIP_Data\EEG_analyses\source_results\headmodel';
save_path = 'D:\Projects\PIP_Data\EEG_analyses\source_results';

pip_part = [2201 2203 2212 2214 2217 2218 2221 2222 2230];
con_part = [1934 2002 2107 2204 2210 2213 2228 2231 2303];

enc_pall = cell(4, length(pip_part));

pc = 0;

for p = pip_part
    
    pc = pc + 1;
    
    % subsequent inference effect    
    load([datapath,filesep,'PIP\Part',num2str(p),'_FTData_enc_s.mat'])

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
    
    % remembered trials
    cfg = [];
    cfg.trials = find(source.subAss==1);
    sourceR = ft_selectdata(cfg,source);
        
    % forgotten trials
    cfg = [];
    cfg.trials = find(source.subAss==0);
    sourceF = ft_selectdata(cfg,source);
    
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
    cfg.latency     = [2.5 3.65];
    cfg.avgovertime = 'yes';
    cfg.frequency   = [3 7];
    cfg.avgoverfreq = 'yes';
    tfrR1 = ft_selectdata(cfg,tfrR_db);
    tfrF1 = ft_selectdata(cfg,tfrF_db);
 
    enc_pall{1,pc} = tfrR1;
    enc_pall{2,pc} = tfrF1;
    
    cfg = [];
    cfg.trials = find(source.subAss==1 & source.subInd==1);
    sourceSI   = ft_selectdata(cfg, source);
    
    cfg = [];
    cfg.trials = find(source.subAss==1 & source.subInd==0);
    sourceSIN  = ft_selectdata(cfg, source);
    
    if ~isempty(sourceSI.subInd) && ~isempty(sourceSIN.subInd)
        
        cfg=[];
        cfg.method='wavelet';
        cfg.output='pow';
        cfg.toi=-2:0.05:10;
        cfg.foi=1:0.5:30;
        cfg.width=5;
        cfg.pad='nextpow2';
        tfr_inf=ft_freqanalysis(cfg,sourceSI);
        tfr_ninf = ft_freqanalysis(cfg,sourceSIN);
        
        % baseline correct the TFR data
        cfg = [];
        cfg.baseline = [-1 -0.5];
        cfg.baselinetype = 'db';
        cfg.parameter = 'powspctrm';
        tfr_infdb = ft_freqbaseline(cfg, tfr_inf);
        tfr_ninfdb = ft_freqbaseline(cfg, tfr_ninf);
        
        cfg             = [];
        cfg.latency     = [1.95 3];
        cfg.avgovertime = 'yes';
        cfg.frequency   = [3 7];
        cfg.avgoverfreq = 'yes';
        tfr_infmean     = ft_selectdata(cfg, tfr_infdb);
        tfr_ninfmean    = ft_selectdata(cfg, tfr_ninfdb);

        enc_pall{3,pc} = tfr_infmean;
        enc_pall{4,pc} = tfr_ninfmean;
    end

end

enc_call = cell(4, length(con_part));

pc = 0;

for p = con_part
    
    pc = pc + 1;
    
    % subsequent inference effect    
    load([datapath,filesep,'Control\Part',num2str(p),'_FTData_enc_s.mat'])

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
    cfg.trials = find(epoch_data.subAss==1);
    sourceR = ft_selectdata(cfg,source);
        
    % forgotten trials
    cfg = [];
    cfg.trials = find(epoch_data.subAss==0);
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
        cfg.latency     = [2.5 3.65];
        cfg.avgovertime = 'yes';
        cfg.frequency   = [3 7];
        cfg.avgoverfreq = 'yes';
        tfrR1 = ft_selectdata(cfg,tfrR_db);
        tfrF1 = ft_selectdata(cfg,tfrF_db);
        
        enc_call{1,pc} = tfrR1;
        enc_call{2,pc} = tfrF1;
    end
    
    cfg = [];
    cfg.trials = find(source.subAss==1 & source.subInd==1);
    sourceSI   = ft_selectdata(cfg, source);
    
    cfg = [];
    cfg.trials = find(source.subAss==1 & source.subInd==0);
    sourceSIN  = ft_selectdata(cfg, source);
    
    if ~isempty(sourceSI.subInd) && ~isempty(sourceSIN.subInd)
        
        cfg=[];
        cfg.method='wavelet';
        cfg.output='pow';
        cfg.toi=-2:0.05:10;
        cfg.foi=1:0.5:30;
        cfg.width=5;
        cfg.pad='nextpow2';
        tfr_inf=ft_freqanalysis(cfg,sourceSI);
        tfr_ninf = ft_freqanalysis(cfg,sourceSIN);
        
        % baseline correct the TFR data
        cfg = [];
        cfg.baseline = [-1 -0.5];
        cfg.baselinetype = 'db';
        cfg.parameter = 'powspctrm';
        tfr_infdb = ft_freqbaseline(cfg, tfr_inf);
        tfr_ninfdb = ft_freqbaseline(cfg, tfr_ninf);
        
        cfg             = [];
        cfg.latency     = [1.95 3];
        cfg.avgovertime = 'yes';
        cfg.frequency   = [3 7];
        cfg.avgoverfreq = 'yes';
        tfr_infmean     = ft_selectdata(cfg, tfr_infdb);
        tfr_ninfmean    = ft_selectdata(cfg, tfr_ninfdb);

        enc_call{3,pc} = tfr_infmean;
        enc_call{4,pc} = tfr_ninfmean;
    end

end

save([save_path,'\encoding_lcmv_sme_source_3_7Hz'],'enc_call','enc_pall')

%% group level stats
load([save_path,'\encoding_lcmv_sme_source_3_7Hz.mat'])
load([source_path,'\template_grid.mat'])
load standard_mri;
ft_path = '/Users/danyingwang/Documents/MATLAB/toolbox/fieldtrip-20201229';
atlas = ft_read_atlas([ft_path,'/template/atlas/aal/ROI_MNI_V4.nii']);

sourceTmpl                         = [];
sourceTmpl.inside                  = template_grid.inside;
sourceTmpl.dim                     = template_grid.dim;
sourceTmpl.pos                     = template_grid.pos;
sourceTmpl.unit                    = template_grid.unit;
sourceTmpl.powspctrm               = nan(size(template_grid.pos,1),1);  

% group level stats: subsequent memory effect
enc_sme = enc_call(1:2,cell2mat(cellfun(@(x) ~isempty(x), enc_call(1,:), 'UniformOutput', false)));

grandavgCR = cell(1,size(enc_sme,2));
grandavgCF = cell(1,size(enc_sme,2));
grandavgCsme1 = cell(1,size(enc_sme,2));
% apply this source 'template' to ga data
for p = 1: size(enc_sme,2)
    grandavgCR{p} =  sourceTmpl;
    grandavgCR{p}.powspctrm(sourceTmpl.inside) = enc_sme{1,p}.powspctrm;
    grandavgCF{p} =  sourceTmpl;
    grandavgCF{p}.powspctrm(sourceTmpl.inside) = enc_sme{2,p}.powspctrm;
    grandavgCsme1{p} =  sourceTmpl;
    grandavgCsme1{p}.powspctrm(sourceTmpl.inside) = enc_sme{1,p}.powspctrm - enc_sme{2,p}.powspctrm; 
end

% run statistics over subjects %
cfg=[];
cfg.dim              = grandavgCR{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.parameter        = 'powspctrm';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(enc_sme,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, grandavgCR{:}, grandavgCF{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_stat_csme1    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_stat_csme1.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.crosshair = 'no';
cfg.axis = 'off';
% ft_sourceplot(cfg, stat);
cfg.atlas = atlas;
ft_sourceplot(cfg, sourceData_stat_csme1);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';


%% apply this source 'template' to ga data
grandavgPR = cell(1,size(enc_pall,2));
grandavgPF = cell(1,size(enc_pall,2));
grandavgPsme1 = cell(1,size(enc_pall,2));
for p = 1: size(enc_pall,2)
    grandavgPR{p} =  sourceTmpl;
    grandavgPR{p}.powspctrm(sourceTmpl.inside) = enc_pall{1,p}.powspctrm;
    grandavgPF{p} =  sourceTmpl;
    grandavgPF{p}.powspctrm(sourceTmpl.inside) = enc_pall{2,p}.powspctrm;
    grandavgPsme1{p} =  sourceTmpl;
    grandavgPsme1{p}.powspctrm(sourceTmpl.inside) = enc_pall{1,p}.powspctrm - enc_pall{2,p}.powspctrm; 
end

% run statistics over subjects %
cfg=[];
cfg.dim              = grandavgPR{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.parameter        = 'powspctrm';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(enc_pall,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, grandavgPR{:}, grandavgPF{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_stat_psme1    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_stat_psme1.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
% cfg.funcolorlim    = [-2 2];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.atlas = atlas;
cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_stat_psme1);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';


%% interaction of sme1
cfg=[];
cfg.dim              = grandavgCsme1{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_indepsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

design = zeros(1,size(enc_sme,2) + size(enc_pall,2));
design(1,1:size(enc_sme,2)) = 1;
design(1,(size(enc_sme,2)+1):(size(enc_sme,2)+...
size(enc_pall,2))) = 2;
cfg.design           = design;
cfg.ivar             = 1;

stat = ft_sourcestatistics(cfg, grandavgCsme1{:}, grandavgPsme1{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_statdiff1    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_statdiff1.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';        % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
ft_sourceplot(cfg, stat);
cfg.atlas = atlas;
cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_statdiff1);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% group level stats: subsequent inference effect
enc_csinf = enc_call(3:4,cell2mat(cellfun(@(x) ~isempty(x), enc_call(3,:), 'UniformOutput', false)));

grandavgCInf = cell(1,size(enc_csinf,2));
grandavgCNInf = cell(1,size(enc_csinf,2));
grandavgCsinf = cell(1,size(enc_csinf,2));
% apply this source 'template' to ga data
for p = 1: size(enc_csinf,2)
    grandavgCInf{p} =  sourceTmpl;
    grandavgCInf{p}.powspctrm(sourceTmpl.inside) = enc_csinf{1,p}.powspctrm;
    grandavgCNInf{p} =  sourceTmpl;
    grandavgCNInf{p}.powspctrm(sourceTmpl.inside) = enc_csinf{2,p}.powspctrm;
    grandavgCsinf{p} =  sourceTmpl;
    grandavgCsinf{p}.powspctrm(sourceTmpl.inside) = enc_csinf{1,p}.powspctrm - enc_csinf{2,p}.powspctrm;
end

% run statistics over subjects %
cfg=[];
cfg.dim              = grandavgCInf{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.parameter        = 'powspctrm';
cfg.correctm         = 'no';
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
% cfg.funcolorlim    = [-4 4];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.atlas = atlas;
cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_stat_csinf);
% ft_sourceplot(cfg, stat);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% PIP: subsequent inference effect
% apply this source 'template' to ga data
enc_psinf = enc_pall(3:4,cell2mat(cellfun(@(x) ~isempty(x), enc_pall(3,:), 'UniformOutput', false)));
grandavgPInf = cell(1,size(enc_psinf,2));
grandavgPNInf = cell(1,size(enc_psinf,2));
grandavgPsinf = cell(1,size(enc_psinf,2));
for p = 1: size(enc_psinf,2)
    grandavgPInf{p} =  sourceTmpl;
    grandavgPInf{p}.powspctrm(sourceTmpl.inside) = enc_psinf{1,p}.powspctrm;
    grandavgPNInf{p} =  sourceTmpl;
    grandavgPNInf{p}.powspctrm(sourceTmpl.inside) = enc_psinf{2,p}.powspctrm;
    grandavgPsinf{p} =  sourceTmpl;
    grandavgPsinf{p}.powspctrm(sourceTmpl.inside) = enc_psinf{1,p}.powspctrm - enc_psinf{2,p}.powspctrm;
    
end

% run statistics over subjects %
cfg=[];
cfg.dim              = grandavgPInf{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.parameter        = 'powspctrm';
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
cfg.funcolorlim    = [-4 4];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.atlas = atlas;
cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_stat_psinf);
% ft_sourceplot(cfg, stat);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% interaction of susbsequent inference
cfg=[];
cfg.dim              = grandavgCsinf{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_indepsamplesT';
cfg.correctm         = 'no';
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

sourceData_statInfdiff    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_statInfdiff.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
% cfg.funcolorlim    = [-3 3];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.atlas = atlas;
cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_statInfdiff);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% ROI analysis: subsequent inference effect: bilateral Hippocampus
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
GA_MTLCinf  = cell(1,size(enc_csinf,2));
GA_MTLCNinf = cell(1,size(enc_csinf,2));
GA_MTLCsinf = cell(1,size(enc_csinf,2));
for p = 1: size(enc_csinf,2)
    GA_MTLCinf{p} =  sourceTmpl;
    GA_MTLCinf{p}.powspctrm(sourceTmpl.inside) = enc_csinf{1,p}.powspctrm(grid_MTL(template_grid.inside));
    GA_MTLCNinf{p} =  sourceTmpl;
    GA_MTLCNinf{p}.powspctrm(sourceTmpl.inside) = enc_csinf{2,p}.powspctrm(grid_MTL(template_grid.inside));
    GA_MTLCsinf{p} =  sourceTmpl;
    GA_MTLCsinf{p}.powspctrm(sourceTmpl.inside) = enc_csinf{1,p}.powspctrm(grid_MTL(template_grid.inside)) - enc_csinf{2,p}.powspctrm(grid_MTL(template_grid.inside));
end

cfg                  = [];
cfg.dim              = GA_MTLCinf{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(enc_csinf,2);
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
% cfg.funcolorlim    = 'zeromax';            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
ft_sourceplot(cfg, stat);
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
    GA_MTLPinf{p}.powspctrm(sourceTmpl.inside) = enc_psinf{1,p}.powspctrm(grid_MTL(template_grid.inside));
    GA_MTLPNinf{p} =  sourceTmpl;
    GA_MTLPNinf{p}.powspctrm(sourceTmpl.inside) = enc_psinf{2,p}.powspctrm(grid_MTL(template_grid.inside));
    GA_MTLPsinf{p} =  sourceTmpl;
    GA_MTLPsinf{p}.powspctrm(sourceTmpl.inside) = enc_psinf{1,p}.powspctrm(grid_MTL(template_grid.inside)) - enc_psinf{2,p}.powspctrm(grid_MTL(template_grid.inside));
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
ft_sourceplot(cfg, stat);
cfg.atlas = atlas;
cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_statdiffMTL);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% ROI analysis: mPFC+Hippocampus
cfg = [];
cfg.atlas = atlas;
cfg.roi = {'Frontal_Sup_L','Frontal_Sup_R','Frontal_Sup_Medial_L','Frontal_Sup_Medial_R','Cingulum_Ant_L','Cingulum_Ant_R'}; %,... %bilateral mPFC
% cfg.roi = {'Hippocampus_L', 'Hippocampus_R'}; %bilateral hippocampus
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
GA_ROICR = cell(1,size(enc_sme,2));
GA_ROICF = cell(1,size(enc_sme,2));
GA_ROICsme1 = cell(1,size(enc_sme,2));
% apply this source 'template' to ga data
for p = 1: size(enc_sme,2)
    GA_ROICR{p} =  sourceTmpl;
    GA_ROICR{p}.powspctrm(sourceTmpl.inside) = enc_sme{1,p}.powspctrm(grid_ROI(template_grid.inside));
    GA_ROICF{p} =  sourceTmpl;
    GA_ROICF{p}.powspctrm(sourceTmpl.inside) = enc_sme{2,p}.powspctrm(grid_ROI(template_grid.inside));
    GA_ROICsme1{p} =  sourceTmpl;
    GA_ROICsme1{p}.powspctrm(sourceTmpl.inside) = enc_sme{1,p}.powspctrm(grid_ROI(template_grid.inside)) - enc_sme{2,p}.powspctrm(grid_ROI(template_grid.inside));

end

cfg                  = [];
cfg.dim              = GA_ROICR{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.parameter        = 'powspctrm';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(enc_sme,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, GA_ROICR{:}, GA_ROICF{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_stat_csmeROI    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_stat_csmeROI.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
% cfg.funcolorlim    = 'zeromax';            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
ft_sourceplot(cfg, stat);
cfg.atlas = atlas;
ft_sourceplot(cfg, sourceData_stat_csmeROI);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% PIP: apply this source 'template' to ga data
GA_ROIPR = cell(1,size(enc_pall,2));
GA_ROIPF = cell(1,size(enc_pall,2));
GA_ROIPsme1 = cell(1,size(enc_pall,2));
GA_ROIPsme2 = cell(1,size(enc_pall,2));

for p = 1: size(enc_pall,2)
    GA_ROIPR{p} =  sourceTmpl;
    GA_ROIPR{p}.powspctrm(sourceTmpl.inside) = enc_pall{1,p}.powspctrm(grid_ROI(template_grid.inside));
    GA_ROIPF{p} =  sourceTmpl;
    GA_ROIPF{p}.powspctrm(sourceTmpl.inside) = enc_pall{2,p}.powspctrm(grid_ROI(template_grid.inside));
    GA_ROIPsme1{p} =  sourceTmpl;
    GA_ROIPsme1{p}.powspctrm(sourceTmpl.inside) = enc_pall{1,p}.powspctrm(grid_ROI(template_grid.inside)) - enc_pall{2,p}.powspctrm(grid_ROI(template_grid.inside));

end

% run statistics over subjects %
cfg=[];
cfg.dim              = GA_ROIPR{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_depsamplesT';
cfg.parameter        = 'powspctrm';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.025; % note that this only implies single-sided testing
cfg.tail             = 0;

nsubj=size(enc_pall,2);
cfg.design(1,:) = [1:nsubj 1:nsubj];
cfg.design(2,:) = [ones(1,nsubj)*1 ones(1,nsubj)*2];
cfg.uvar        = 1; % row of design matrix that contains unit variable (in this case: subjects)
cfg.ivar        = 2; % row of design matrix that contains independent variable (the conditions)

stat = ft_sourcestatistics(cfg, GA_ROIPR{:}, GA_ROIPF{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_stat_psmeROI    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_stat_psmeROI.coordsys = 'mni';

% plot peak and one slice at [18 -33 12] to show the slice of the
% hippocampus
cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
% cfg.funcolorlim    = [-2 2];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
cfg.atlas = atlas;
cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_stat_psmeROI);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

%% interaction of sme1
cfg=[];
cfg.dim              = GA_ROICsme1{1}.dim;
cfg.parameter        = 'powspctrm';
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_indepsamplesT';
cfg.correctm         = 'cluster';
cfg.numrandomization = 5000;
cfg.alpha            = 0.05; % note that this only implies single-sided testing
cfg.tail             = 1;

design = zeros(1,size(enc_sme,2) + size(enc_pall,2));
design(1,1:size(enc_sme,2)) = 1;
design(1,(size(enc_sme,2)+1):(size(enc_sme,2)+...
size(enc_pall,2))) = 2;
cfg.design           = design;
cfg.ivar             = 1;

stat = ft_sourcestatistics(cfg, GA_ROICsme1{:}, GA_ROIPsme1{:});

% interpolate the tmaps
cfg               = [];
cfg.downsample    = 2;                                              % downsample the MRI resolution by 2 (i.e. half the resolution)
cfg.parameter     = 'all';                                          % interpolate the parameter 'pow'

sourceData_statdiffROI    = ft_sourceinterpolate(cfg, stat, mri);     % interpolate the source data and the MRI    

sourceData_statdiffROI.coordsys = 'mni';

cfg = [];
cfg.method         = 'ortho';             % specify the slice plot
cfg.funparameter   = 'stat';         % specify the functional parameter, i.e. your power spectrum
% cfg.funcolorlim    = [-4 4];            % to plot only positive values, use 'zeromax'; for negative values, use 'minzero'
cfg.funcolormap    = 'parula';
cfg.maskparameter  = 'mask';        % mask values that are not of interest
ft_sourceplot(cfg, stat);
cfg.atlas = atlas;
cfg.crosshair = 'no';
cfg.axis = 'off';
ft_sourceplot(cfg, sourceData_statdiffROI);
ax = gca; ax.FontSize = 16;
ax.FontName = 'Arial';

