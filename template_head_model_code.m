%% creating headmodels
clearvars 
close all

% paths 
% toolboxes
tbpath = 'C:\Users\Danying Wang\Documents\MATLAB\toolbox\fieldtrip-20201229\template\headmodel';
% data
data_path = 'D:\Projects\PIP_Data\EEG_analyses\scalp_results';
out_path = 'D:\Projects\PIP_Data\EEG_analyses\source_results\headmodel';

% load bem and 
load([tbpath filesep 'standard_mri'])
load([tbpath filesep 'standard_bem'])

%prepare layout
cfg = [];
cfg.layout='biosemi128';
lay = ft_prepare_layout(cfg, []);

load('D:\Projects\PIP_Data\EEG_analyses\scalp_results\test_PIP_artrej.mat')
elec = tfr_db.elec;
elec = ft_convert_units(elec, 'mm');

clear tfr_db test_all

%%
% plot the aligned MRI fiducials
figure;
ft_plot_mesh(vol.bnd(1), 'facecolor',[0.2 0.2 0.2], 'facealpha', 0.3, 'edgecolor', [1 1 1], 'edgealpha', 0.05);
% plot the re-aligned electrodes
ft_plot_sens(elec ,'style', 'b*','label','on');
ft_plot_mesh(vol.bnd(1), 'facecolor',[0.2 0.2 0.2], 'facealpha', 0.3, 'edgecolor', [1 1 1], 'edgealpha', 0.05);

%% interactive align the electrodes to the BEM
cfg           = [];
cfg.method    = 'interactive';
cfg.elec      = elec;
cfg.headshape = vol.bnd(1);
elec_ft	      = ft_electroderealign(cfg);

%% plot the re-aligned electrodes
figure;
ft_plot_sens(elec_ft ,'style', 'b*','label','on');
ft_plot_mesh(vol.bnd(1), 'facecolor',[0.2 0.2 0.2], 'facealpha', 0.3, 'edgecolor', [1 1 1], 'edgealpha', 0.05);

%% prepare source model using pre-specifed [x,y,z] grid. 
vol = ft_convert_units(vol,'cm');
elec_ft = ft_convert_units(elec_ft,'cm');
cfg              = [];
cfg.xgrid   = -7 : 1 : 7;
cfg.ygrid   = -10 : 1 : 7;
cfg.zgrid   = -6 : 1 : 8;    
cfg.headmodel    = vol;
cfg.elec         = elec_ft;
grid             = ft_prepare_sourcemodel(cfg);

%% plot only the grid positions within the brain.
figure;
ft_plot_mesh(grid.pos(grid.inside,:))

% plot the BEM
ft_plot_mesh(vol.bnd(1), 'facecolor',[0.2 0.2 0.2], 'facealpha', 0.3, 'edgecolor', [1 1 1], 'edgealpha', 0.05);
hold on;
ft_plot_mesh(vol.bnd(2),'edgecolor','none','facealpha',0.4);
hold on;
ft_plot_mesh(vol.bnd(3),'edgecolor','none','facecolor',[0.4 0.6 0.4],'facealpha',0.6);

cfg              = [];
cfg.sourcemodel  = grid; 
cfg.headmodel    = vol;
cfg.elec         = elec_ft;
grid             = ft_prepare_leadfield(cfg);

% save all headmodel variables
save([out_path filesep 'sourcemodel_template'],'elec_ft','grid','vol')
