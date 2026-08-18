% set up
addpath(genpath('D:\Projects\PIP_Data\EEG_analyses\code\EEG_source_analysis\fieldtrip_code\headmodel_tools'));

%%
clc;
clearvars;
close all;


part = [2201 2203 2212 2214 2217 2218 2221 2222 2230 1934 2002 2107 2204 2210 2213 2228 2231 2303];

mri_path = 'D:\Projects\PIP_Data\PIP MRI';
out_path = 'D:\Projects\PIP_Data\EEG_analyses\source_results\headmodel';

% couldn't do good segmentation for part2204, 2210, 2230, 2303. Dipoli shows error message
% 'the compartment nesting cannot be determined'
% 2212, 2217, 2228 part of the scalp cut off

p = 2231;

alldir = dir([mri_path,filesep,num2str(p),'*']);

cd([mri_path,filesep,alldir.name])
if exist('A','file')
    cd A
    allhdr = struct2cell(dir('*.hdr'));
    allhdrnames = allhdr(1,:);
else
    allhdr = struct2cell(dir('*.nii'));
    allhdrnames = allhdr(1,:);
end

mri = ft_read_mri(allhdrnames{6});

% check the image:
% Things to pay attention to when judging the quality of the MRI are
% is the MRI image of good quality overall?
% is the coverage complete, including the tip of the nose, back and top of the head and the ears? Complete coverage is especially important for EEG, as the headmodel includes the scalp.
% is the MRI contrast homogenous over the whole volume? If not, consider ft_volumebiascorrect.
% do you see the fiducials that you expect, such as vitamine-E capsules? In this case there are earmold markers along the ear canals, and a marker behind the right ear 
% (for a left/right check).
% is the part of the MRI outside the head (i.e., the air) uniform and black? If not, you might be able to clean it up with ft_defacevolume.
% are the anatomical landmarks at the expected coordinates? In this case the nasion is at (116,0,0) mm, the left ear at (0,72,0) mm, the right ear at (0,-71,0) mm, 
% in line with the CTF convention. If not, you will have to realign the MRI to the desired coordinate system (see next section).
cfg = [];
cfg.method = 'ortho';
ft_sourceplot(cfg, mri)

% % estimate the inhomogeneity and remove this bias
% mri = ft_volumebiascorrect([], mri);

%%
mkdir([out_path,filesep,num2str(p)])

save([out_path,filesep,num2str(p),filesep,num2str(p),'_mri'],'mri');

% check the handedness of the transformation matrix
det(mri.transform(1:3,1:3)); %1: right-handed -1: left-handed

%%
% determine the coordinate-system
mri = ft_determine_coordsys(mri,'interactive','yes');

%% realign coordsys to spm coordinates (find a,p,s)
cfg = [];
cfg.coordsys = 'spm';
cfg.method = 'interactive';
mri_spm        = ft_volumerealign(cfg, mri);

%% reslice the anatomical volume in a way that each slice will be equaly thick
cfg            = [];
mri_rs          = ft_volumereslice(cfg, mri_spm);

% check the handedness of the tranformation matrix again
det(mri_rs.transform);

ft_write_mri([out_path,filesep,num2str(p),filesep,num2str(p),'_spm.nii'], mri_rs.anatomy, 'dataformat', 'nifti', 'transform', mri_rs.transform);

% realign by using fiducials
load('D:\Projects\PIP_Data\EEG_analyses\scalp_results\test_PIP_artrej.mat')
elec = tfr_db.elec;
elec = ft_convert_units(elec, 'mm');

clear tfr_db test_all

%% segmentation
% This step uses a segmentation of the anatomy, where gray, white and the cerebro-spinal
% fluid compartments are differentiated, to create a skull-stripped anatomy and a brainmask. 
% The brainmask is a binary mask of the inner skull.
mri_file = [out_path,filesep,num2str(p),filesep,num2str(p),'_spm.nii'];
mri_rs = ft_read_mri(mri_file);

seg = create_bem_segmentation('t1filename',mri_file,'writeseg','yes');

%fake knowledge
seg.transform = mri_rs.transform;
seg.dim = mri_rs.dim;
seg.unit = mri_rs.unit;
seg.coordsys = 'spm';

save([out_path,filesep,num2str(p),filesep,num2str(p),'_seg'],'seg');

% Plot masks to check
figure, ft_plot_slice(seg.scalp,'location',[88 128 128],'orientation',[0 0 1]), hold on
ft_plot_slice(seg.skull,'location',[88 128 128],'orientation',[0 1 0]);
ft_plot_slice(seg.csf+seg.brain,'location',[88 128 128],'orientation',[1 0 0]);

%% Generate meshes
clear cfg
cfg.tissue = {'scalp', 'skull', 'csf', 'brain'};
cfg.method = 'iso2mesh';    % 'projectmesh';
cfg.numvertices = 10000;    % We'll decimate later
bnd = ft_prepare_mesh(cfg, seg);

% Decimate
[bnd(1).pos, bnd(1).tri] = meshresample(bnd(1).pos, bnd(1).tri, 1000/size(bnd(1).pos,1));
[bnd(2).pos, bnd(2).tri] = meshresample(bnd(2).pos, bnd(2).tri, 2000/size(bnd(2).pos,1));
[bnd(3).pos, bnd(3).tri] = meshresample(bnd(3).pos, bnd(3).tri, 3000/size(bnd(3).pos,1));
[bnd(4).pos, bnd(4).tri] = meshresample(bnd(4).pos, bnd(4).tri, 3000/size(bnd(4).pos,1));

% Check and repair individual meshes using iso2mesh
for ii = 1:length(bnd)
    [bnd(ii).pos, bnd(ii).tri] = meshcheckrepair(bnd(ii).pos, bnd(ii).tri, 'dup');
    [bnd(ii).pos, bnd(ii).tri] = meshcheckrepair(bnd(ii).pos, bnd(ii).tri, 'isolated');
    [bnd(ii).pos, bnd(ii).tri] = meshcheckrepair(bnd(ii).pos, bnd(ii).tri, 'deep');
    [bnd(ii).pos, bnd(ii).tri] = meshcheckrepair(bnd(ii).pos, bnd(ii).tri, 'meshfix');
end

% Ensure no overlaps
bnd = decouplesurf(bnd);    % decouplesurf is an unimplemented subfunction temporarily stashed in prepare_mesh_segmentation

save([out_path,filesep,num2str(p),filesep,num2str(p),'_bnd'],'bnd');

%% Plot headmodel together with electrodes
ft_checkdata(seg, 'feedback','yes')

figure;
ft_plot_mesh(bnd(1),'facecolor','none'); %scalp
hold;
ft_plot_mesh(bnd(2), 'facecolor',[0.1 0.1 0.1], 'facealpha', 0.3, 'edgecolor', [1 1 1], 'edgealpha', 0.05); %skull
hold ;
ft_plot_mesh(bnd(3),'edgecolor','none','facealpha',0.4); %csf
hold;
ft_plot_mesh(bnd(4),'edgecolor','none','facecolor',[0.6 0.4 0.4], 'facealpha', 0.7); %brain
hold;set(gcf, 'color', 'w')

hold;
ft_plot_sens(elec ,'style', 'b*','label','on');

%% interactive align the electrodes to the head
cfg           = [];
cfg.method    = 'interactive';
cfg.elec      = elec;
cfg.headshape = bnd(1);
elec_ft  = ft_electroderealign(cfg);

figure;
ft_plot_mesh(bnd(1), 'facealpha', 0.25), hold on
ft_plot_mesh(bnd(2), 'facealpha', 0.25, 'facecolor', 'blue')
ft_plot_mesh(bnd(3), 'facealpha', 0.25, 'facecolor', 'yellow')
ft_plot_mesh(bnd(4), 'facecolor', 'red')

hold;
ft_plot_sens(elec_ft ,'style', 'g*','label','on');

%%
save([out_path,filesep,num2str(p),filesep,num2str(p),'_elec_ft'],'elec_ft');

%% construct a volume conduction model (dipoli doesn't work for windows)
cfg        = [];
cfg.method ='dipoli'; 
cfg.conductivity = [0.3300 0.0042 1.0000 0.3300];
cfg.tissue = {'scalp', 'skull', 'csf', 'brain'};
vol        = ft_prepare_headmodel(cfg, bnd);

%%
load([out_path,filesep,num2str(p),filesep,num2str(p),'_vol.mat'])
load([out_path,filesep,num2str(p),filesep,num2str(p),'_elec_ft.mat'])

figure;
ft_plot_mesh(vol.bnd(4),'facecolor','none'); %brain
figure;
ft_plot_mesh(vol.bnd(3),'facecolor','none'); %csf
figure;
ft_plot_mesh(vol.bnd(2),'facecolor','none'); %skull
figure;
ft_plot_mesh(vol.bnd(1),'facecolor','none'); %scalp

figure;
ft_plot_mesh(vol.bnd(1),'facecolor','none'); %scalp
hold;
ft_plot_mesh(vol.bnd(2), 'facecolor',[0.1 0.1 0.1], 'facealpha', 0.3, 'edgecolor', [1 1 1], 'edgealpha', 0.05); %skull
hold ;
ft_plot_mesh(vol.bnd(3),'edgecolor','none','facealpha',0.4); %csf
hold;
ft_plot_mesh(vol.bnd(4),'edgecolor','none','facecolor',[0.6 0.4 0.4], 'facealpha', 0.7); %brain
hold;set(gcf, 'color', 'w')

% plot the fine tuned electrodes to the headmodel
ft_plot_mesh(elec_ft.chanpos,'vertexcolor',[1 0 0],'vertexmarker','o') % plot all electrodes as red circles
ft_plot_mesh(vol.bnd(1), 'facecolor',[0.2 0.2 0.2], 'facealpha', 0.3, 'edgecolor', [1 1 1], 'edgealpha', 0.05);

%%
clc;
clearvars;
close all;

source_path = 'D:\Projects\PIP_Data\EEG_analyses\source_results\headmodel';

p = 2231;

load([source_path,filesep,num2str(p),filesep,num2str(p),'_elec_ft.mat']);
load([source_path,filesep,num2str(p),filesep,num2str(p),'_vol.mat']);

% prepare leadfield   
% convert to cm to create decimated leadfield 
% vol = ft_convert_units(vol,'cm');
% elec_ft = ft_convert_units(elec_ft,'cm');

cfg = [];  
cfg.grid.resolution = 10; %mm
cfg.headmodel    = vol;
cfg.elec         = elec_ft;
grid             = ft_prepare_sourcemodel(cfg);

% plot only the grid positions within the brain.
ft_plot_mesh(grid.pos(grid.inside,:))

% plot the BEM
ft_plot_mesh(vol.bnd(1), 'facecolor',[0.2 0.2 0.2], 'facealpha', 0.3, 'edgecolor', [1 1 1], 'edgealpha', 0.05);
hold on;
ft_plot_mesh(vol.bnd(2),'edgecolor','none','facealpha',0.4);
hold on;
ft_plot_mesh(vol.bnd(3),'edgecolor','none','facecolor',[0.4 0.6 0.4],'facealpha',0.6);
hold on;
ft_plot_mesh(vol.bnd(4),'edgecolor','none','facecolor',[0.6 0.4 0.4], 'facealpha', 0.7);

save([source_path,filesep,num2str(p),filesep,num2str(p),'_sourcemodel'],'elec_ft','grid');

%% for group analysis
% using a template grid to warp individuals' grid points to the same
% location in normalized MNI space so that source-constructed activity can
% be directly averaged across subjects.
clc;
clearvars;
close all;

source_path = 'D:\Projects\PIP_Data\EEG_analyses\source_results\headmodel';
data_path = 'D:\Projects\PIP_Data\PIP_artrej';

p = 2231;

% normalise individual mri to MNI space
mri_rs = ft_read_mri([source_path,filesep,num2str(p),filesep,num2str(p),'_spm.nii']);
mri_rs.coordsys = 'spm';

load([source_path,filesep,'template_grid.mat']);
load([source_path,filesep,num2str(p),filesep,num2str(p),'_vol.mat']);
load([source_path,filesep,num2str(p),filesep,num2str(p),'_sourcemodel.mat'],'grid');

cfg = [];
cfg.method    = 'basedonmni';
% cfg.warpmni   = 'yes';
cfg.template  = template_grid;
cfg.nonlinear = 'yes'; % use non-linear normalization
cfg.mri            = mri_rs;
grid_n              = ft_prepare_sourcemodel(cfg);

% save([source_path,filesep,num2str(p),filesep,num2str(p),'_grid_n'], 'grid_n');

% plot only the grid positions within the brain.
ft_plot_mesh(grid.pos(grid.inside,:),'vertexcolor','r')
ft_plot_mesh(grid_n.pos(grid_n.inside,:))

% plot the BEM
ft_plot_mesh(vol.bnd(1), 'facecolor',[0.2 0.2 0.2], 'facealpha', 0.3, 'edgecolor', [1 1 1], 'edgealpha', 0.05);
hold on;
ft_plot_mesh(vol.bnd(2),'edgecolor','none','facealpha',0.4);
hold on;
ft_plot_mesh(vol.bnd(3),'edgecolor','none','facecolor',[0.4 0.6 0.4],'facealpha',0.6);
hold on;
ft_plot_mesh(vol.bnd(4),'edgecolor','none','facecolor',[0.6 0.4 0.4], 'facealpha', 0.7);
