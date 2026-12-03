%% Create subfigures for Donut image analysis workflow
%{
This figure uses CAA 22 frontal:
    - scattering coefficient (mus)
    - white matter mask
    - vessel donuts
    - EPVS donuts

To Do:
    - extract depth 3
    - fig.1a (mus enface)
    - fig.1b (WM mask enface)
    - fig.1c masked w/ yellow box
    - fig.1d zoomed w/ EPVS and lumen (not highlighted)
    - fig.1e/f vessel segmentation + donut
    - fig.1g/h EPVS segmentation + donut
%}

% TODO:

%{
- Crop TIF of the zoomed in region (grayscale, 4 masks)

- Transfer files from
/autofs/cluster/octdata3/users/mjhyman/oct_caa_analyses/figures/
Fig1_flowchart

- Write code for overlaying
%}

%% Prepare environment
clc; close all;
% Add top-level directory + subdirectories
parentDir = fileparts(pwd);
fsDir = fullfile(parentDir, 'freesurfer');
cstatDir = fullfile(parentDir, 'CircStat2012a');
addpath(fsDir);
addpath(cstatDir);
addpath(parentDir);

% Voxel dimensions (microns) for all runs
res = [20,20,20]; % resolution in microns

%%% Directories on SCC w/ Matlab struct
ddir = '/projectnb/npbssmic/ns/CAA/figures/image_processing_flowchart/';

%% Load the TIFs for each figure
% Grayscale of the first zoomed inset
t = Tiff(fullfile(ddir,'caa22f_depth0_mus_inset1.tif'),'r');
inset = read(t);

%%% Vessel inset
% vessel mus inset
t = Tiff(fullfile(ddir,'caa22f_depth0_mus_ves_inset.tif'),'r');
ves = read(t);
% vessel lumen segmentation mask
t = Tiff(fullfile(ddir,'caa22f_depth0_ves_mask_inset.tif'),'r');
ves_seg = read(t); ves_seg = ves_seg > 0;
% vessel parenchyma donut
t = Tiff(fullfile(ddir,'caa22f_depth0_ves_donut_inset.tif'),'r');
ves_donut = read(t); ves_donut = ves_donut > 0;

%%% EPVS inset
% vessel mus inset
t = Tiff(fullfile(ddir,'caa22f_depth0_mus_epvs_inset.tif'),'r');
epvs = read(t);
% vessel lumen segmentation mask
t = Tiff(fullfile(ddir,'caa22f_depth0_epvs_mask_inset.tif'),'r');
epvs_seg = read(t); epvs_seg = epvs_seg > 0;
% vessel parenchyma donut
t = Tiff(fullfile(ddir,'caa22f_depth0_epvs_donut_inset.tif'),'r');
epvs_donut = read(t); epvs_donut = epvs_donut > 0;

%% First inset figure
% This figure contains both the vessel and EPVS lumen without color overlay

% Scale bar settings
len = 200; % microns
% scale bar thickness
th = 10;

% Vessel segmentation
f = figure; imshow(inset);
sbar(len, th, res(1), inset);
fout = fullfile(ddir, 'inset1.png');
exportgraphics(f,fout,'Resolution', 600); pause(0.5);

%% Create additional donut overlays
% Use imdilate and xor for ves_donut and epvs_donut
r = 2;
se = strel('disk',2);
% Create struct for storing vessel and epvs
donuts = struct();
% Initialize donuts
donuts(1).ves_donut = ves_donut;
donuts(1).epvs_donut = epvs_donut;
% Initialize centers for removal
ves_core = logical(ves_seg);
epvs_core = logical(epvs_seg);
% Iterate each donut (3 total)
for ii = 2:3
    % Extract donuts from last iteration
    last_ves_donut = donuts(ii-1).ves_donut;
    last_epvs_donut = donuts(ii-1).epvs_donut;
    % Dilate donuts
    ves_donut_dilated = imdilate(last_ves_donut, se);
    epvs_donut_dilated = imdilate(last_epvs_donut, se);
    % Combine latest donuts with cores
    ves_core = ves_core | last_ves_donut;
    epvs_core = epvs_core | last_epvs_donut;
    % Remove core from current donuts
    tmp_ves_donut = ves_donut_dilated - ves_core;
    tmp_epvs_donut = epvs_donut_dilated - epvs_core;
    % Update struct with elements > 0
    donuts(ii).ves_donut = tmp_ves_donut > 0;
    donuts(ii).epvs_donut = tmp_epvs_donut > 0;
end

%% Overlays (vessel + EPVS segmentation)
% vessel color = vermillion
% EPVS color = cyan
% Transparency
alpha = 0.5;
% COLORBLIND FRIENDLY
cves = validatecolor('#DB5829') .* 255; % vermillion
cepv = validatecolor('#00FFFF') .* 255; % cyan
% Scale bar settings
len = 200; % microns
% scale bar thickness
th = 4;
% Create Overlays
ves_seg_overlay = mask_overlay(ves, ves_seg, cves, alpha);
epvs_seg_overlay = mask_overlay(epvs, epvs_seg, cepv, alpha);
% Vessel segmentation figure
f = figure; imshow(ves_seg_overlay);
sbar(len, th, res(1), ves);
fout = fullfile(ddir, 'ves_lumen_overlay.png');
exportgraphics(f,fout,'Resolution', 600); pause(0.5);
% EPVS segmentation figure
f = figure; imshow(epvs_seg_overlay);
sbar(len, th, res(1), ves);
fout = fullfile(ddir, 'epvs_lumen_overlay.png');
exportgraphics(f,fout,'Resolution', 600); pause(0.5);

%% Overlays (Donuts)
% Vessel and EPVS Segmentation color for center of figure
cseg = validatecolor('#E9DC6D') .* 255;

%%% Iterate donuts
for ii = 1:numel(donuts)
    % Create Donut overlays
    ves_don_overlay = donut_mask_overlay(ves, ves_seg,...
        donuts(ii).ves_donut, cseg, cves, alpha);
    epvs_don_overlay = donut_mask_overlay(epvs, epvs_seg,...
        donuts(ii).epvs_donut, cseg, cepv, alpha);
    
    %%% Donut subfigures
    % vessel
    f = figure; imshow(ves_don_overlay);
    sbar(len, th, res(1), ves);
    fname = strcat('ves_donut_overlay',num2str(ii),'.png');
    fout = fullfile(ddir, fname);
    exportgraphics(f,fout,'Resolution', 600); pause(0.5);
    % EPVS
    f = figure; imshow(epvs_don_overlay);
    sbar(len, th, res(1), ves);
    fname = strcat('epvs_donut_overlay',num2str(ii),'.png');
    fout = fullfile(ddir, fname);
    exportgraphics(f,fout,'Resolution', 600); pause(0.5);
end

%% scale bar function
function sbar(sbar_len, sbar_thick, vox, im)
% Add scale bar to bottom right corner
% INPUTS:
%   - sbar_len (uint): scale bar length (microns)
%   - sbar_thick (uint): scale bar line width (builtin linewidth)
%   - vox (vector): isotropic voxel size (microns)
%   - slice (float matrix): single depth of image to display

%%% Define size
% scalebar length in pixels
sbar_px = sbar_len ./ vox;
% get image size
[imHeight, imWidth] = size(im,[1,2]);

%%%% Position: bottom right margin
% small margin (2% of width)
x_end = imWidth - round(imWidth*0.02);
x_start = x_end - sbar_px;          
% a little above bottom (3% of height)
y_pos = imHeight - round(imHeight*0.03);

%%% Draw scale bar (white line)
hold on;
plot([x_start x_end], [y_pos y_pos], 'w', 'LineWidth', sbar_thick);
hold off;
% Disable x,y ticks
set(gca,'XTick',[]); set(gca,'YTick',[])

end

%% Overlays for segmenation
function rgb_overlay = mask_overlay(grayImg, mask, overlay_color, alpha)
    % grayImg: 8-bit grayscale image (MxN)
    % mask: binary mask (MxN)
    % overlay_color: [R G B] in [0 255]
    % alpha: transparency (0 = original, 1 = full color)
    
    grayImg = uint8(grayImg); % Ensure format
    mask = mask > 0; % Logical
    
    % Start with grayscale converted to RGB
    rgb_overlay = double(repmat(grayImg,1,1,3));
    
    for c = 1:3
        rgb_overlay(:,:,c) = rgb_overlay(:,:,c) .* (~mask) + ...
                             (1-alpha) * rgb_overlay(:,:,c) .* mask + ...
                             alpha * overlay_color(c) * mask;
    end
    rgb_overlay = uint8(rgb_overlay);
end

%% Overlays for donuts
function rgb_overlay = donut_mask_overlay(grayImg, center, donut,...
                                          center_color, donut_color, alpha)
    % grayImg: 8-bit grayscale image (MxN)
    % center: binary mask of segmentation (MxN)
    % donut: binary mask of donut (MxN)
    % center_color: [R G B] in [0 255] for center segmentation
    % donut_color: [R G B] in [0 255] for donut
    % alpha: transparency (0 = original, 1 = full color)
    
    % Image validation
    grayImg = uint8(grayImg); % Ensure format
    center = center > 0; % Logical
    donut = donut > 0; % Logical
    
    % Start with grayscale converted to RGB
    rgb_overlay = double(repmat(grayImg,1,1,3));
    
    for c = 1:3
        rgb_overlay(:,:,c) = rgb_overlay(:,:,c) .* (~(center | donut)) + ...
                             (1-alpha) * rgb_overlay(:,:,c) .* (center | donut) + ...
                             alpha * center_color(c) * center + ...
                             alpha * donut_color(c) * donut;
    end
    rgb_overlay = uint8(rgb_overlay);
end