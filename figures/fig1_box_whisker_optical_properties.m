%% Measure white matter parenchymal Optical Properties
%{
The purpose of this script is to measure the optical properties in the
parenchymal white matter tissue. The average of these values will be
compared against the values in the NIFTI volumes. This is a sanity check.

The full volumes are here:
- CAA6 (frontal + occip)
- CAA 17 occipital
- CAA 22 (frontal + occip)
- CAA 25 (frontal + occip)
- CAA 26 (frontal + occip)

Outline:
- IMPORT struct containing:
    - tissue masks (exclude background signal)
    - EPVS
    - segmented vasculature (from Etienne)
    - optical properties (mus + retardance)
- MASK
    - Apply WM tissue mask to vessels and optical properties
- Measure average WM value of retardance, scattering, orientation
%}

%% Prepare environment
clc; close all;
% clearvars -except caa6 caa17 caa22 caa25 caa26
% Add top-level directory + subdirectories
addpath(genpath(fullfile(pwd, '..')))
% Directory for loading seg, mus, ret, mask, epvs
data_dir = '/projectnb/npbssmic/ns/CAA/';
% Output figure directory
fig_out = '/projectnb/npbssmic/ns/CAA/figures/violin_plots_mus_ret/';
% Stats output directory
stats_out = '/projectnb/npbssmic/ns/CAA/metrics/';
% Voxel dimensions (microns) for all runs
res = [20,20,20]; % resolution in microns

% flag for reloading the .MAT struct for each subject
flag_load_caa_structs = false;

%%% Analysis Variables
% down sampling factor for the boxplot arrays
ds = 10;
% Upper limits for each optical property (as Hui provided, based on prior
% literature)
upper = struct();
upper.('mus') = 25; % 1/mm
upper.('ret') = 45; % degrees

%% Load each subject's .MAT struct and create WM mask
%%% Load the .MAT structs
if flag_load_caa_structs
    % CAA 6
    fprintf('Loading CAA6\n')
    caa6 = load(fullfile(data_dir,'/caa6/caa6.mat'));
    caa6 = caa6.caa6;
    fprintf('Finished Loading CAA6\n')
    % CAA 17
    fprintf('Loading CAA17\n')
    caa17 = load(fullfile(data_dir,'/caa17/occip/caa17.mat'));
    caa17 = caa17.caa17;
    fprintf('Finished Loading CAA17\n')
    % CAA 22
    fprintf('Loading CAA22\n')
    caa22 = load(fullfile(data_dir,'/caa22/caa22.mat'));
    caa22 = caa22.caa22;
    fprintf('Finished Loading CAA22\n')
    % CAA 25
    fprintf('Loading CAA25\n')
    caa25 = load(fullfile(data_dir,'/caa25/caa25.mat'));
    caa25 = caa25.caa25;
    fprintf('Finished Loading CAA25\n')
    % CAA 26
    fprintf('Loading CAA26\n')
    caa26 = load(fullfile(data_dir,'/caa26/caa26.mat'));
    caa26 = caa26.caa26;
    fprintf('Finished Loading CAA26\n')
    
    % Add to single struct
    caa = struct();
    caa.caa6 = caa6; clear caa6;
    caa.caa17 = caa17; clear caa17;
    caa.caa22 = caa22; clear caa22;
    caa.caa25 = caa25; clear caa25;
    caa.caa26 = caa26; clear caa26;
end

%% Measure mean WM + GM optical props

% Add all subjects to a struct
subjects = struct();
subjects.caa6 = caa.caa6;
subjects.caa17 = caa.caa17;
subjects.caa22 = caa.caa22;
subjects.caa25 = caa.caa25;
subjects.caa26 = caa.caa26;

% Struct for storing WM and GM values
op = struct();

% Iterate over subjects and regions
subs = fields(subjects);
for ii = 1:length(subs)
    % Count number of regions
    reg = fields(subjects.(subs{ii}));
    % iterate over regions
    for j=1:length(reg)
        % Retrieve mus, ret, wm, mask, seg, epvs
        mus = subjects.(subs{ii}).(reg{j}).mus;
        ret = subjects.(subs{ii}).(reg{j}).ret_full;
        wm = subjects.(subs{ii}).(reg{j}).mask_wm;
        mask = subjects.(subs{ii}).(reg{j}).mask;
        seg =  subjects.(subs{ii}).(reg{j}).seg;
        epvs =  subjects.(subs{ii}).(reg{j}).epvs;
        % Set the vessels and EPVS to NaN in mus, ret
        mus(seg) = NaN;
        ret(seg) = NaN;
        mus(epvs) = NaN;
        ret(epvs) = NaN;
        % Remove values above thresholds
        mus(mus > upper.('mus')) = NaN;
        ret(ret > upper.('ret')) = NaN;
        % Measure WM values
        op.(subs{ii}).(reg{j}).wm.mus = single(mus(wm));
        op.(subs{ii}).(reg{j}).wm.ret = single(ret(wm));
        % Measure GM values
        gm = logical(mask .* ~wm);
        op.(subs{ii}).(reg{j}).gm.mus = single(mus(gm));
        op.(subs{ii}).(reg{j}).gm.ret = single(ret(gm));
    end
end

%% Create Table of mean values

rows = {}; % for collecting subject/region rows
subs = fields(op);
for i = 1:length(subs)
    sub = subs{i};
    regs = fields(op.(sub));
    for j = 1:length(regs)
        % Retrieve local region
        reg = regs{j};
        %%% Initialize entry cell array
        % Default values as NaN (in case fields missing)
        % Subject, Region,
        % ret_wm_mean, ret_wm_std
        % ret_gm_mean, ret_gm_std,
        % mus_wm_mean, mus_wm_std
        % mus_gm_mean, mus_gm_std
        entry = {sub, reg, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN};
        % ret_wm
        entry{3} = mean(op.(sub).(reg).wm.ret, 'omitnan');
        entry{4} = std(op.(sub).(reg).wm.ret, 'omitnan');
        % ret_gm
        entry{5} = mean(op.(sub).(reg).gm.ret, 'omitnan');
        entry{6} = std(op.(sub).(reg).gm.ret, 'omitnan');
        % mus_wm
        entry{7} = mean(op.(sub).(reg).wm.mus, 'omitnan');
        entry{8} = std(op.(sub).(reg).wm.mus, 'omitnan');
        % mus_gm
        entry{9} = mean(op.(sub).(reg).gm.mus, 'omitnan');
        entry{10} = std(op.(sub).(reg).gm.mus, 'omitnan');
        rows = [rows; entry];
    end
end

% Convert to table and write to CSV
T = cell2table(rows, 'VariableNames', {'Subject','Region',...
        'ret_wm_mean', 'ret_wm_std',...
        'ret_gm_mean', 'ret_gm_std',...
        'mus_wm_mean', 'mus_wm_std',...
        'mus_gm_mean', 'mus_gm_std'});
tout = fullfile(stats_out,'mean_op.csv');
writetable(T, tout);
disp('Export complete: all_op_measurements_columns.csv');

%% Create table of means & std for each severity
% Measure the statistics for each group and region
% Control = CAA6 + CAA 26
% Moderate = CAA 17
% Severe = CAA 22, CAA 25

% Create struct for storing optical properties by severity
stages = struct();
%%% control (CAA6 + CAA26)
ctl_subs = {'caa6','caa26'};
[~, raw] = group_mean_std(op, ctl_subs);
stages.ctl = raw;
%%% moderate (CAA17)
stages.mod = op.caa17;
%%% severe (CAA22, CAA25)
severe_subs = {'caa22','caa25'};
[~, raw] = group_mean_std(op, severe_subs);
stages.severe = raw;

%% Violin + Box/Whisker separated by severity, region, WM/GM
% string for wm / gm
wm_gm = {'wm','gm'};
% Brain regions
regs = {'front','occip'};
% optical property
prop = {'mus','ret'};
% Title string
tstr = {'White Matter','Gray Matter'};
% Y-axis labels and limits
ylabs = {'\mu_s (mm^-^1)','Retardance (\circ)'};
ylims.('mus') = [0,35];
ylims.('ret') = [0,55];
% Flag for keeping moderate
keep_mod = false;
% Output xlsx filename with date
dateStr  = datestr(now, 'DD-mmm-YYYY');
xlsxFile = fullfile(fig_out, sprintf('stats_%s.xlsx', dateStr));

% Iterate WM/GM
for ii = 1:2
    % Iterate brain region
    for j = 1:2
        % Iterate optical properties (mus, ret)
        for k = 1:2
            fprintf('----------Starting %s %s %s----------\n',...
                    wm_gm{ii}, regs{j}, prop{k})

            %%% box/whisker plot x-labels
            if keep_mod
                if strcmp(regs{j}, 'front')
                    xticklabs = {'Control','Severe'};
                    ngroups = numel(xticklabs);
                    % colors: dark blue, vermillion
                    colors = {'#1964B0','#DB5829'};
                else
                    xticklabs = {'Control','Moderate','Severe'};
                    ngroups = numel(xticklabs);
                    % colors: dark blue, dark purple, vermillion
                    colors = {'#1964B0','#882D71','#DB5829'};
                end
            else
                xticklabs = {'Control','Severe'};
                ngroups = numel(xticklabs);
                % colors: dark blue, vermillion
                colors = {'#1964B0','#DB5829'};
            end

            %%% Place severities into cell array
            data_cell = cell(ngroups, 1);
            data_cell{1} = stages.ctl.(regs{j}).(wm_gm{ii}).(prop{k});
            if keep_mod
                if strcmp(regs{j}, 'front')
                    data_cell{2} = stages.severe.(regs{j}).(wm_gm{ii}).(prop{k});
                else
                    data_cell{2} = stages.mod.(regs{j}).(wm_gm{ii}).(prop{k});
                    data_cell{3} = stages.severe.(regs{j}).(wm_gm{ii}).(prop{k});
                end
            else
                data_cell{2} = stages.severe.(regs{j}).(wm_gm{ii}).(prop{k});
            end

            %%% Violin + BW
            yl      = ylims.(prop{k});
            bw_ttl  = strjoin({tstr{ii}, regs{j}, prop{k}});
            t = violin_box_whisker(data_cell, xticklabs, bw_ttl, yl,...
                                    ylabs{k}, hex2rgb(colors));

            %%% Save figure
            pause(0.5);
            fname = strcat('violin_box_whisker_stages_', wm_gm{ii}, '_',...
                            regs{j}, '_', prop{k},'_',dateStr);
            fout  = fullfile(fig_out, fname);
            saveas(gcf, fout, 'jpeg');
            saveas(gcf, fout, 'fig');
            exportgraphics(gcf, strcat(fout, '.svg'), 'ContentType', 'vector');
            close;

            %%% Write stats table to xlsx sheet
            % Sheet name: e.g. 'wm_front_mus' (max 31 chars, Excel limit)
            sheetName = sprintf('%s_%s_%s', wm_gm{ii}, regs{j}, prop{k});
            writetable(t, xlsxFile, 'Sheet', sheetName);
            fprintf('Stats written to sheet: %s\n', sheetName);
            fprintf('Finished %s %s %s\n', wm_gm{ii}, regs{j}, prop{k})
        end
    end
end
fprintf('\nAll stats saved to: %s\n', xlsxFile);

%% Box/Whisker by subject (White Matter, Gray Matter separate)
%{
% string for wm / gm
wm_gm = {'wm','gm'};
% Title string
tstr = {'White Matter','Gray Matter'};

% Iterate WM/GM
for ii = 1:2
    %%% Mus
    vec = struct();
    vec(1).mus = op.caa26.front.(wm_gm{ii}).mus;
    vec(2).mus = op.caa26.occip.(wm_gm{ii}).mus;
    vec(3).mus = op.caa6.front.(wm_gm{ii}).mus;
    vec(4).mus = op.caa6.occip.(wm_gm{ii}).mus;
    vec(5).mus = op.caa17.occip.(wm_gm{ii}).mus;
    vec(6).mus = op.caa25.front.(wm_gm{ii}).mus;
    vec(7).mus = op.caa25.occip.(wm_gm{ii}).mus;
    vec(8).mus = op.caa22.front.(wm_gm{ii}).mus;
    vec(9).mus = op.caa22.occip.(wm_gm{ii}).mus;
    
    %%% Retardance
    vec(1).ret = op.caa26.front.(wm_gm{ii}).ret;
    vec(2).ret = op.caa26.occip.(wm_gm{ii}).ret;
    vec(3).ret = op.caa6.front.(wm_gm{ii}).ret;
    vec(4).ret = op.caa6.occip.(wm_gm{ii}).ret;
    vec(5).ret = op.caa17.occip.(wm_gm{ii}).ret;
    vec(6).ret = op.caa25.front.(wm_gm{ii}).ret;
    vec(7).ret = op.caa25.occip.(wm_gm{ii}).ret;
    vec(8).ret = op.caa22.front.(wm_gm{ii}).ret;
    vec(9).ret = op.caa22.occip.(wm_gm{ii}).ret;
    
    %%% Create box-whisker vectors for mus and retardance
    fprintf('Creating Vectors for %s\n',wm_gm{ii})
    [mus_x, mus_y, ret_x, ret_y] = create_vectors(vec,ds);
    fprintf('Finished creating Vectors for %s\n',wm_gm{ii})
    
    %%% WM box/whisker plots
    % x-axis label
    xlab = {'CAA 26 Front', 'CAA 26 Occip', 'CAA 6 Front','CAA 6 Occip',...
            'CAA 17 Occip', 'CAA 25 Front', 'CAA 25 Occip',...
            'CAA 22 Front', 'CAA 22 Occip'};
    
    % mus - WM/GM
    figure('units','normalized','outerposition',[0 0 1 1])
    h = boxchart(single(mus_x),mus_y);
    xticks(1:9); xticklabels(xlab);
    title(strcat(tstr{ii},' \mu_s'))
    xlabel('Subject / Region'); ylabel('cm^-^1');
    set(h,{'linew'},{2}); set(gca,'FontSize',20)
    fname = strcat('box_whisker_mus_',wm_gm{ii},'.png');
    fout = fullfile(fig_out,fname);
    saveas(gcf,fout); pause(0.5); close;
    
    % ret - WM/GM
    figure('units','normalized','outerposition',[0 0 1 1])
    h = boxchart(single(ret_x),ret_y);
    xticks(1:9); xticklabels(xlab);
    title(strcat(tstr{ii},' Retardance'))
    xlabel('Subject / Region'); ylabel('Degrees');
    set(h,{'linew'},{2}); set(gca,'FontSize',20)
    fname = strcat('box_whisker_ret_',wm_gm{ii},'.png');
    fout = fullfile(fig_out,fname);
    saveas(gcf,fout); pause(0.5); close;
end
%}
%% Create vectors for Box/Whisker 
function [mus_x,mus_y,ret_x,ret_y] = create_vectors(vec, ds)
% INPUTS
%   vec (struct): optical properties
%   ds (int): down sampling factor
% OUTPUTS:
%   mus_x (vector): mus x-axis vectors
%   mus_y (vector): mus y-axis vectors
%   ret_x (vector): ret x-axis vectors
%   ret_y (vector): ret y-axis vectors

% Initialize mus_x according to size of all vectors
n_mus = zeros(length(vec),1);
n_ret = zeros(length(vec),1);
for ii = 1:length(vec)
    %%% Remove NaN from mus and ret
    vec(ii).mus = single(rmmissing(vec(ii).mus));
    vec(ii).ret = single(rmmissing(vec(ii).ret));
    
    %%% Count # samples for each vector
    % mus samples
    n_mus(ii) = length(vec(ii).mus);
    % ret samples
    n_ret(ii) = length(vec(ii).ret);
end

% Initialize x-axis offset and values
mus_tot = sum(n_mus(:));
ret_tot = sum(n_ret(:));

mus_x = zeros(mus_tot,1);
mus_y = zeros(mus_tot,1);
ret_x = zeros(ret_tot,1);
ret_y = zeros(ret_tot,1);

%%% Iterate over vectors and concatenate
% Initialize indices
idx_mus = 1;
idx_ret = 1;
for ii = 1:length(vec)
    %%% mus
    n = length(vec(ii).mus);
    % Indexing for b/w plots
    mus_x(idx_mus:idx_mus+n_mus(ii)-1) = uint8(ones(1,n).*ii);
    % Vector of values
    mus_y(idx_mus:idx_mus+n_mus(ii)-1) = [vec(ii).mus]';
    
    %%% retardance
    n = length(vec(ii).ret);
    % Indexing for b/w plots
    ret_x(idx_ret:idx_ret+n_ret(ii)-1) = uint8(ones(1,n).*ii);
    % Vector of values
    ret_y(idx_ret:idx_ret+n_ret(ii)-1) = [vec(ii).ret]';

    %%% Update indices
    idx_mus = idx_mus + n_mus(ii);
    idx_ret = idx_ret + n_ret(ii);
end

% Downsample each vector for plotting speed
mus_x = mus_x(1:ds:end);
mus_y = mus_y(1:ds:end);
ret_x = ret_x(1:ds:end);
ret_y = ret_y(1:ds:end);

%%% Remove outliers for efficiency
% mus
out_idx = isoutlier(mus_y);
mus_y = mus_y(~out_idx);
mus_x = mus_x(~out_idx);
% ret
out_idx = isoutlier(ret_y);
ret_y = ret_y(~out_idx);
ret_x = ret_x(~out_idx);
end

%% Function to calculate mean and standard deviation across different subjects
function [stats, raw] = group_mean_std(op, subids)
% GROUP_MEAN_STD calcualte mean & STD across subjects w/ severity
% INPUTS
%   op (struct): optical properties struct
%   subids (cell): subject ID to combine (all should have same severity)
% OUTPUTS:
%   stats (struct): mean & STD of mus + ret for each group. Also includes
%                   vectors of values for each region + optical property%   

%%% Initialize vectors for storing mus, ret
% frontal
front_wm_mus = [];
front_wm_ret = [];
front_gm_mus = [];
front_gm_ret = [];
% occip
occip_wm_mus = [];
occip_wm_ret = [];
occip_gm_mus = [];
occip_gm_ret = [];

% Iterate over subject IDs
for ii = 1:length(subids)
    % Combine the optical properties into a single vector across subjects
    front_wm_mus = [front_wm_mus; op.(subids{ii}).front.wm.mus];
    front_wm_ret = [front_wm_ret; op.(subids{ii}).front.wm.ret];
    front_gm_mus = [front_gm_mus; op.(subids{ii}).front.gm.mus];
    front_gm_ret = [front_gm_ret; op.(subids{ii}).front.gm.ret];
    % Combine the optical properties into a single vector across subjects
    occip_wm_mus = [occip_wm_mus; op.(subids{ii}).occip.wm.mus];
    occip_wm_ret = [occip_wm_ret; op.(subids{ii}).occip.wm.ret];
    occip_gm_mus = [occip_gm_mus; op.(subids{ii}).occip.gm.mus];
    occip_gm_ret = [occip_gm_ret; op.(subids{ii}).occip.gm.ret];
end

%%% Frontal
% WM - calculate mean + std
stats.front.wm.mus.mean = mean(front_wm_mus(:),'omitmissing');
stats.front.wm.mus.std = std(front_wm_mus(:),'omitmissing');
stats.front.wm.ret.mean = mean(front_wm_ret(:),'omitmissing');
stats.front.wm.ret.std = std(front_wm_ret(:),'omitmissing');
% GM - calculate mean + std
stats.front.gm.mus.mean = mean(front_gm_mus(:),'omitmissing');
stats.front.gm.mus.std = std(front_gm_mus(:),'omitmissing');
stats.front.gm.ret.mean = mean(front_gm_ret(:),'omitmissing');
stats.front.gm.ret.std = std(front_gm_ret(:),'omitmissing');
% Add raw vectors to stats vector
raw.front.wm.mus = front_wm_mus;
raw.front.wm.ret = front_wm_ret;
raw.front.gm.mus = front_gm_mus;
raw.front.gm.ret = front_gm_ret;

%%% Occipital
% WM - calculate mean + std
stats.occip.wm.mus.mean = mean(occip_wm_mus(:),'omitmissing');
stats.occip.wm.mus.std = std(occip_wm_mus(:),'omitmissing');
stats.occip.wm.ret.mean = mean(occip_wm_ret(:),'omitmissing');
stats.occip.wm.ret.std = std(occip_wm_ret(:),'omitmissing');
% GM - calculate mean + std
stats.occip.gm.mus.mean = mean(occip_gm_mus(:),'omitmissing');
stats.occip.gm.mus.std = std(occip_gm_mus(:),'omitmissing');
stats.occip.gm.ret.mean = mean(occip_gm_ret(:),'omitmissing');
stats.occip.gm.ret.std = std(occip_gm_ret(:),'omitmissing');
% Add raw vectors to stats vector
raw.occip.wm.mus = occip_wm_mus;
raw.occip.wm.ret = occip_wm_ret;
raw.occip.gm.mus = occip_gm_mus;
raw.occip.gm.ret = occip_gm_ret;
end

%% Function to plot box/whisker from computed values for speed
% The purpose of this is to reduce the plotting time of box/whisker when
% there are millions of data points.

function stats = compute_box_stats(x)
% COMPUTE_BOX_STATS Compute five-number summary for boxplot
% INPUTS:
%   x (vector): input data of full data set
%   stats (1x5 vector): [whisk_low, Q1, median, Q3, whisk_high]
% Handles NaNs. Expects x as a numeric vector.

% parsing input
if ~isvector(x)
    error('Input must be a vector.');
end
% Vectorize and remove NaN
x = x(:);
x = x(~isnan(x));
if isempty(x)
    error('Empty Vector. Put some numbers in there, dude.\n')
end

% Q1, median, Q3
q = prctile(x,[25 50 75]);
Q1 = q(1); M = q(2); Q3 = q(3);
IQR = Q3 - Q1;

% Whiskers: 1.5*IQR, but clipped to data min/max
whisk_low = max(min(x), Q1 - 1.5*IQR);
whisk_high = min(max(x), Q3 + 1.5*IQR);

% Combine stats into vector
stats = [whisk_low, Q1, M, Q3, whisk_high];
end

function draw_boxplots_from_stats(statsCell, varargin)
% DRAW_BOXPLOTS_FROM_STATS Draw box-and-whisker plots from precomputed stats.
% statsCell : cell array, each cell = 1x5 vector [whisk_low, Q1, median, Q3, whisk_high]
%
% Name-value pairs:
%   'GroupNames'  : cell array of tick labels (1 x nGroups) or '' (default)
%   'BoxWidth'    : scalar half-width of box (default 0.4)
%   'BoxColor'    : RGB (default [25/255 100/255 176/255])
%   'MedianColor' : RGB (default [0.85 0.34 0.16])
%   'LineWidth'   : scalar (default 1.5)
%   'ShowOutliers': logical (default false)
%   'Outliers'    : cell array of numeric vectors matching statsCell (optional)
%   'MaxOutPlot'  : max outliers to plot per group (default 500)
%   'FontName'    : string (default 'Arial')
%
% Example:
%   statsCell = { [0 1 2 3 4], [1 2 3 4 5] };
%   draw_boxplots_from_stats(statsCell, 'GroupNames', {'A','B'});

% Validate statsCell
if ~iscell(statsCell)
    error('statsCell must be a cell array.');
end
nGroups = numel(statsCell);
if nGroups==0
    error('statsCell must contain at least one group.');
end
for k = 1:nGroups
    s = statsCell{k};
    if ~(isnumeric(s) && isvector(s) && numel(s)==5)
        error('Each entry of statsCell must be a numeric 1x5 vector. Problem at index %d.', k);
    end
end

% Parse inputs
p = inputParser;
addRequired(p,'statsCell');
addParameter(p,'GroupNames','',@(v) isempty(v) || ischar(v) || isstring(v) || iscellstr(v));
addParameter(p,'YLabel','',@(v) ischar(v) || isstring(v));
addParameter(p,'ttl','',@(v) ischar(v) || isstring(v));
addParameter(p,'BoxWidth',0.4,@(v) isnumeric(v) && isscalar(v) && v>0);
addParameter(p,'BoxColor',[25/255 100/255 176/255],@(v) isnumeric(v) && numel(v)==3);
addParameter(p,'MedianColor',[0.85 0.34 0.16],@(v) isnumeric(v) && numel(v)==3);
addParameter(p,'LineWidth',1.5,@(v) isnumeric(v) && isscalar(v) && v>0);
addParameter(p,'ShowOutliers',false,@islogical);
addParameter(p,'Outliers',{},@(c) isempty(c) || (iscell(c) && numel(c)==nGroups));
addParameter(p,'MaxOutPlot',500,@(v) isnumeric(v) && isscalar(v) && v>0);
addParameter(p,'FontName','Arial',@ischar);
parse(p, statsCell, varargin{:});

groupNames = p.Results.GroupNames;
bw = p.Results.BoxWidth;
boxCol = p.Results.BoxColor;
medCol = p.Results.MedianColor;
lw = p.Results.LineWidth;
showOut = p.Results.ShowOutliers;
outliersCell = p.Results.Outliers;
maxOut = p.Results.MaxOutPlot;
fontName = p.Results.FontName;
ylab = p.Results.YLabel;
ttl = p.Results.ttl;

% Create figure/axes
scr = get(0,'ScreenSize');   % [left bottom width height]
fig = figure;
fig.Position = [scr(1), scr(2), scr(3)/2, scr(4)];   % left half
ax = gca;
hold(ax,'on');

% Set y-axis limits
tmp = cell2mat(statsCell);
ylim([min(tmp(:))-0.5,max(tmp(:))+0.5]);

% Draw each group's box+whiskers
for k = 1:nGroups
    s = statsCell{k}; % [whisk_low, Q1, median, Q3, whisk_high]
    if any(isnan(s))
        continue;
    end
    wlow = s(1); q1 = s(2); med = s(3); q3 = s(4); whigh = s(5);
    xCenter = k;

    % Box (patch) from Q1 to Q3
    px = [xCenter-bw, xCenter+bw, xCenter+bw, xCenter-bw];
    py = [q1, q1, q3, q3];
    pHandle = patch(px, py, boxCol, 'FaceAlpha', 1, 'EdgeColor', 'k', 'LineWidth', lw);

    % Whisker lines
    plot(ax, [xCenter, xCenter], [q3, whigh], 'k-', 'LineWidth', lw);
    plot(ax, [xCenter, xCenter], [q1, wlow], 'k-', 'LineWidth', lw);

    % Whisker caps
    capw = bw * 0.6;
    plot(ax, [xCenter-capw, xCenter+capw], [whigh, whigh], 'k-', 'LineWidth', lw);
    plot(ax, [xCenter-capw, xCenter+capw], [wlow, wlow], 'k-', 'LineWidth', lw);

    % Median line
    plot(ax, [xCenter-bw, xCenter+bw], [med, med], '-', 'Color', medCol, 'LineWidth', lw);
end

% Overlay outliers (if requested)
if showOut && ~isempty(outliersCell)
    for k = 1:nGroups
        outv = outliersCell{k};
        if isempty(outv), continue; end
        outv = outv(:);
        nOut = numel(outv);
        if nOut > maxOut
            idx = randsample(nOut, maxOut);
            outv = outv(idx);
        end
        scatter(ax, k + 0.02*randn(size(outv)), outv, 20, 'r', 'filled');
    end
end

% Axes formatting
xlim(ax, [0.5, nGroups+0.5]);
set(ax, 'XTick', 1:nGroups);

% Group names handling
if isempty(groupNames)
    % nothing
elseif ischar(groupNames) || (isstring(groupNames) && isscalar(groupNames))
    xlabel(ax, groupNames);
elseif iscellstr(groupNames) || isstring(groupNames)
    gn = cellstr(groupNames);
    if numel(gn) == nGroups
        set(ax, 'XTickLabel', gn);
    else
        warning('GroupNames length (%d) does not match number of groups (%d). Ignoring GroupNames.', numel(gn), nGroups);
    end
end

% Add y-axis label and title
ylabel(ylab);
title(ttl);

ax.FontName = fontName;
ax.FontSize = 30;
box(ax,'on');
hold(ax,'off');
end

