%% Measure parenchymal optical properties around EPVS and non-pathological vessels
%{
Each parenchymal voxel is assigned to its single nearest structure (WM
vessel, EPVS, or other annotated structure) using a 3D Euclidean distance
transform, then binned into 40 µm shells. One output row = one structure x
one shell, with an object_id that stays the same across shells (supports
(1 | object_id)).

Vessels: reported vessels come from the precomputed caa.(sub).(reg).seg_wm_no_epvs
(WM vessel segmentation with EPVS removed), filtered to components of at
least cfg.n_min_obj voxels. The full vessel segmentation (.seg) is used only
to keep every annotated vessel voxel out of the parenchyma: vessels not in
seg_wm_no_epvs still claim nearby parenchyma (owner class "other") but are
not reported.

Measures: scattering coefficient (mus) and retardance, in white-matter
parenchyma only (cfg.restrict_wm):
  - raw shell means (mus, ret)
  - percentage change from the subject/region WM-parenchyma median
    (mus_pct, ret_pct). Medians are computed here (WM mask, excluding all
    vessel and EPVS voxels). Because the median is constant within a
    subject/region, the mean of voxelwise % change equals the % change of
    the shell mean.

Subjects: CAA6, CAA26 (control); CAA17 (moderate, occipital only);
          CAA22, CAA25 (severe).

Data import: subjects already present in the workspace struct `caa`
(caa.(sub)) are reused; only missing subjects are loaded from disk.

Outputs: /projectnb/npbssmic/ns/CAA/parenchyma_shells/<yyyy-MM-dd_HHmmss>/
    parenchyma_shells_raw_<run>.csv      object x shell, raw mus / ret
    parenchyma_shells_pct_<run>.csv      object x shell, % change from WM median
    parenchyma_shells_<run>.mat          both tables + medians + cfg
    wm_medians_<run>.csv                 subject/region WM-parenchyma medians
    qc/<sub>_<region>_shells_on_mus.png  shell overlay on mus, slice montage
    qc/<sub>_<region>_shell_bin.nii      shell index volume
    qc/<sub>_<region>_owner_class.nii    1 vessel, 2 EPVS, 3 other

Requires on path: save_mri.
%}

clearvars -except caa swp_op; clc; close all;
% Paths resolved from this script's location, not the current folder
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end   % e.g. code run via Evaluate Selection
parentDir = fileparts(scriptDir);             % .../oct-caa
fsDir     = fullfile(parentDir, 'freesurfer');
assert(isfolder(fsDir), 'freesurfer folder not found: %s', fsDir);
addpath(genpath(fsDir));                      % freesurfer + all subfolders
addpath(parentDir);

%% Configuration
cfg.res_um    = 20;            % isotropic voxel size (µm)
cfg.edges_um  = 0:40:520;      % shells [0,40), [40,80), ..., [480,520]
cfg.n_min_obj = 50;            % min voxels for a vessel or EPVS object
cfg.n_min_bin = 25;            % min parenchymal voxels per object x shell (flag only)
cfg.restrict_wm = true;        % measure white-matter parenchyma only
cfg.regions   = {'front', 'occip'};   % struct fields treated as regions
cfg.data_dir  = '/projectnb/npbssmic/ns/CAA/';
cfg.mus_upper = 25;            % raw mus bound (flag only: mus_ok)
cfg.ret_upper = 45;            % raw retardance bound (flag only: ret_ok)

% QC
cfg.save_qc     = true;        % shell / owner-class NIfTIs + overlay PNGs
cfg.qc_n_slices = 6;           % slices (along dim 3) in each overlay montage
cfg.qc_alpha    = 0.45;        % shell overlay opacity

% file: path relative to data_dir (CAA17 is stored under occip/)
cfg.subjects = struct( ...
    'id',       {'caa6',            'caa26',             'caa17',                 'caa22',             'caa25'}, ...
    'severity', {'control',         'control',           'moderate',              'severe',            'severe'}, ...
    'file',     {'caa6/caa6.mat',   'caa26/caa26.mat',   'caa17/occip/caa17.mat', 'caa22/caa22.mat',   'caa25/caa25.mat'});

% Output: one date/time-stamped subfolder per run
cfg.out_root = fullfile(cfg.data_dir, 'parenchyma_shells');
run_id  = string(datetime('now', 'Format', 'yyyy-MM-dd_HHmmss'));
out_dir = fullfile(cfg.out_root, run_id);
qc_dir  = fullfile(out_dir, 'qc');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
if cfg.save_qc && ~exist(qc_dir, 'dir'), mkdir(qc_dir); end
fprintf('Output folder: %s\n', out_dir);

%% Import only subjects not already in the workspace
if ~exist('caa', 'var') || ~isstruct(caa), caa = struct(); end
for s = 1:numel(cfg.subjects)
    sub = cfg.subjects(s).id;
    if isfield(caa, sub) && ~isempty(caa.(sub))
        fprintf('%s already in workspace, not reloading\n', sub);
        continue
    end
    f = fullfile(cfg.data_dir, cfg.subjects(s).file);
    fprintf('Loading %s from %s\n', sub, f);
    tmp = load(f, sub);
    caa.(sub) = tmp.(sub);
    clear tmp
end

%% Main loop
allT = {};
medRows = {};
for s = 1:numel(cfg.subjects)
    sub = cfg.subjects(s).id;
    sev = cfg.subjects(s).severity;
    S = caa.(sub);

    % Only treat known region fields as regions
    regions = intersect(fieldnames(S), cfg.regions, 'stable');
    if isempty(regions)
        warning('%s: no region fields found. Fields present: %s', ...
                sub, strjoin(fieldnames(S), ', '));
        continue
    end

    for r = 1:numel(regions)
        loc = regions{r};
        R = S.(loc);
        fprintf('  Processing %s %s\n', sub, loc);

        mus = R.mus;
        if isfield(R, 'ret'), ret = R.ret; else, ret = R.ret_full; end
        ves_seg = R.seg_wm_no_epvs;      % reported vessel segmentation
        seg     = R.seg;                 % all vessels: excluded from parenchyma only
        if isfield(R, 'epvs'), epvs = R.epvs; else, epvs = []; end
        wm = logical(R.mask_wm);
        clear R

        [T, qc, med] = measure_shells(mus, ret, ves_seg, seg, epvs, wm, cfg);
        clear ret ves_seg seg epvs wm

        medRows{end+1} = table(string(sub), string(sev), string(loc), ...
            med.mus, med.ret, med.n_vox, ...
            'VariableNames', {'subject','severity','region', ...
                              'wm_median_mus','wm_median_ret','n_vox_median'}); %#ok<SAGROW>
        fprintf('    WM parenchyma median: mus %.3f, ret %.3f (n = %d)\n', ...
                med.mus, med.ret, med.n_vox);

        if cfg.save_qc && ~isempty(qc)
            tag = fullfile(qc_dir, sub + "_" + string(loc));
            vox_mm = cfg.res_um * [1 1 1] / 1000;
            save_mri(qc.shell,       char(tag + "_shell_bin.nii"),   vox_mm, 'uchar', 0);
            save_mri(qc.owner_class, char(tag + "_owner_class.nii"), vox_mm, 'uchar', 0);
            save_shell_overlay(mus, qc, cfg, tag + "_shells_on_mus.png", ...
                               sprintf('%s %s (%s)', sub, loc, sev));
        end
        clear mus qc

        if isempty(T)
            warning('%s %s: no rows produced', sub, loc);
            continue
        end

        n = height(T);
        T.subject   = repmat(string(sub), n, 1);
        T.severity  = repmat(string(sev), n, 1);
        T.region    = repmat(string(loc), n, 1);
        T.object_id = T.subject + "_" + T.region + "_" + T.class + "_" + string(T.obj);
        T.wm_median_mus = repmat(med.mus, n, 1);
        T.wm_median_ret = repmat(med.ret, n, 1);
        allT{end+1} = T; %#ok<SAGROW>
        fprintf('  Finished %s %s: %d object x shell rows\n', sub, loc, n);
    end
    clear S
end

if isempty(allT)
    error('No data produced for any subject/region.');
end
shells  = vertcat(allT{:});
medians = vertcat(medRows{:});

%% Raw and percentage-change tables
shells.mus_ok = shells.mus <= cfg.mus_upper;
shells.ret_ok = shells.ret <= cfg.ret_upper;

id_vars   = {'subject','severity','region','object_id','obj','class', ...
             'd_inner_um','d_outer_um','n_vox','obj_vox','obj_diam_um', ...
             'enough_voxels','mus_ok','ret_ok'};

shells_raw = shells(:, [id_vars, {'mus','ret'}]);

shells_pct = shells(:, [id_vars, {'wm_median_mus','wm_median_ret'}]);
shells_pct.mus_pct = 100 * (shells.mus ./ shells.wm_median_mus - 1);
shells_pct.ret_pct = 100 * (shells.ret ./ shells.wm_median_ret - 1);

writetable(shells_raw, fullfile(out_dir, "parenchyma_shells_raw_" + run_id + ".csv"));
writetable(shells_pct, fullfile(out_dir, "parenchyma_shells_pct_" + run_id + ".csv"));
writetable(medians,    fullfile(out_dir, "wm_medians_" + run_id + ".csv"));
save(fullfile(out_dir, "parenchyma_shells_" + run_id + ".mat"), ...
     'shells_raw', 'shells_pct', 'medians', 'cfg', '-v7.3');
fprintf('Saved raw and %% change tables to %s\n', out_dir);

%% ------------------------------------------------------------------------
function [T, qc, med] = measure_shells(mus, ret, ves_seg, seg, epvs, wm, cfg)
% Assign each parenchymal voxel to its nearest structure and 40 µm shell,
% then average mus and retardance per structure x shell.
%
% ves_seg : reported vessel segmentation (seg_wm_no_epvs)
% seg     : full vessel segmentation, used only to exclude every annotated
%           vessel voxel from the parenchyma
%
% Label map:  1..nV        reported WM vessels (seg_wm_no_epvs, >= n_min_obj)
%             nV+1..nV+nE  EPVS (>= n_min_obj)
%             nV+nE+1      all other annotated voxels (vessels outside
%                          seg_wm_no_epvs, small fragments): they claim
%                          nearby parenchyma but are not reported

T = table(); qc = [];
med = struct('mus', NaN, 'ret', NaN, 'n_vox', 0);
res = cfg.res_um;
if isempty(epvs), epvs = false(size(ves_seg)); end
assert(isequal(size(mus), size(ret), size(ves_seg), size(seg), size(epvs), size(wm)), ...
       'Input volumes have mismatched sizes');
ves_seg = logical(ves_seg);  seg = logical(seg);
epvs    = logical(epvs);     wm  = logical(wm);

% Everything annotated as vessel or EPVS is non-parenchymal
annot = seg | ves_seg | epvs;

% WM-parenchyma median (all WM parenchyma, not only voxels within 520 µm)
pm = wm & ~annot & isfinite(mus) & isfinite(ret);
med.n_vox = nnz(pm);
if med.n_vox
    med.mus = median(double(mus(pm)));
    med.ret = median(double(ret(pm)));
end
clear pm

% Safety check: seg_wm_no_epvs should not overlap EPVS
n_ov = nnz(ves_seg & epvs);
if n_ov
    warning('seg_wm_no_epvs shares %d voxels with EPVS; assigning them to EPVS', n_ov);
    ves_seg = ves_seg & ~epvs;
end

% Minimum object size
ves  = keep_large(ves_seg, cfg.n_min_obj);
epvs = keep_large(epvs,    cfg.n_min_obj);
other = annot & ~ves & ~epvs;
fprintf('    vessels: %d voxels kept of %d in seg_wm_no_epvs (min size %d)\n', ...
        nnz(ves), nnz(ves_seg), cfg.n_min_obj);

[Lv, nV] = bwlabeln(ves,  26);  Lv = uint32(Lv);
[Le, nE] = bwlabeln(epvs, 26);  Le = uint32(Le);
if nV + nE == 0, return; end
nL = nV + nE + 1;

L = zeros(size(ves), 'uint32');
L(other) = nL;
L(ves)   = Lv(ves);
L(epvs)  = Le(epvs) + nV;
struct_mask = L > 0;               % == annot

% Parenchyma only
mus(struct_mask) = NaN;
ret(struct_mask) = NaN;

% Restrict measured parenchyma to white matter. Distances are still
% computed through all tissue; only voxels outside WM are dropped.
if cfg.restrict_wm
    mus(~wm) = NaN;
    ret(~wm) = NaN;
end

% 3D distance (voxel centre to nearest structure voxel centre) + owner
[D, IDX] = bwdist(struct_mask);
D     = D * res;
owner = L(IDX);
clear IDX

nB  = numel(cfg.edges_um) - 1;
bin = uint8(fillmissing(discretize(D, cfg.edges_um), 'constant', 0));
ok  = D > 0 & bin > 0 & ~isnan(mus) & ~isnan(ret);
clear D

% Means per object x shell
sz  = [nL, nB];
idx = [double(owner(ok)), double(bin(ok))];
nvx = accumarray(idx, 1, sz);
mmu = accumarray(idx, double(mus(ok)), sz) ./ nvx;
mrt = accumarray(idx, double(ret(ok)), sz) ./ nvx;

% Object descriptors (for size-matching or a diameter covariate)
obj_vox = accumarray(double(L(struct_mask)), 1, [nL 1]);
din = zeros(nL, 1);
if nV
    Dv = bwdist(~ves);
    din(1:nV) = accumarray(double(Lv(ves)), double(Dv(ves)), [nV 1], @max);
    clear Dv
end
if nE
    De = bwdist(~epvs);
    din(nV + (1:nE)) = accumarray(double(Le(epvs)), double(De(epvs)), [nE 1], @max);
    clear De
end
obj_diam_um = 2 * din * res;   % max inscribed diameter (approximate)

% Long-format table: reported objects only
nR = nV + nE;
[obj, b] = ndgrid(1:nR, 1:nB);
obj = obj(:);  b = b(:);
lin  = sub2ind(sz, obj, b);
keep = nvx(lin) > 0;
obj = obj(keep);  b = b(keep);  lin = lin(keep);

cls = repmat("vessel", numel(obj), 1);
cls(obj > nV) = "EPVS";
e = cfg.edges_um(:);

T = table(obj, cls, e(b), e(b + 1), nvx(lin), mmu(lin), mrt(lin), ...
          obj_vox(obj), obj_diam_um(obj), nvx(lin) >= cfg.n_min_bin, ...
    'VariableNames', {'obj','class','d_inner_um','d_outer_um','n_vox', ...
                      'mus','ret','obj_vox','obj_diam_um','enough_voxels'});

% QC volumes: shell index, owning class, and the structure masks
oc = zeros(nL, 1, 'uint8');
oc(1:nV) = 1;  oc(nV + (1:nE)) = 2;  oc(nL) = 3;
qc.shell       = zeros(size(ves), 'uint8');
qc.shell(ok)   = bin(ok);
qc.owner_class = zeros(size(ves), 'uint8');
qc.owner_class(ok) = oc(owner(ok));
qc.ves   = ves;
qc.epvs  = epvs;
qc.other = other;
qc.wm    = wm;
end

%% ------------------------------------------------------------------------
function save_shell_overlay(mus, qc, cfg, fpng, ttl)
% Montage of slices (dim 3) with measured shells over the raw mus volume and
% structure outlines: EPVS blue, reported WM vessels orange, other white.

zc = find(squeeze(any(any(qc.shell > 0, 1), 2)));
if isempty(zc)
    warning('%s: no shell voxels, overlay skipped', ttl);
    return
end
k  = min(cfg.qc_n_slices, numel(zc));
zs = unique(zc(round(linspace(0.1, 0.9, k) * (numel(zc) - 1)) + 1));

% Grey-scale limits from WM parenchyma
par = qc.wm & ~(qc.ves | qc.epvs | qc.other) & isfinite(mus);
v = double(mus(par));
if numel(v) > 1e6, v = v(randperm(numel(v), 1e6)); end
if isempty(v), lim = double([min(mus(:)) max(mus(:))]); else, lim = prctile(v, [1 99]); end
if ~(lim(2) > lim(1)), lim = lim(1) + [0 1]; end

edges = cfg.edges_um;
cmap  = turbo(numel(edges) - 1);
cE = [0 0.45 0.74];  cV = [0.85 0.33 0.10];  cO = [1 1 1];

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1800 1100]);
tl  = tiledlayout(fig, 'flow', 'TileSpacing', 'compact', 'Padding', 'compact');
for i = 1:numel(zs)
    z  = zs(i);
    ax = nexttile(tl);
    % mus as truecolor so the axes colormap is free for the shell colorbar
    g = rescale(double(mus(:,:,z)), 'InputMin', lim(1), 'InputMax', lim(2));
    g(~isfinite(g)) = 0;
    image(ax, repmat(g, 1, 1, 3));
    axis(ax, 'image', 'off');  hold(ax, 'on');

    sh = double(qc.shell(:,:,z));
    image(ax, ind2rgb(max(sh, 1), cmap), 'AlphaData', cfg.qc_alpha * (sh > 0));
    visboundaries(ax, qc.other(:,:,z), 'Color', cO, 'LineWidth', 0.5, 'EnhanceVisibility', false);
    visboundaries(ax, qc.ves(:,:,z),   'Color', cV, 'LineWidth', 0.8, 'EnhanceVisibility', false);
    visboundaries(ax, qc.epvs(:,:,z),  'Color', cE, 'LineWidth', 0.8, 'EnhanceVisibility', false);

    colormap(ax, cmap);
    ax.CLim = edges([1 end]);
    title(ax, sprintf('slice %d', z));
end
cb = colorbar(ax);
cb.Layout.Tile   = 'east';
cb.Ticks         = edges(1:2:end);
cb.Label.String  = 'Distance to nearest structure (\mum)';
title(tl, {ttl, 'Outlines: EPVS (blue), WM vessel (orange), other annotated (white)'}, ...
      'Interpreter', 'none');
exportgraphics(fig, fpng, 'Resolution', 150);
close(fig);
end

%% ------------------------------------------------------------------------
function seg_parsed = keep_large(seg, nmin)
% Keep 26-connected components with at least nmin voxels
CC = bwconncomp(seg, 26);
sizes = cellfun(@numel, CC.PixelIdxList);
seg_parsed = false(size(seg));
seg_parsed(vertcat(CC.PixelIdxList{sizes >= nmin})) = true;
end