%% vessel_epvs_fiber_angles.m
% Spherical-coordinate angles of vessels and EPVS, sampled every SAMPLE_UM along their own path, and their
% en-face angle to the as-PSOCT optic axis. Control subjects (CAA26, CAA6), frontal and occipital white matter.
%
% Frame: spherical coordinates. Axes are axial (a vessel has no direction).
%   z          through-plane axis (dim 3, serial-section direction); the en-face (coronal) plane is dims 1-2
%   theta      polar angle between the sample axis and z, [0, 90] deg:
%              0 = straight through the en-face plane, 90 = lying in it (theta = 90 - inclination)
%   phi_struct azimuth of the sample axis's en-face (xy) projection, [0, 180) deg, in the optic-axis
%              convention (ORIENT_ZERO_AXIS, ORIENT_CCW), so it is directly comparable with the optic axis
%   phi_oa     optic-axis angle around the sample (doubled-angle circular mean), [0, 180) deg
%   dphi       axial difference between phi_struct and phi_oa, [0, 90] deg
%   phi_norm   axial difference between phi_struct and the en-face cortical normal, [0, 90] deg
%              (0 = radial, 90 = tangential): a block-independent frame, used for maps combined across subjects
%              (phi_struct itself is in each block's image frame, which differs between blocks)
% In-plane angles become ill-defined as theta -> 0 (the xy projection shrinks): theta < THETA_SHADE_DEG is
% shaded in the maps and left out of the phi violins (supplementary versions keep every sample).
% Random 3-D orientations have p(theta) = sin(theta): map theta bins have equal cos(theta) width (equal area
% on the sphere), so random orientations give a flat map; the theta violins overlay the sin(theta) density.
%
% Samples
%   Each piece (watershed branch x class) of vessel_orientation_isosurface.m is parametrised by geodesic
%   distance inside its own mask from one end (double sweep: the farthest voxel from the farthest voxel),
%   so curved vessels are followed. Pieces larger than MAX_BOX_VOX fall back to the straight principal axis.
%   Bins of SAMPLE_UM along that path; a remainder >= MIN_LAST_UM is its own sample, a shorter one joins the
%   last. Pieces shorter than MIN_PIECE_UM give no sample.
%   Sample axis: principal axis of sum(w u u') over its interior voxels (>= INTERIOR_VOX deep in the piece;
%   thinner pieces: their deepest voxels), u = voxel axis (AXIS_SOURCE), w = tube coherence.
%   Axis coherence (per sample) = (l1 - l2) / (l1 + l2); whole-piece coherence is reported only.
%   Optic axis: eligible voxels (WM, outside every vessel / EPVS, retardance >= floor) <= SHELL_MAX_UM from
%   the sample's class mask whose nearest voxel of that class is in the sample (vessels and EPVS each get
%   their own shell; a vessel inside an EPVS sees the EPVS as uncovered shell). shell_cover = eligible /
%   all non-class voxels of that shell (outside tissue, GM, other structures, low retardance = uncovered).
% Weights: every sample counts once; maps combined across subjects weight each subject equally.
% Null (type 2 maps, dphi statistics): phi_oa shuffled across samples of the same volume and class.
% CIs: BLOCK_UM blocks resampled within volume. n = 2 subjects: CIs describe these specimens only.
%
%   RUN_STAGE = 'all'     : compute, save samples.mat + CSVs, figures, tables
%   RUN_STAGE = 'figures' : figures and tables from SAMPLES_MAT
%   TEST_MODE = true      : quick run on a random subset of pieces (TEST_N_PIECES per class and volume) and,
%                           optionally, only TEST_VOLUMES; fewer bootstrap / shuffle repeats; output in TEST_*.
%                           All vessels / EPVS still mask the tissue and claim their shell voxels, so each
%                           selected piece gets exactly the samples and values a full run would give it.

clearvars -except caa*
close all; clc;

%% 0. Config ---------------------------------------------------------------
RUN_STAGE   = 'all';
SAMPLES_MAT = '';                 % for 'figures': samples.mat of a previous run

SUBJECTS    = {'CAA26','CAA6'};
REGIONS     = {'front','occip'};
REG_LABEL   = struct('front', 'Frontal', 'occip', 'Occipital');
CLS_LAB     = {'Vessel','EPVS'};
CLS_COLOR   = [0.80 0.20 0.15; 0.15 0.45 0.80];

VOX_UM  = 20;                     % isotropic
ISO_DIR = '/projectnb/npbssmic/ns/CAA/figures/orientation/vessel_isosurface/20261203_010303/';
ROOT    = '/projectnb/npbssmic/ns/CAA/';
AXIS_SOURCE = 'piece';            % voxel axis: 'piece' (own-piece tensor) | 'voxel' (unconstrained)

ORIENT_UNITS     = 'deg';
ORIENT_ZERO_AXIS = 'dim2';        % must match vessel_orientation_isosurface.m
ORIENT_CCW       = false;

RET_FLOOR_PCTL = 10;              % optic-axis reliability floor: percentile of pooled control WM retardance, per region
RET_SAMPLE     = 2e6;

% sampling along each piece
SAMPLE_UM     = 100;              % sample length along the path
MIN_LAST_UM   = 50;               % remainder >= this is its own sample, else it joins the last sample
MIN_PIECE_UM  = 100;              % shorter pieces give no sample (path length incl. one voxel)
MAX_BOX_VOX   = 2e8;              % larger piece bounding boxes: straight principal-axis coordinate instead
INTERIOR_VOX  = 2;                % axis voxels at least this deep inside the piece (bwdist units)
COUNT_BRANCHES = true;            % skeleton branch points per piece (QC: pieces should be unbranched)

% validity per sample
MIN_AXIS_VOX    = 3;              % interior voxels with an axis
MIN_AXIS_COH    = 0.5;            % (l1 - l2) / (l1 + l2) of the sample's tensor; 0.5 ~ +-54 deg spread
SHELL_MAX_UM    = 100;            % optic-axis voxels within this distance of the surface
MIN_OA_VOX      = 10;             % eligible optic-axis voxels
MIN_SHELL_COVER = 0.3;            % eligible / all shell voxels
THETA_SHADE_DEG = 45;             % in-plane angles (phi_struct, dphi, phi_norm) shaded / excluded below this

% cortical frame (for phi_norm)
NORMAL_SIGMA_UM    = 100;
NORMAL_MIN_INPLANE = 0.5;         % en-face fraction of the normal needed for phi_norm

% figures and statistics
N_THETA_BINS  = 6;                % equal-area theta bins: edges acos(1 - k / N)
PHI_STEP_DEG  = 15;               % phi_struct bins (0-180)
DPHI_STEP_DEG = 10;               % dphi / phi_norm bins (0-90)
VIOLIN_BW_DEG = 2;                % Gaussian kernel SD (reflected at the range ends; wrapped for phi_struct)
N_SHUFFLE     = 100;
MIN_EXP_COUNT = 5;                % obs / expected cells with fewer expected samples are blank
PERP_DEG      = 60;
MIN_ROWS      = 20;
BLOCK_UM      = 1200;
N_BOOT        = 500;
FONT          = 11;

% test mode (quick check of the pipeline and figures)
TEST_MODE     = false;
TEST_N_PIECES = 300;              % random pieces per class and volume (among pieces spanning >= MIN_PIECE_UM)
TEST_VOLUMES  = {};               % e.g. {'CAA26 Occipital'}; empty = all four volumes
TEST_N_BOOT   = 100;
TEST_N_SHUFFLE = 20;
if TEST_MODE
    N_BOOT = TEST_N_BOOT; N_SHUFFLE = TEST_N_SHUFFLE; TAG = 'TEST_';
    fprintf('TEST MODE: %d pieces per class and volume, N_BOOT %d, N_SHUFFLE %d.\n', TEST_N_PIECES, N_BOOT, N_SHUFFLE);
else
    TAG = '';
end

if strcmp(RUN_STAGE, 'figures')
    assert(isfile(SAMPLES_MAT), 'Set SAMPLES_MAT to the samples.mat of a previous run.');
    OUT_DIR = fullfile(fileparts(SAMPLES_MAT), ['redraw_' datestr(now, 'yyyymmdd_HHMMSS')]);
else
    assert(isfolder(ISO_DIR), 'Set ISO_DIR to a vessel_orientation_isosurface.m output folder.');
    OUT_DIR = fullfile(ROOT, 'figures/orientation/vessel_epvs_fiber_angles', [TAG datestr(now, 'yyyymmdd_HHMMSS')]);
end
if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end
rng(1);
set(groot, 'defaultAxesFontSize', FONT, 'defaultTextFontSize', FONT);

prm = struct('vox', VOX_UM, 'units', ORIENT_UNITS, 'zeroAxis', ORIENT_ZERO_AXIS, 'ccw', ORIENT_CCW, ...
    'axisSource', AXIS_SOURCE, 'sampleUm', SAMPLE_UM, 'minLastUm', MIN_LAST_UM, 'minPieceUm', MIN_PIECE_UM, ...
    'maxBoxVox', MAX_BOX_VOX, 'interiorVox', INTERIOR_VOX, 'countBranches', COUNT_BRANCHES, ...
    'minAxisVox', MIN_AXIS_VOX, 'minAxisCoh', MIN_AXIS_COH, 'shellMaxUm', SHELL_MAX_UM, 'minOAVox', MIN_OA_VOX, ...
    'minCover', MIN_SHELL_COVER, 'thetaShade', THETA_SHADE_DEG, 'normalSigma', NORMAL_SIGMA_UM, ...
    'normalMinIn', NORMAL_MIN_INPLANE, 'block', BLOCK_UM, 'retFloorPctl', RET_FLOOR_PCTL, ...
    'testMode', TEST_MODE, 'testNPieces', TEST_N_PIECES);

VOL = struct('sub', {}, 'reg', {}, 'name', {});
for s = 1:numel(SUBJECTS)
    for r = 1:numel(REGIONS)
        VOL(end+1) = struct('sub', SUBJECTS{s}, 'reg', REGIONS{r}, ...
            'name', sprintf('%s %s', SUBJECTS{s}, REG_LABEL.(REGIONS{r}))); %#ok<SAGROW>
    end
end
nV = numel(VOL);

%% 1. Compute (or load) ------------------------------------------------------
if strcmp(RUN_STAGE, 'all')
    MAT_PATH = struct('caa6', 'caa6/caa6.mat', 'caa17', 'caa17/occip/caa17.mat', 'caa22', 'caa22/caa22.mat', ...
                      'caa25', 'caa25/caa25.mat', 'caa26', 'caa26/caa26.mat');
    if exist('caa', 'var') && isstruct(caa), fprintf('Using caa from workspace.\n'); else, caa = struct(); end
    for s = 1:numel(SUBJECTS)
        key = regexprep(lower(SUBJECTS{s}), '[^a-z0-9]', '');
        have = ~isempty(fieldnames(caa)) && any(strcmp(regexprep(lower(fieldnames(caa)), '[^a-z0-9]', ''), key));
        if ~have
            if exist(key, 'var') && isstruct(eval(key))
                fprintf('Using %s from workspace.\n', key); caa.(key) = eval(key);
            else
                fprintf('Loading %s\n', upper(key));
                tmp = load(fullfile(ROOT, MAT_PATH.(key)), key); caa.(key) = tmp.(key); clear tmp
            end
        end
    end

    % retardance floor (pooled control WM outside vessels / EPVS, per region)
    retFloor = struct();
    for r = 1:numel(REGIONS)
        reg = REGIONS{r}; vals = [];
        for s = 1:numel(SUBJECTS)
            Vt = get_vol(caa, SUBJECTS{s}, reg);
            m = logical(Vt.mask_wm);
            if isfield(Vt, 'seg'), m = m & ~logical(Vt.seg); end
            if isfield(Vt, 'epvs'), m = m & ~logical(Vt.epvs); end
            idx = find(m); clear m
            if numel(idx) > RET_SAMPLE, idx = idx(randperm(numel(idx), RET_SAMPLE)); end
            rv = double(Vt.ret_full(idx)); vals = [vals; rv(isfinite(rv))]; %#ok<AGROW>
            clear Vt idx rv
        end
        if RET_FLOOR_PCTL > 0, retFloor.(reg) = prctile(vals, RET_FLOOR_PCTL); else, retFloor.(reg) = -Inf; end
        fprintf('%s retardance floor (p%g of control WM): %.4g\n', reg, RET_FLOOR_PCTL, retFloor.(reg));
    end

    T = table(); PT = table();
    for v = 1:nV
        if TEST_MODE && ~isempty(TEST_VOLUMES) && ~any(strcmpi(TEST_VOLUMES, VOL(v).name))
            fprintf('\n%s: skipped (TEST_VOLUMES)\n', VOL(v).name); continue
        end
        base = sprintf('%s_%s', VOL(v).sub, VOL(v).reg);
        fprintf('\n%s\n', VOL(v).name); tV = tic;
        S_ = load(fullfile(ISO_DIR, base, [base '_tensor_voxel.mat']), 'TV');
        [Sv, Pv] = sample_volume(get_vol(caa, VOL(v).sub, VOL(v).reg), S_.TV, prm, retFloor.(VOL(v).reg));
        clear S_
        Sv = [table(repmat(string(VOL(v).sub), height(Sv), 1), repmat(string(VOL(v).reg), height(Sv), 1), ...
            repmat(v, height(Sv), 1), 'VariableNames', {'subject','region','vol'}), Sv];
        Pv = [table(repmat(string(VOL(v).sub), height(Pv), 1), repmat(string(VOL(v).reg), height(Pv), 1), ...
            'VariableNames', {'subject','region'}), Pv];
        T = [T; Sv]; PT = [PT; Pv]; %#ok<AGROW>
        fprintf('  [%5.0f s] pieces %d (with samples %d) | samples %d | axis valid %d | dphi valid %d\n', toc(tV), ...
            height(Pv), nnz(Pv.n_samples > 0), height(Sv), nnz(Sv.valid_axis), nnz(Sv.valid_dphi));
    end
    save(fullfile(OUT_DIR, 'samples.mat'), 'T', 'PT', 'retFloor', 'prm', 'VOL', '-v7.3');
    writetable(T, fullfile(OUT_DIR, 'samples.csv'));
    writetable(PT, fullfile(OUT_DIR, 'pieces.csv'));
else
    R_ = load(SAMPLES_MAT, 'T', 'PT', 'retFloor', 'prm', 'VOL');
    assert(isequal({R_.VOL.name}, {VOL.name}), 'SUBJECTS/REGIONS differ from the saved run.');
    T = R_.T; PT = R_.PT; retFloor = R_.retFloor; prm = R_.prm; clear R_
    fprintf('Loaded %s\n', SAMPLES_MAT);
end

%% 2. Figures -----------------------------------------------------------------------
SPH = sprintf(['Spherical coordinates: \\theta = angle from the through-plane axis z (0° = straight through ' ...
    'the en-face plane, 90° = in it); \\phi = en-face azimuth']);
shade = prm.thetaShade;
TH_EDGES   = acosd(1 - (0:N_THETA_BINS) / N_THETA_BINS);       % equal-area theta bins
PHI_EDGES  = 0:PHI_STEP_DEG:180;
DPHI_EDGES = 0:DPHI_STEP_DEG:90;
VEDGE90 = 0:0.25:90; VEDGE180 = 0:0.5:180;
vopt = struct('VOL', VOL, 'clsCol', CLS_COLOR, 'clsLab', {CLS_LAB}, 'bw', VIOLIN_BW_DEG, 'nShuffle', N_SHUFFLE, ...
    'font', FONT, 'sph', SPH, 'outDir', OUT_DIR, 'minRows', MIN_ROWS);

% theta (all samples with a valid axis); reference: sin(theta) density of random 3-D orientations
o = vopt; o.var = 'theta'; o.base = T.valid_axis; o.keep = o.base; o.edges = VEDGE90; o.mode = 'reflect';
o.ref = 'sin'; o.ylab = '\theta (deg)'; o.ylim = [0 97]; o.ytick = 0:15:90; o.shade = shade;
o.title = sprintf('\\theta per sample (dashed: random 3-D orientation, p(\\theta) = sin\\theta; shaded: \\theta < %g°)', shade);
o.file = 'Fig1_theta_violins';
V1 = violin_figure(T, o);

% phi_struct (theta >= shade); reference: uniform
o = vopt; o.var = 'phi_struct'; o.base = T.valid_axis; o.keep = o.base & T.theta >= shade; o.edges = VEDGE180;
o.mode = 'wrap'; o.ref = 'uniform'; o.ylab = '\phi_{struct}, en-face azimuth (deg, image frame)'; o.ylim = [0 190];
o.ytick = 0:30:180; o.shade = [];
o.title = sprintf('\\phi_{struct} per sample, \\theta \\geq %g° (dashed: uniform)', shade);
o.file = 'Fig2_phi_struct_violins';
V2 = violin_figure(T, o);
o.keep = o.base; o.title = '\phi_{struct} per sample, all \theta (supplementary)'; o.file = 'FigS2_phi_struct_violins_all';
V2s = violin_figure(T, o);

% dphi (theta >= shade); reference: phi_oa shuffled across samples
o = vopt; o.var = 'dphi'; o.base = T.valid_dphi; o.keep = o.base & T.theta >= shade; o.edges = VEDGE90;
o.mode = 'reflect'; o.ref = 'null'; o.ylab = '\Delta\phi = \phi_{struct} vs optic axis (deg)'; o.ylim = [0 97];
o.ytick = 0:15:90; o.shade = [];
o.title = sprintf('\\Delta\\phi per sample, \\theta \\geq %g° (dashed: optic axis shuffled across samples)', shade);
o.file = 'Fig3_dphi_violins';
V3 = violin_figure(T, o);
o.keep = o.base; o.title = '\Delta\phi per sample, all \theta (supplementary)'; o.file = 'FigS3_dphi_violins_all';
V3s = violin_figure(T, o);

VIO = [V1; V2; V2s; V3; V3s];
writetable(VIO, fullfile(OUT_DIR, 'violins.csv'));

% heatmaps
hopt = struct('VOL', VOL, 'subj', {SUBJECTS}, 'regs', {REGIONS}, 'regLab', REG_LABEL, 'clsLab', {CLS_LAB}, ...
    'thEdges', TH_EDGES, 'phiEdges', PHI_EDGES, 'dphiEdges', DPHI_EDGES, 'shade', shade, ...
    'nShuffle', N_SHUFFLE, 'minExp', MIN_EXP_COUNT, 'minRows', MIN_ROWS, 'sph', SPH, 'outDir', OUT_DIR);
HM = table();
for c = 1:2
    HM = [HM; heat_type1(T, c, hopt); heat_type2(T, c, hopt)]; %#ok<AGROW>
end
writetable(HM, fullfile(OUT_DIR, 'heatmaps.csv'));

%% 3. Tables ------------------------------------------------------------------------
% summary per volume x class with block-bootstrap CIs
M_SUM = {'median_theta','frac_theta_lt30','frac_theta_gt60','median_phi_norm','frac_phi_norm_gt60', ...
         'median_dphi','frac_dphi_gt_perp'};
REF   = [60; 1 - cosd(30); cosd(60); 45; 1/3; 45; (90 - PERP_DEG) / 90];   % random 3-D orientation
fSum = @(X) sum_metrics(X, PERP_DEG, MIN_ROWS);
cols = {'theta','phi_norm','dphi','phi_struct','phi_oa','valid_axis','valid_dphi','inplane_ok','block'};
SUM = table(); REPS = cell(nV, 2);
for v = 1:nV
    for c = 1:2
        X = T(T.vol == v & T.cls == c, cols);
        [pt, lo, hi, REPS{v, c}] = boot_metrics(X, fSum, N_BOOT);
        % shuffled-optic-axis null for the dphi rows
        d = X.valid_dphi & X.inplane_ok; nl = nan(2, 1);
        if nnz(d) >= MIN_ROWS
            ps = X.phi_struct(d); po = X.phi_oa(d); n = numel(ps); a = zeros(N_SHUFFLE, 2);
            for k = 1:N_SHUFFLE
                dn = axial_diff_deg(po(randperm(n)), ps); a(k, :) = [median(dn), mean(dn > PERP_DEG)];
            end
            nl = mean(a, 1)';
        end
        nullv = [nan(5, 1); nl];
        SUM = [SUM; table(repmat(string(VOL(v).sub), 7, 1), repmat(string(VOL(v).reg), 7, 1), ...
            repmat(string(CLS_LAB{c}), 7, 1), string(M_SUM(:)), pt, lo, hi, REF, nullv, ...
            'VariableNames', {'subject','region','class','metric','pt','lo','hi','random_orientation','shuffled_null'})]; %#ok<AGROW>
    end
end
writetable(SUM, fullfile(OUT_DIR, 'summary.csv'));

% frontal - occipital within subject (volumes resampled independently)
CON = table();
for s = 1:numel(SUBJECTS)
    vf = find(strcmp({VOL.sub}, SUBJECTS{s}) & strcmp({VOL.reg}, 'front'));
    vo = find(strcmp({VOL.sub}, SUBJECTS{s}) & strcmp({VOL.reg}, 'occip'));
    if isempty(vf) || isempty(vo), continue; end
    for c = 1:2
        pf = SUM.pt(SUM.subject == SUBJECTS{s} & SUM.region == "front" & SUM.class == CLS_LAB{c});
        po = SUM.pt(SUM.subject == SUBJECTS{s} & SUM.region == "occip" & SUM.class == CLS_LAB{c});
        dd = REPS{vf, c} - REPS{vo, c};
        CON = [CON; table(repmat(string(SUBJECTS{s}), 7, 1), repmat(string(CLS_LAB{c}), 7, 1), string(M_SUM(:)), ...
            pf, po, pf - po, prctile(dd, 2.5, 2), prctile(dd, 97.5, 2), ...
            'VariableNames', {'subject','class','metric','front','occip','diff','diff_lo','diff_hi'})]; %#ok<AGROW>
    end
end
if height(CON) > 0
    [g, ~] = findgroups(CON(:, {'class','metric'}));
    rep = splitapply(@(lo, hi) numel(lo) > 1 && (all(lo > 0) || all(hi < 0)), CON.diff_lo, CON.diff_hi, g);
    CON.replicated = rep(g);
end
writetable(CON, fullfile(OUT_DIR, 'region_contrast.csv'));

% exclusions per volume and class (sequential: axis count, axis coherence, optic-axis count, coverage)
EXC = table();
for v = 1:nV
    for c = 1:2
        P = PT(PT.subject == VOL(v).sub & PT.region == VOL(v).reg & PT.cls == c, :);
        X = T(T.vol == v & T.cls == c, :);
        aN = X.n_axis_vox >= prm.minAxisVox; aC = aN & X.axis_coh >= prm.minAxisCoh;
        oN = aC & X.n_oa_vox >= prm.minOAVox; oC = oN & X.shell_cover >= prm.minCover;
        EXC = [EXC; table(string(VOL(v).sub), string(VOL(v).reg), string(CLS_LAB{c}), height(P), ...
            nnz(P.n_samples == 0), nnz(P.path_straight), nnz(P.n_branchpoints > 0), nnz(P.n_components > 1), ...
            height(X), nnz(~aN), nnz(aN & ~aC), nnz(aC & ~oN), nnz(oN & ~oC), nnz(oC), ...
            nnz(X.valid_axis & X.theta < prm.thetaShade), nnz(X.n_components > 1), ...
            median(X.axis_coh, 'omitnan'), median(X.shell_cover(aC), 'omitnan'), ...
            'VariableNames', {'subject','region','class','n_pieces','pieces_too_short','pieces_straight_fallback', ...
            'pieces_branched','pieces_disconnected','n_samples','excl_axis_vox','excl_axis_coh','excl_oa_vox', ...
            'excl_shell_cover','valid_dphi','axis_valid_theta_lt_shade','samples_multi_component', ...
            'median_axis_coh','median_shell_cover'})]; %#ok<AGROW>
    end
end
writetable(EXC, fullfile(OUT_DIR, 'exclusions.csv'));
disp(EXC); disp(SUM);

fid = fopen(fullfile(OUT_DIR, 'README.txt'), 'w');
fprintf(fid, ['vessel_epvs_fiber_angles.m, %s. Angles of vessel / EPVS samples in spherical coordinates (axial).\n' ...
    'theta: angle between the sample axis and z (through-plane, dim 3), 0 = through the en-face plane, 90 = in it. ' ...
    'phi_struct: en-face azimuth, optic-axis convention (zero %s, ccw %d), image frame. phi_oa: doubled-angle ' ...
    'circular mean of optic-axis voxels <= %g um from the sample''s class mask (nearest class voxel in the sample; ' ...
    'WM, outside vessels / EPVS, retardance >= p%g of control WM). dphi = |phi_struct - phi_oa| (axial, 0-90). ' ...
    'phi_norm = |phi_struct - en-face cortical normal| (0 radial, 90 tangential).\n' ...
    'Samples: %g um bins of geodesic path length inside each piece (double sweep from one end; pieces with bounding ' ...
    'box > %g voxels: straight principal axis); remainder >= %g um is its own sample; pieces < %g um give none. ' ...
    'Sample axis: principal axis of sum(w u u'') over interior voxels (>= %g voxels deep, or the deepest); valid: ' ...
    '>= %d axis voxels and coherence >= %g. dphi valid: also >= %d optic-axis voxels and shell cover >= %g.\n' ...
    'theta < %g: in-plane angles shaded in maps, excluded from the main phi violins (FigS*: all samples). Maps: ' ...
    'equal-area theta bins (edges %s deg), each sample counted once, combined maps weight subjects equally. ' ...
    'Type 1: theta x phi_struct per volume (image frame), theta x phi_norm per volume and combined. Type 2: ' ...
    'theta x dphi and log2(observed / expected), expected = phi_oa shuffled across samples of the same volume and ' ...
    'class (%d shuffles); cells with < %g expected samples blank. CIs: %g um blocks resampled within volume ' ...
    '(%d). n = 2 subjects: CIs describe these specimens only.%s\n'], datestr(now), prm.zeroAxis, prm.ccw, ...
    prm.shellMaxUm, prm.retFloorPctl, prm.sampleUm, prm.maxBoxVox, prm.minLastUm, prm.minPieceUm, ...
    prm.interiorVox, prm.minAxisVox, prm.minAxisCoh, prm.minOAVox, prm.minCover, prm.thetaShade, ...
    mat2str(round(TH_EDGES, 1)), N_SHUFFLE, MIN_EXP_COUNT, prm.block, N_BOOT, test_note(prm));
fclose(fid);
fprintf('Done. Output: %s\n', OUT_DIR);

%% ========================= Local functions ==================================

% ---- per-volume sampling ----

function [S, P] = sample_volume(V, TV, prm, floorB)
    szFull = size(V.mask_wm); if numel(szFull) < 3, szFull(3) = 1; end
    assert(isequal(double(TV.meta.size(:)'), szFull), 'tensor_voxel.mat size %s does not match the volume %s.', ...
        mat2str(TV.meta.size), mat2str(szFull));
    if isfield(V, 'mask'), tisF = logical(V.mask); else, tisF = true(szFull); end
    [r1, r2, r3] = bbox_ranges(tisF, 1);
    tis = tisF(r1, r2, r3); clear tisF
    wm  = logical(V.mask_wm(r1, r2, r3)) & tis;
    sz  = size(wm); if numel(sz) < 3, sz(3) = 1; end
    off = [r1(1) r2(1) r3(1)] - 1;
    th  = single(rad2deg(decode_orient(V.orient(r1, r2, r3), prm.units, wm)));     % optic axis, deg [0, 180)
    ret = single(V.ret_full(r1, r2, r3));

    % structure voxels (full-volume subscripts in SR.sub; cropped in sc)
    SR = struct_rows(TV);
    sc = SR.sub - off;
    inb = all(sc >= 1, 2) & sc(:, 1) <= sz(1) & sc(:, 2) <= sz(2) & sc(:, 3) <= sz(3);
    if ~all(inb)
        warning('%d structure voxels outside the tissue bounding box dropped.', nnz(~inb));
        SR = sr_subset(SR, inb); sc = sc(inb, :);
    end
    nSR = size(sc, 1);
    li = sub2ind(sz, sc(:, 1), sc(:, 2), sc(:, 3));
    comb = false(sz); comb(li) = true;
    clsVol = zeros(sz, 'uint8'); clsVol(li) = SR.cls;
    rowS = zeros(sz, 'uint32'); rowS(li) = 1:nSR;
    elig = wm & ~comb & isfinite(th) & isfinite(ret) & ret >= floorB; clear ret comb
    if strcmp(prm.axisSource, 'piece'), axS = SR.axP; cohS = SR.cohP; else, axS = SR.axV; cohS = SR.cohV; end
    uS = axS ./ vecnorm(axS, 2, 2); wS = min(max(cohS, 0), 1); wS(~isfinite(wS)) = 0;

    % ---- pieces: path coordinate, interior voxels, samples ----
    pid = SR.piece; okP = isfinite(pid) & pid >= 1;
    rowsP = find(okP); [uP, ~, gP] = unique(pid(okP)); nP = numel(uP);
    members = accumarray(gP, rowsP, [nP 1], @(v) {v});
    % test mode: random subset of pieces per class among those whose bounding box spans >= minPieceUm.
    % Unselected pieces stay in every mask (tissue exclusion, nearest-structure assignment) but get no samples.
    selP = true(nP, 1);
    if prm.testMode
        clsPre = accumarray(gP, SR.cls(rowsP), [nP 1], @max, 0);
        ext = zeros(nP, 3);
        for d = 1:3
            ext(:, d) = accumarray(gP, sc(rowsP, d), [nP 1], @max, 0) - accumarray(gP, sc(rowsP, d), [nP 1], @min, 0) + 1;
        end
        span = vecnorm(ext, 2, 2) * prm.vox; selP(:) = false;
        for c = 1:2
            cand = find(clsPre == c & span >= prm.minPieceUm);
            cand = cand(randperm(numel(cand), min(numel(cand), prm.testNPieces)));
            selP(cand) = true;
        end
        fprintf('  test mode: %d of %d pieces (vessel %d, EPVS %d)\n', nnz(selP), nP, ...
            nnz(selP & clsPre == 1), nnz(selP & clsPre == 2));
    end
    pieceOfRow = zeros(nSR, 1); pieceOfRow(rowsP) = gP;
    sampOfRow = zeros(nSR, 1); intRow = false(nSR, 1); dvRow = nan(nSR, 1);
    pLen = nan(nP, 1); pComp = zeros(nP, 1); pMain = nan(nP, 1); pBranch = nan(nP, 1);
    pStraight = false(nP, 1); pNs = zeros(nP, 1); pCls = zeros(nP, 1); pNvox = zeros(nP, 1);
    Ps = cell(nP, 1); nS = 0; binU = prm.sampleUm; vox = prm.vox;
    tP = tic;
    for i = 1:nP
        rr = members{i}; X3 = sc(rr, :); pNvox(i) = numel(rr); pCls(i) = max(SR.cls(rr));
        if ~selP(i), continue; end
        lo = min(X3, [], 1) - 1; bs = max(X3, [], 1) + 1 - lo + 1;
        bl = sub2ind(bs, X3(:, 1) - lo(1) + 1, X3(:, 2) - lo(2) + 1, X3(:, 3) - lo(3) + 1);
        if prod(bs) <= prm.maxBoxVox
            M = false(bs); M(bl) = true;
            CC = bwconncomp(M, 26); pComp(i) = CC.NumObjects;
            [~, big] = max(cellfun(@numel, CC.PixelIdxList));
            ML = false(bs); ML(CC.PixelIdxList{big}) = true;
            inL = ML(bl); pMain(i) = mean(inL);
            % geodesic double sweep: from any voxel to the farthest one (an end), then from that end
            g1 = bwdistgeodesic(ML, CC.PixelIdxList{big}(1), 'quasi-euclidean');
            [~, a] = max(g1(CC.PixelIdxList{big})); clear g1
            g2 = bwdistgeodesic(ML, CC.PixelIdxList{big}(a), 'quasi-euclidean');
            s = double(g2(bl)) * vox; s(~inL | ~isfinite(s)) = NaN; clear g2
            dIn = bwdist(~M); dv = double(dIn(bl)); clear dIn
            if prm.countBranches
                sk = bwskel(ML); pBranch(i) = nnz(bwmorph3(sk, 'branchpoints')); clear sk
            end
            clear M ML CC
        else
            % very large piece: straight principal axis, interior from the full-volume structure mask
            pStraight(i) = true; pComp(i) = NaN; pMain(i) = NaN;
            Xc = X3 - mean(X3, 1); [~, ~, Vp] = svd(Xc, 'econ');
            s = (Xc * Vp(:, 1)) * vox; s = s - min(s);
            dv = inf(numel(rr), 1);       % treat all as interior (large pieces are thick)
        end
        intRow(rr) = dv >= min(prm.interiorVox, max(dv));        % piece level (whole-piece coherence)
        dvRow(rr) = dv;
        len = max(s) + vox; pLen(i) = len;
        if ~(len >= prm.minPieceUm), continue; end
        nFull = max(1, floor(len / binU)); remU = len - nFull * binU;
        nB = nFull + (remU >= prm.minLastUm);
        k = min(floor(s / binU), nB - 1);                       % 0-based sample index along the path
        ok = isfinite(k);
        sampOfRow(rr(ok)) = nS + k(ok) + 1;
        % connected components of each sample (a branch or a fold inside one sample gives > 1)
        nc = zeros(nB, 1);
        for b = 1:nB
            Xb = X3(ok & k == b - 1, :); if isempty(Xb), continue; end
            lb = min(Xb, [], 1); bb = max(Xb, [], 1) - lb + 1;
            Mb = false(bb); Mb(sub2ind(bb, Xb(:, 1) - lb(1) + 1, Xb(:, 2) - lb(2) + 1, Xb(:, 3) - lb(3) + 1)) = true;
            cb = bwconncomp(Mb, 26); nc(b) = cb.NumObjects;
        end
        hiU = (1:nB)' * binU; hiU(end) = len;
        Ps{i} = [repmat(uP(i), nB, 1), (1:nB)', repmat(nB, nB, 1), (0:nB - 1)' * binU, hiU, nc, repmat(i, nB, 1)];
        pNs(i) = nB; nS = nS + nB;
        if mod(i, 2000) == 0, fprintf('    pieces %d / %d (%.0f s)\n', i, nP, toc(tP)); end
    end
    Pm = vertcat(Ps{:}); clear Ps
    if isempty(Pm), Pm = zeros(0, 7); end

    % whole-piece axis coherence (reported only)
    [~, pCoh] = weighted_axis(max(pieceOfRow, 1), uS, wS, intRow & pieceOfRow > 0, nP, prm.minAxisVox);

    % ---- per-sample axis ----
    sm = sampOfRow > 0; r_ = find(sm); gs = sampOfRow(sm);
    nVox = accumarray(gs, 1, [nS 1]);
    cen = zeros(nS, 3);
    for d = 1:3, cen(:, d) = accumarray(gs, SR.sub(r_, d), [nS 1]) ./ max(nVox, 1); end      % full-volume voxels
    % interior voxels per sample: >= interiorVox deep, or the sample's deepest voxels if it is thinner
    dvS = dvRow(r_); mxS = accumarray(gs, dvS, [nS 1], @max, 0);
    intS = dvS >= min(prm.interiorVox, mxS(gs));
    [e1, coh, nAx] = weighted_axis(gs, uS(r_, :), wS(r_), intS, nS, prm.minAxisVox);
    bad = any(~isfinite(e1), 2);
    theta = acosd(min(1, abs(e1(:, 3)))); theta(bad) = NaN;                               % 0 = along z
    phiS = rad2deg(display_to_conv(atan2(-e1(:, 1), e1(:, 2)), prm.zeroAxis, prm.ccw)); phiS(bad) = NaN;
    cls = accumarray(gs, SR.cls(r_), [nS 1], @max, 0);

    % ---- per-sample optic axis: shell around the sample's own class ----
    Cs = zeros(nS, 1); Ss = Cs; Ns = Cs; Nsh = Cs;
    dMax = prm.shellMaxUm / prm.vox;
    for c = 1:2
        Mc = clsVol == c; if ~any(Mc(:)), continue; end
        [D, I] = bwdist(Mc); clear Mc
        L = find(D > 0 & D <= dMax); clear D
        sh = sampOfRow(rowS(I(L))); clear I
        k = sh > 0; L = L(k); sh = sh(k);
        Nsh = Nsh + accumarray(sh, 1, [nS 1]);
        e = elig(L); se = sh(e); t2 = 2 * deg2rad(double(th(L(e))));
        Cs = Cs + accumarray(se, cos(t2), [nS 1]); Ss = Ss + accumarray(se, sin(t2), [nS 1]);
        Ns = Ns + accumarray(se, 1, [nS 1]);
        clear L sh e se t2
    end
    clear clsVol rowS elig th
    phiOA = mod(0.5 * atan2d(Ss, Cs), 180); phiOA(Ns == 0) = NaN;
    Roa = hypot(Cs, Ss) ./ max(Ns, 1); Roa(Ns == 0) = NaN;
    cover = Ns ./ max(Nsh, 1);
    dphi = axial_diff_deg(phiOA, phiS);

    % ---- cortical frame at the sample centroid ----
    cc = min(max(round(cen - off), 1), sz); okc = nVox > 0;
    phiN = nan(nS, 1); nIn = nan(nS, 1); depth = nan(nS, 1);
    gm = tis & ~wm; clear tis wm
    if any(gm(:)) && any(okc)
        Dg = single(bwdist(gm)) * prm.vox; clear gm
        Dgs = imgaussfilt3(Dg, prm.normalSigma / prm.vox);
        g = grad_at(Dgs, cc(okc, 1), cc(okc, 2), cc(okc, 3)); clear Dgs
        n = g ./ vecnorm(g, 2, 2);
        nIn(okc) = hypot(n(:, 1), n(:, 2));
        phiN(okc) = rad2deg(display_to_conv(atan2(-n(:, 1), n(:, 2)), prm.zeroAxis, prm.ccw));
        depth(okc) = double(Dg(sub2ind(sz, cc(okc, 1), cc(okc, 2), cc(okc, 3)))); clear Dg
    else
        warning('No gray matter in the tissue mask: phi_norm and depth are NaN.');
    end
    phiNorm = axial_diff_deg(phiS, phiN); phiNorm(~(nIn >= prm.normalMinIn)) = NaN;

    Bv = max(1, round(prm.block / prm.vox)); nBk = ceil(szFull / Bv);
    cb_ = min(max(round(cen), 1), szFull);
    block = sub2ind(nBk, ceil(cb_(:, 1) / Bv), ceil(cb_(:, 2) / Bv), ceil(cb_(:, 3) / Bv));

    ip = Pm(:, 7);
    S = table(Pm(:, 1), cls, Pm(:, 2), Pm(:, 3), pLen(ip), pCoh(ip), Pm(:, 4), Pm(:, 5), Pm(:, 6), ...
        cen(:, 1), cen(:, 2), cen(:, 3), block, depth, nVox, nAx, coh, theta, 90 - theta, phiS, ...
        Ns, Nsh, cover, phiOA, Roa, dphi, phiN, nIn, phiNorm, ...
        'VariableNames', {'piece_id','cls','sample','n_samples_piece','piece_len_um','piece_axis_coh', ...
        's_lo_um','s_hi_um','n_components','cen_dim1','cen_dim2','cen_dim3','block','depth_um','n_vox', ...
        'n_axis_vox','axis_coh','theta','inclination','phi_struct','n_oa_vox','n_shell_vox','shell_cover', ...
        'phi_oa','R_oa','dphi','phi_normal','normal_inplane','phi_norm'});
    S.valid_axis = S.n_axis_vox >= prm.minAxisVox & S.axis_coh >= prm.minAxisCoh & isfinite(S.theta);
    S.valid_oa   = S.n_oa_vox >= prm.minOAVox & S.shell_cover >= prm.minCover & isfinite(S.phi_oa);
    S.valid_dphi = S.valid_axis & S.valid_oa & isfinite(S.dphi);
    S.inplane_ok = S.theta >= prm.thetaShade;

    P = table(uP, pCls, pNvox, pLen, pCoh, pComp, pMain, pBranch, pStraight, pNs, ...
        'VariableNames', {'piece_id','cls','n_vox','length_um','axis_coh','n_components','frac_main_component', ...
        'n_branchpoints','path_straight','n_samples'});
    P = P(selP, :);                         % test mode: the sampled subset only
end

function s = test_note(prm)
    if isfield(prm, 'testMode') && prm.testMode
        s = sprintf(['\nTEST MODE: %d random pieces per class and volume (spanning >= %g um); every vessel / EPVS ' ...
            'still masks tissue and claims its shell. Not for reporting.'], prm.testNPieces, prm.minPieceUm);
    else
        s = '';
    end
end

function SR = sr_subset(SR, m)
    f = fieldnames(SR);
    for k = 1:numel(f), SR.(f{k}) = SR.(f{k})(m, :); end
end

function SR = struct_rows(TV)
    F = {'vessel','epvs'};
    SR = struct('sub', zeros(0, 3), 'cls', zeros(0, 1), 'axP', zeros(0, 3), 'cohP', zeros(0, 1), ...
        'axV', zeros(0, 3), 'cohV', zeros(0, 1), 'piece', zeros(0, 1));
    for c = 1:2
        if ~isfield(TV, F{c}), continue; end
        E = TV.(F{c}); n = numel(E.idx);
        SR.sub = [SR.sub; double(E.sub)]; SR.cls = [SR.cls; c * ones(n, 1)];
        SR.axP = [SR.axP; double(E.axis_piece)]; SR.cohP = [SR.cohP; double(E.tube_coh_piece)];
        SR.axV = [SR.axV; double(E.axis)];       SR.cohV = [SR.cohV; double(E.tube_coh)];
        SR.piece = [SR.piece; double(E.piece_id)];
    end
end

function [e1, coh, n] = weighted_axis(p, u, w, sel, nP, minN)
    % per-group principal axis of sum(w u u'); coh = (l1 - l2) / (l1 + l2)
    sel = sel & all(isfinite(u), 2) & isfinite(w) & w > 0;
    pairs = [1 1; 1 2; 1 3; 2 2; 2 3; 3 3]; Jv = zeros(nP, 6);
    for k = 1:6, Jv(:, k) = accumarray(p(sel), w(sel) .* u(sel, pairs(k, 1)) .* u(sel, pairs(k, 2)), [nP 1]); end
    n = accumarray(p(sel), 1, [nP 1]);
    e1 = nan(nP, 3); coh = nan(nP, 1); h = find(n >= minN);
    if ~isempty(h)
        [e, lam] = orient_axis(Jv(h, :));
        e1(h, :) = e; coh(h) = (lam(:, 1) - lam(:, 2)) ./ (lam(:, 1) + lam(:, 2) + eps);
    end
end

function [e1, lam] = orient_axis(Jv)
    n = size(Jv, 1); e1 = nan(n, 3); lam = nan(n, 3);
    for i = 1:n
        J = [Jv(i,1) Jv(i,2) Jv(i,3); Jv(i,2) Jv(i,4) Jv(i,5); Jv(i,3) Jv(i,5) Jv(i,6)];
        [Ve, Lm] = eig(J); [l, o] = sort(diag(Lm), 'descend');
        e1(i, :) = Ve(:, o(1))'; lam(i, :) = l' / max(sum(l), eps);
    end
end

% ---- statistics ----

function m = sum_metrics(X, perp, minRows)
    m = nan(7, 1);
    a = X.valid_axis;
    if nnz(a) >= minRows
        t = X.theta(a); m(1) = median(t); m(2) = mean(t < 30); m(3) = mean(t > 60);
    end
    p = a & X.inplane_ok & isfinite(X.phi_norm);
    if nnz(p) >= minRows, m(4) = median(X.phi_norm(p)); m(5) = mean(X.phi_norm(p) > 60); end
    d = X.valid_dphi & X.inplane_ok;
    if nnz(d) >= minRows, m(6) = median(X.dphi(d)); m(7) = mean(X.dphi(d) > perp); end
end

function [pt, lo, hi, reps] = boot_metrics(X, f, nBoot)
    pt = f(X); reps = nan(numel(pt), nBoot);
    if height(X) == 0, lo = pt; hi = pt; return; end
    [~, ~, g] = unique(X.block); cells = accumarray(g, (1:height(X))', [], @(v) {v}); nU = numel(cells);
    for b = 1:nBoot
        pick = cells(randi(nU, nU, 1)); reps(:, b) = f(X(vertcat(pick{:}), :));
    end
    lo = prctile(reps, 2.5, 2); hi = prctile(reps, 97.5, 2);
end

% ---- violins ----

function F = violin_figure(T, o)
    % one axes: volumes (subject x region) on x, vessel (left) and EPVS (right) side by side, never pooled
    VOL = o.VOL; nV = numel(VOL); subj = unique({VOL.sub}, 'stable');
    xr = @(s, r) (s - 1) * 2.6 + r; DX = [-0.21 0.21]; HW = 0.19;
    ctr = (o.edges(1:end-1) + o.edges(2:end)) / 2;
    D = {}; R = {}; xs = []; cols = []; meta = zeros(0, 3); nEx = [];
    for v = 1:nV
        s = find(strcmp(subj, VOL(v).sub)); r = 1 + strcmp(VOL(v).reg, 'occip');
        for c = 1:2
            m0 = T.vol == v & T.cls == c & o.base; m = m0 & o.keep;
            d = T.(o.var)(m);
            switch o.ref
                case 'sin',     ref = sind(ctr) * pi / 180;
                case 'uniform', ref = ones(size(ctr)) / (o.edges(end) - o.edges(1));
                case 'null'
                    ps = T.phi_struct(m); po = T.phi_oa(m); n = numel(ps); dn = zeros(n, o.nShuffle);
                    for k = 1:o.nShuffle, dn(:, k) = axial_diff_deg(po(randperm(n)), ps); end
                    [~, ref] = kde1(dn(:), o.edges, o.bw, o.mode);
                    if n < 2, ref = []; end
                otherwise, ref = [];
            end
            D{end+1} = d; R{end+1} = ref; xs(end+1) = xr(s, r) + DX(c); cols(end+1, :) = o.clsCol(c, :); %#ok<AGROW>
            meta(end+1, :) = [v c nnz(m0)]; nEx(end+1) = nnz(m0 & ~o.keep); %#ok<AGROW>
        end
    end
    f = figure('Color', 'w', 'Position', [60 60 1150 520]);
    ax = axes(f); hold(ax, 'on'); box(ax, 'off');
    if ~isempty(o.shade)
        patch(ax, [0.3 xr(numel(subj), 2) + 0.7 * [1 1] 0.3], [0 0 o.shade o.shade], [0.85 0.85 0.85], ...
            'FaceAlpha', 0.5, 'EdgeColor', 'none');
    end
    yTop = o.ylim(2) - 0.035 * diff(o.ylim);
    st = violin_panel(ax, D, R, xs, cols, o.edges, o.bw, o.mode, HW, yTop);
    for i = 1:numel(xs)
        if nEx(i) > 0
            text(ax, xs(i), yTop - 0.045 * diff(o.ylim), sprintf('-%s', compact_n(nEx(i))), ...
                'HorizontalAlignment', 'center', 'FontSize', 7, 'Color', [0.55 0.55 0.55]);
        end
    end
    xt = []; xl = {};
    for v = 1:nV
        s = find(strcmp(subj, VOL(v).sub)); r = 1 + strcmp(VOL(v).reg, 'occip');
        xt(end+1) = xr(s, r); xl{end+1} = sprintf('%s\\newline%s', VOL(v).sub, regname(VOL(v).reg)); %#ok<AGROW>
    end
    [xt, o_] = sort(xt); xl = xl(o_);
    set(ax, 'XTick', xt, 'XTickLabel', xl, 'YTick', o.ytick); ylim(ax, o.ylim); xlim(ax, [0.3 xr(numel(subj), 2) + 0.7]);
    ylabel(ax, o.ylab);
    hl = gobjects(3, 1);
    hl(1) = patch(ax, nan, nan, o.clsCol(1, :), 'FaceAlpha', 0.55); hl(2) = patch(ax, nan, nan, o.clsCol(2, :), 'FaceAlpha', 0.55);
    hl(3) = plot(ax, nan, nan, '--', 'Color', [0.35 0.35 0.35]);
    legend(ax, hl, {o.clsLab{1}, o.clsLab{2}, 'Reference'}, 'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off');
    title(ax, {o.title, sprintf('{\\fontsize{%d}%s. Numbers: samples (grey: excluded by \\theta)}', o.font - 2, o.sph)});
    save_fig(f, o.outDir, o.file);
    F = table(repmat(string(o.file), numel(xs), 1), string({VOL(meta(:, 1)).sub})', string({VOL(meta(:, 1)).reg})', ...
        string(o.clsLab(meta(:, 2)))', repmat(string(o.var), numel(xs), 1), st(:, 1), nEx(:), st(:, 2), st(:, 3), st(:, 4), ...
        'VariableNames', {'figure','subject','region','class','variable','n','n_excluded','q25','median','q75'});
end

function st = violin_panel(ax, D, R, xs, cols, edges, bw, mode, hw, yLab)
    n = numel(D); dens = cell(n, 1); mx = 0;
    for i = 1:n
        [ctr, dens{i}] = kde1(D{i}, edges, bw, mode);
        if numel(D{i}) >= 2, mx = max(mx, max(dens{i})); end
        if ~isempty(R{i}), mx = max(mx, max(R{i})); end
    end
    if mx == 0, mx = 1; end
    st = nan(n, 4);
    for i = 1:n
        if ~isempty(R{i})
            w = hw / mx * R{i};
            plot(ax, xs(i) - w, ctr, '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 0.7);
            plot(ax, xs(i) + w, ctr, '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 0.7);
        end
        d = D{i}(isfinite(D{i}));
        st(i, 1) = numel(d);
        if numel(d) < 2, continue; end
        w = hw / mx * dens{i}; keep = w > 1e-3 * max(w); a = find(keep, 1); b = find(keep, 1, 'last');
        y = ctr(a:b); w = w(a:b);
        fill(ax, [xs(i) - w, fliplr(xs(i) + w)], [y, fliplr(y)], cols(i, :), 'FaceAlpha', 0.55, ...
            'EdgeColor', 0.6 * cols(i, :), 'LineWidth', 0.8);
        q = prctile(d, [25 50 75]);
        plot(ax, [xs(i) xs(i)], q([1 3]), 'k-', 'LineWidth', 3);
        plot(ax, xs(i), q(2), 'o', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'MarkerSize', 5);
        text(ax, xs(i), yLab, compact_n(numel(d)), 'HorizontalAlignment', 'center', 'FontSize', 8, ...
            'Color', [0.3 0.3 0.3]);
        st(i, 2:4) = q;
    end
end

function [ctr, dens] = kde1(x, edges, bw, mode)
    % Gaussian kernel density (per degree) on bin centres; reflected at the ends or wrapped (axial 0-180)
    ctr = (edges(1:end-1) + edges(2:end)) / 2; dx = edges(2) - edges(1); nb = numel(ctr);
    x = x(isfinite(x)); dens = zeros(1, nb);
    if isempty(x), return; end
    if strcmp(mode, 'wrap'), x = mod(x, edges(end)); end
    p = histcounts(min(max(x, edges(1)), edges(end)), edges); p = p / sum(p);
    sg = bw / dx; K = min(ceil(4 * sg), nb - 1); ker = exp(-0.5 * ((-K:K) / sg) .^ 2); ker = ker / sum(ker);
    if strcmp(mode, 'wrap'), pr = [p(end-K+1:end), p, p(1:K)];
    else, pr = [fliplr(p(1:K)), p, fliplr(p(end-K+1:end))]; end
    sm = conv(pr, ker, 'same'); dens = sm(K+1:K+nb) / dx;
end

% ---- heatmaps ----

function H = heat_type1(T, c, o)
    % theta x phi_struct per volume (image frame); theta x phi_norm per volume and combined per region
    [cols, colLab] = map_columns(o);
    f = figure('Color', 'w', 'Position', [40 40 1750 640]);
    tl = tiledlayout(f, 2, numel(cols), 'TileSpacing', 'compact', 'Padding', 'compact');
    H = table(); nTh = numel(o.thEdges) - 1;
    VAR = {'phi_struct', 'phi_norm'}; XE = {o.phiEdges, o.dphiEdges};
    XL = {'\phi_{struct} (deg, image frame)', '\phi_{norm} (deg; 0 radial, 90 tangential)'};
    for q = 1:2
        Ms = cell(1, numel(cols)); mx = 0;
        for j = 1:numel(cols)
            vv = cols{j}; if q == 1 && numel(vv) > 1, continue; end
            [Ms{j}, nn] = combined_prob(T, vv, c, VAR{q}, XE{q}, o, []);
            if ~isempty(Ms{j}), mx = max(mx, max(Ms{j}(:))); H = [H; heat_rows(Ms{j}, [], [], o.thEdges, XE{q}, ...
                    colLab{j}, o.clsLab{c}, sprintf('type1_theta_x_%s', VAR{q}), nn)]; end %#ok<AGROW>
        end
        for j = 1:numel(cols)
            ax = nexttile(tl, (q - 1) * numel(cols) + j);
            if isempty(Ms{j})
                axis(ax, 'off');
                if q == 1 && numel(cols{j}) > 1
                    text(ax, 0.5, 0.5, {'not combined:', 'image frames differ', 'between blocks'}, ...
                        'HorizontalAlignment', 'center', 'Units', 'normalized', 'Color', [0.4 0.4 0.4]);
                end
                continue
            end
            draw_heat(ax, 100 * Ms{j}, XE{q}, nTh, [0 100 * mx], parula(256), o.shade);
            title(ax, colLab{j}); xlabel(ax, XL{q}); if j == 1, ylabel(ax, '\theta (deg; equal-area bins)'); end
            if j == numel(cols), cb = colorbar(ax); cb.Label.String = '% of samples'; end
        end
    end
    nb1 = nTh * (numel(o.phiEdges) - 1); nb2 = nTh * (numel(o.dphiEdges) - 1);
    title(tl, {sprintf('%s: 3-D orientation (random orientation: %.2f%% per bin, top; %.2f%%, bottom; shaded: \\theta < %g°)', ...
        o.clsLab{c}, 100 / nb1, 100 / nb2, o.shade), o.sph});
    save_fig(f, o.outDir, sprintf('Fig4_type1_orientation_%s', lower(o.clsLab{c})));
end

function H = heat_type2(T, c, o)
    % theta x dphi (fraction of samples) and log2(observed / expected), expected = optic axis shuffled
    [cols, colLab] = map_columns(o);
    f = figure('Color', 'w', 'Position', [40 40 1750 640]);
    tl = tiledlayout(f, 2, numel(cols), 'TileSpacing', 'compact', 'Padding', 'compact');
    H = table(); nTh = numel(o.thEdges) - 1;
    Ms = cell(1, numel(cols)); Es = Ms; Ec = Ms; mx = 0;
    for j = 1:numel(cols)
        [Ms{j}, nn, Es{j}, Ec{j}] = combined_prob(T, cols{j}, c, 'dphi', o.dphiEdges, o, 'null');
        if isempty(Ms{j}), continue; end
        mx = max(mx, max(Ms{j}(:)));
        H = [H; heat_rows(Ms{j}, Es{j}, Ec{j}, o.thEdges, o.dphiEdges, colLab{j}, o.clsLab{c}, ...
            'type2_theta_x_dphi', nn)]; %#ok<AGROW>
    end
    cm = div_map(256);
    for j = 1:numel(cols)
        for q = 1:2
            ax = nexttile(tl, (q - 1) * numel(cols) + j);
            if isempty(Ms{j}), axis(ax, 'off'); continue; end
            if q == 1
                draw_heat(ax, 100 * Ms{j}, o.dphiEdges, nTh, [0 100 * mx], parula(256), o.shade);
                title(ax, colLab{j});
                if j == numel(cols), cb = colorbar(ax); cb.Label.String = '% of samples'; end
            else
                Rr = log2(Ms{j} ./ Es{j}); Rr(Ec{j} < o.minExp | ~isfinite(Rr)) = NaN;
                draw_heat(ax, Rr, o.dphiEdges, nTh, [-1 1], cm, o.shade);
                if j == numel(cols), cb = colorbar(ax); cb.Label.String = 'log_2(observed / shuffled)'; end
            end
            xlabel(ax, '\Delta\phi to optic axis (deg)'); if j == 1, ylabel(ax, '\theta (deg; equal-area bins)'); end
        end
    end
    title(tl, {sprintf(['%s: orientation relative to the optic axis (top: samples; bottom: vs optic axis shuffled ' ...
        'across samples, blank: < %g expected; shaded: \\theta < %g°)'], o.clsLab{c}, o.minExp, o.shade), o.sph});
    save_fig(f, o.outDir, sprintf('Fig5_type2_vs_optic_axis_%s', lower(o.clsLab{c})));
end

function [cols, lab] = map_columns(o)
    % frontal volumes, frontal combined, occipital volumes, occipital combined
    cols = {}; lab = {};
    for r = 1:numel(o.regs)
        vr = [];
        for s = 1:numel(o.subj)
            v = find(strcmp({o.VOL.sub}, o.subj{s}) & strcmp({o.VOL.reg}, o.regs{r}));
            if isempty(v), continue; end
            cols{end+1} = v; lab{end+1} = o.VOL(v).name; vr(end+1) = v; %#ok<AGROW>
        end
        cols{end+1} = vr; lab{end+1} = sprintf('%s, both subjects', o.regLab.(o.regs{r})); %#ok<AGROW>
    end
end

function [M, nTot, E, Ecnt] = combined_prob(T, vv, c, var, xEdges, o, nullKind)
    % probability map (theta x var) averaged over volumes vv with equal weight; optional shuffled null
    M = []; E = []; Ecnt = []; nTot = 0; k = 0;
    for v = vv(:)'
        if strcmp(var, 'dphi'), m = T.vol == v & T.cls == c & T.valid_dphi;
        else, m = T.vol == v & T.cls == c & T.valid_axis & isfinite(T.(var)); end
        if nnz(m) < o.minRows, continue; end
        th = T.theta(m); x = T.(var)(m);
        Hc = histcounts2(th, x, o.thEdges, xEdges);
        if isempty(M), M = zeros(size(Hc)); E = M; Ecnt = M; end
        M = M + Hc / sum(Hc(:)); nTot = nTot + nnz(m); k = k + 1;
        if ~isempty(nullKind)
            ps = T.phi_struct(m); po = T.phi_oa(m); n = numel(ps); He = zeros(size(Hc));
            for s = 1:o.nShuffle
                He = He + histcounts2(th, axial_diff_deg(po(randperm(n)), ps), o.thEdges, xEdges);
            end
            He = He / o.nShuffle; E = E + He / sum(He(:)); Ecnt = Ecnt + He;
        end
    end
    if k == 0, return; end
    M = M / k; if ~isempty(nullKind), E = E / k; end
end

function R = heat_rows(M, E, Ec, thE, xE, lab, clsLab, kind, n)
    [i, j] = ndgrid(1:size(M, 1), 1:size(M, 2)); i = i(:); j = j(:);
    if isempty(E), E = nan(size(M)); Ec = E; end
    R = table(repmat(string(kind), numel(i), 1), repmat(string(lab), numel(i), 1), repmat(string(clsLab), numel(i), 1), ...
        repmat(n, numel(i), 1), thE(i)', thE(i + 1)', xE(j)', xE(j + 1)', M(:), E(:), Ec(:), log2(M(:) ./ E(:)), ...
        'VariableNames', {'map','group','class','n_samples','theta_lo','theta_hi','x_lo','x_hi','prob', ...
        'expected_prob','expected_count','log2_obs_over_exp'});
end

function draw_heat(ax, M, xEdges, nTh, clim, cmap, shade)
    % rows: equal-area theta bins, drawn on y = 1 - cos(theta) (uniform spacing); theta tick labels
    xc = (xEdges(1:end-1) + xEdges(2:end)) / 2; yc = ((1:nTh) - 0.5) / nTh;
    imagesc(ax, xc, yc, M, 'AlphaData', double(isfinite(M))); axis(ax, 'xy'); hold(ax, 'on');
    if ~(clim(2) > clim(1)), clim = [clim(1), clim(1) + 1]; end
    set(ax, 'Color', [0.82 0.82 0.82]); colormap(ax, cmap); caxis(ax, clim);
    xlim(ax, xEdges([1 end])); ylim(ax, [0 1]);
    yt = [0 30 45 60 75 90];
    set(ax, 'YTick', 1 - cosd(yt), 'YTickLabel', arrayfun(@(t) sprintf('%d', t), yt, 'UniformOutput', false), ...
        'XTick', xEdges(1):(30 * (xEdges(end) > 90) + 15 * (xEdges(end) <= 90)):xEdges(end), 'Layer', 'top');
    if ~isempty(shade)
        y0 = 1 - cosd(shade);
        patch(ax, xEdges([1 end end 1]), [0 0 y0 y0], 'w', 'FaceAlpha', 0.55, 'EdgeColor', 'none');
        plot(ax, xEdges([1 end]), [y0 y0], 'k--', 'LineWidth', 0.8);
    end
    box(ax, 'on');
end

function cm = div_map(n)
    % blue (below expected) - white - red (above expected)
    h = floor(n / 2); a = linspace(0, 1, h)';
    blue = [0.13 0.40 0.75]; red = [0.75 0.15 0.15];
    cm = [blue + (1 - blue) .* a; 1 - (1 - red) .* a(2:end)];
end

% ---- helpers ----

function s = regname(reg)
    if contains(lower(reg), 'occ'), s = 'Occipital'; else, s = 'Frontal'; end
end

function s = compact_n(n)
    if n >= 1e4, s = sprintf('%.0fk', n / 1e3); elseif n >= 1e3, s = sprintf('%.1fk', n / 1e3); else, s = sprintf('%d', n); end
end

function save_fig(f, outDir, name)
    exportgraphics(f, fullfile(outDir, [name '.png']), 'Resolution', 300);
    exportgraphics(f, fullfile(outDir, [name '.svg']), 'ContentType', 'vector');
    savefig(f, fullfile(outDir, [name '.fig']));
end

function [th, info] = decode_orient(o, unitsOpt, wm)
    o = double(o);
    v = o(wm & isfinite(o));
    info.raw_min = min(v); info.raw_max = max(v);
    if strcmp(unitsOpt, 'auto')
        if max(abs(v)) > 2*pi + 1e-6, info.units = 'deg'; else, info.units = 'rad'; end
    else
        info.units = unitsOpt;
    end
    if strcmp(info.units, 'deg'), th = deg2rad(o); else, th = o; end
    th = mod(th, pi);
end

function th = display_to_conv(thDisp, zeroAxis, ccw)
    th0 = 0; if strcmp(zeroAxis, 'dim1'), th0 = -pi/2; end
    sgn = 1; if ~ccw, sgn = -1; end
    th = mod(sgn * (thDisp - th0), pi);
end

function d = axial_diff_deg(a, b)
    d = abs(mod(a - b + 90, 180) - 90);
end

function g = grad_at(D, a1, a2, a3)
    n1 = size(D, 1); n2 = size(D, 2); n3 = size(D, 3);
    cl = @(x, n) min(max(x, 1), n);
    at = @(i, j, k) double(D(sub2ind([n1 n2 n3], cl(i, n1), cl(j, n2), cl(k, n3))));
    g = [(at(a1+1, a2, a3) - at(a1-1, a2, a3)) / 2, ...
         (at(a1, a2+1, a3) - at(a1, a2-1, a3)) / 2, ...
         (at(a1, a2, a3+1) - at(a1, a2, a3-1)) / 2];
end

function V = get_vol(caa, sub, reg)
    sf = resolve_field(caa, sub, true);
    rf = resolve_field(caa.(sf), reg, false);
    V = caa.(sf).(rf);
end

function f = resolve_field(s, key, exact)
    fn = fieldnames(s);
    nk = regexprep(lower(key), '[^a-z0-9]', '');
    nf = regexprep(lower(fn), '[^a-z0-9]', '');
    hit = find(strcmp(nf, nk));
    if isempty(hit) && ~exact, hit = find(startsWith(nf, nk)); end
    if numel(hit) ~= 1
        error('Could not uniquely resolve "%s" among: %s', key, strjoin(fn', ', '));
    end
    f = fn{hit};
end

function [r1, r2, r3] = bbox_ranges(m, pad)
    sz = size(m); if numel(sz) < 3, sz(3) = 1; end
    a1 = find(any(any(m, 2), 3)); a2 = find(any(any(m, 1), 3)); a3 = find(any(any(m, 1), 2));
    r1 = max(1, a1(1)-pad):min(sz(1), a1(end)+pad);
    r2 = max(1, a2(1)-pad):min(sz(2), a2(end)+pad);
    r3 = max(1, a3(1)-pad):min(sz(3), a3(end)+pad);
end