%% alps_geometry_controls.m
% A microscopic test of the DTI-ALPS geometric assumption in the control subjects (CAA26, CAA6),
% frontal and occipital white matter, from as-PSOCT optic-axis orientation and the vessel / EPVS
% structure tensors of vessel_orientation_isosurface.m.
%
% Inputs per volume:
%   caa.(sub).(reg): orient, mask_wm, mask, ret_full (reliability floor only)
%   <ISO_DIR>/<sub>_<reg>/<sub>_<reg>_tensor_voxel.mat   voxelwise vessel / EPVS axes (combined-mask tensor)
%   <ISO_DIR>/<sub>_<reg>/<sub>_<reg>_pieces.csv         one row per piece (watershed branch x class)
%
% Frame: coronal slabs, so the en-face plane is coronal and the optic axis gives the in-plane fiber
% angle only. Everything is expressed in a tissue-intrinsic frame: depth below the GM/WM boundary and
% the cortical normal (gradient of the smoothed GM distance map). The ALPS assumption becomes:
% radial structures (axis within RADIAL_MAX_DEG of the cortical normal, 3-D) are perpendicular to
% tangential fibers (en-face fiber angle to the in-plane cortical normal >= TANG_MIN_DEG).
%
% Units
%   anchor : vessel/EPVS surface voxel nearest to a set of fiber voxels; fibers within
%            BOUNDARY_SKIP_UM..PRIMARY_MAX_UM give its circular-mean fiber angle thF
%   piece  : watershed branch x class from vessel_orientation_isosurface.m (whole-piece axis)
%   segment: one piece (watershed branch x class) treated as a whole. Axis = principal axis of the
%            orientation tensor of its INTERIOR voxels (>= SEG_INTERIOR_VOX deep; thin segments: their
%            deepest voxels); optic-axis angle = circular mean of ALL eligible optic-axis voxels (no individual
%            fibers are identified) within SEG_FIBER_MAX_UM
%            whose nearest structure voxel is in the segment (no anchor subsampling). QC / sensitivity:
%            the same segments with the surface-voxel axis and with the geometric (voxel-cloud PCA) axis.
%            Local version: each fiber vs the interior axis nearest its own surface voxel, averaged per
%            segment, plus the same fibers vs the whole-segment axis (separates curvature from dispersion).
%   cross-section: SL_SLICE_UM slab perpendicular to a segment's primary axis; tensor-averaged axis of its
%            interior voxels vs circular mean of the segment's optic-axis voxels in the slab -> a dtheta vector per vessel;
%            frontal - occipital compared with a vessel-weighted shift function (quantiles 10..90%)
%   tile   : TILE_UM cube on the full-volume grid (MRI-scale bridge)
% Structure axis at anchors: AXIS_SOURCE = 'piece' (the local, own-piece axis) or 'voxel'
% (unconstrained voxelwise axis); the other is reported as a sensitivity analysis.
%
% Metrics
%   dtheta      axial angle between structure en-face axis and fibers, [0, 90] deg (continuous)
%   frac_perp   dtheta > PERP_DEG;  frac_par: dtheta < PAR_DEG
%   excess      median(null dtheta) - median(observed dtheta); null = fiber angles shuffled globally,
%               within BLOCK_UM blocks, or the smoothed fiber field shifted by SHIFT_UM (spatial)
%   frac_alps   radial structure AND tangential fibers AND dtheta > PERP_DEG
% Angle metrics use structures inclined < MAX_INCL_DEG from the en-face plane with tube coherence
% >= MIN_TUBE_COH.
%
% Two angles between each structure and the optic axis (phi = en-face / in-plane, alpha = inclination
% out of the en-face plane):
%   dphi        = dtheta above: en-face angle of the structure axis vs the optic axis, [0, 90] deg
%   alphaS      structure inclination, asin(|t3|) of its 3-D tensor axis, [0, 90] deg
%   alphaF      fiber inclination from retardance, alpha = acos(sqrt(ret / ret_ref)) (cos^2 model; ret_ref =
%               RET_REF_PCTL of control WM, i.e. in-plane fibers), mean over the same optic-axis voxels, [0, 90]
%               (or a precomputed inclination volume: ALPHA_SOURCE). The tilt direction (sign) is unknown.
%   dalpha      |alphaS - alphaF|, [0, 90] deg; excess_dalpha = median(null) - median(observed), alphaF shuffled
%   gamma_min / gamma_max: bounds on the 3-D structure-fiber angle from dphi, alphaS and alphaF (the unknown
%               fiber tilt sign gives two solutions); the 3-D perpendicular fraction lies between their fractions
% Alpha metrics have no inclination limit (alpha is defined for steep structures too); they need a coherent
% structure axis and >= MIN_VOX voxels with a defined alpha.
%
% Analyses
%   A. fiber architecture: fiber-to-normal angle, coherence R, crossing index vs depth; variogram
%   B. vessel / EPVS architecture: radius, inclination, radial fraction, volume fraction, density vs depth
%   C. geometric test: continuous dtheta + thresholds + excess vs nulls; by class, depth, radial,
%      radius, distance from wall; piece level; ALPS-consistent fraction; joint angle maps;
%      junction-excluded and alternative-axis sensitivity
%   C'. segment level: whole-segment axis vs pooled optic axis within SEG_FIBER_MAX_UM; interior vs surface
%      vs geometric axis on the same segments; segment vs its own anchors; by depth
%   D. MRI-scale bridge (1 mm tiles): tile fiber direction / dispersion, volume-weighted structure
%      direction, partial volume; agreement of the tile-level geometry with the microscopic geometry
%
% Statistics: per volume, CIs from BLOCK_UM blocks resampled within the volume. Frontal - occipital
% contrasts within subject. Replicated = both subjects same sign with 95% CIs excluding 0. n = 2
% subjects: CIs describe these specimens only.
%
%   RUN_STAGE = 'all'     : compute, save results.mat, main figures (OUT_DIR/main_figures), detailed
%                           figures, tables
%   RUN_STAGE = 'figures' : redraw main + detailed figures and tables from RESULTS_MAT
%   RUN_STAGE = 'main_figures' : main figures only from RESULTS_MAT (Fig 4 panel A also reads the
%               example volume and its tensor_voxel.mat when ISO_DIR is set)

clearvars -except caa*
close all

%% 0. Config ---------------------------------------------------------------
RUN_STAGE   = 'figures'; % 'all'          : compute, save results.mat, detailed + main figures, tables
                              % 'figures'      : detailed + main figures and tables from RESULTS_MAT
                              % 'main_figures' : only the main figures from RESULTS_MAT (seconds)
% for 'figures' / 'main_figures'
RESULTS_MAT = '/projectnb/npbssmic/ns/CAA/figures/orientation/alps_geometry/EXPLORATORY_20261203_095729/results.mat';
EXPLORATORY = true;

SUBJECTS    = {'CAA26','CAA6'};
REGIONS     = {'front','occip'};               % contrasts are front - occip
REG_LABEL   = struct('front', 'Frontal', 'occip', 'Occipital');
REG_COLOR   = struct('front', [0.20 0.45 0.75], 'occip', [0.85 0.45 0.10]);
CLS_COLOR   = {[0.80 0.20 0.15], [0.15 0.45 0.80]};    % vessel, EPVS
SUBJ_MARKER = {'o','s'};
SUBJ_LS     = {'-','--'};

VOX_UM = 20;
% vessel_orientation_isosurface.m output folder (contains <sub>_<reg>/)
ISO_DIR = '/projectnb/npbssmic/ns/CAA/figures/orientation/vessel_isosurface/20261203_010303/';
AXIS_SOURCE = 'piece';        % 'piece' (own-piece local axis) | 'voxel'

ORIENT_UNITS     = 'deg';
ORIENT_ZERO_AXIS = 'dim2';    % must match vessel_orientation_isosurface.m
ORIENT_CCW       = false;

RET_FLOOR_PCTL = 10;          % reliability floor: percentile of pooled control WM retardance, per region
RET_SAMPLE     = 2e6;

% fiber inclination alpha (phi = the en-face optic-axis angle, already in dtheta)
ALPHA_SOURCE        = 'retardance'; % 'retardance': alpha = acos(sqrt(ret / ret_ref)); or the name of a field of
                                    % caa.(sub).(reg) holding a fiber inclination volume in degrees
RET_REF_PCTL        = 99;           % ret_ref = this percentile of pooled control WM retardance, per region
ALPHA_USE_RET_FLOOR = false;        % false: alpha uses every WM voxel with finite retardance (low retardance is the
                                    % inclined-fiber signal); true: the same voxels as phi (retardance >= floor)
ALPHA_BIN_EDGES     = 0:15:90;      % structure-inclination bins in the alpha figure

% anchors and thresholds
SHELL_UM         = 40;
MAX_DIST_UM      = 400;
PRIMARY_MAX_UM   = 120;
BOUNDARY_SKIP_UM = 0;         % fibers closer than this to the surface are ignored (partial volume)
MAX_INCL_DEG     = 45;
MIN_TUBE_COH     = 0.5;
MIN_VOX          = 5;
MIN_ROWS         = 20;
PERP_DEG         = 60;
PAR_DEG          = 30;
RADIAL_MAX_DEG   = 30;        % structure axis within this angle of the cortical normal = radial
TANG_MIN_DEG     = 60;        % fiber-to-normal angle >= this = tangential fiber
JUNCTION_EXCL_VESSEL_UM = 160; % sensitivity: vessel anchors within this distance of an EPVS are excluded
JUNCTION_EXCL_EPVS_UM   = 40;  % ... and EPVS anchors within this distance of a vessel segment outside the EPVS
                               % (EPVS contain vessels, so most EPVS voxels lie within ~160 um of one)

% segment level (segment = piece from vessel_orientation_isosurface.m; check that pieces are cut at branch points)
SEG_FIBER_MAX_UM = 100;       % optic-axis voxels within this distance of the surface, each assigned to its nearest segment
SEG_INTERIOR_VOX = 2;         % axis from voxels at least this deep inside (bwdist units); thinner: deepest voxels
SEG_MIN_OA_VOX   = 20;        % optic-axis voxels (eligible WM voxels) per segment
SEG_MIN_AXIS_VOX = 5;         % voxels with a finite axis per segment
SEG_MIN_AXIS_COH = 0.5;       % (l1 - l2) / (l1 + l2) of the segment axis tensor; low = curved / branched
% cross-sections along each segment's primary axis (one dtheta per cross-section -> a vector per vessel)
SL_SLICE_UM       = 40;       % cross-section (slab) thickness along the primary axis
SL_MIN_OA_VOX     = 10;       % floor: optic-axis voxels per cross-section (guards near-empty slabs)
SL_MIN_SHELL_COVER = 0.3;     % eligible optic-axis voxels / all non-structure voxels of the slab's shell
                              % (<= SEG_FIBER_MAX_UM from the surface; outside tissue, GM, low retardance = uncovered)
SL_MIN_SEG_AXIS_COH = 0.8;    % segment axis coherence to enter the cross-section analysis (stricter than
                              % SEG_MIN_AXIS_COH: slabs are cut against one straight axis; 0.8 ~ +-32 deg spread)
SL_MIN_STRUCT_VOX = 3;        % interior voxels with an axis per cross-section
SL_MIN_SLABS      = 3;        % valid cross-sections for a vessel to enter the vessel-level metrics

% cortical frame
NORMAL_SIGMA_UM    = 100;
NORMAL_MIN_INPLANE = 0.5;     % fiber-to-normal angle needs this in-plane fraction of the normal
DEPTH_EDGES_UM     = [0 500 1000 2000 Inf];   % distance to the nearest GM: in gyral blocks rarely > 2-4 mm
QC_STEP_UM         = 300;     % spacing of normal glyphs in the cortical-normal QC figure

% fiber architecture
LOCAL_SIGMA_UM = 40;
LOCAL_MIN_W    = 0.3;
VARIO_R_UM     = [20 40 80 160 320 640 1280 2560];
VARIO_N        = 2e5;

% strata and histograms
RADIUS_EDGES_UM = [0 30 50 80 150 Inf];
HIST_EDGES      = 0:5:90;
JOINT_EDGES     = 0:10:90;

% spatial null
FIELD_SIGMA_UM = 60;
FIELD_MIN_W    = 0.2;
SHIFT_UM       = [400 1600];
N_SHIFT        = 10;

% MRI-scale bridge
TILE_UM            = 1000;
TILE_MIN_WM        = 0.5;     % WM fraction of the tile
TILE_MIN_STRUCT    = 50;      % valid structure voxels
TILE_MIN_ANCHORS   = 10;

BLOCK_UM       = 1200;        % bootstrap block (>= fiber orientation correlation length)
N_NULL_SHUFFLE = 10;
N_NULL_BOOT    = 3;
ROTATE_UPRIGHT = true;        % tile maps rotated so the gyrus is on top

% main figures (simplified, for the paper)
MAIN_EXAMPLE_VOLUME = 'CAA26 Occipital';  % volume shown in the Fig 4 maps
MAIN_EXAMPLE_Z      = 400;                % Fig 4 slice: dim-3 (serial-section) index of the full volume
                                          % panel A is drawn at native 20 um from the volume + ISO_DIR files
                                          % (also in 'main_figures'); without them it falls back to a tile summary
MAIN_DEPTH_EDGES_UM = [0 500 1000 Inf];
% supplementary en-face figure (same volume / section as Fig 4): mus, vessel and fiber orientation, 1 mm versions
SUPP_STRUCT_CLASSES = [1 2];    % structures in panels B / D: 1 = vessel, 2 = EPVS (EPVS contain the vessel)
SUPP_VESSEL_SLAB_UM = 100;      % panel B: structures within +- this of the section, nearest wins (0 = one section)
SUPP_FIBER_MIN_FRAC = 0.1;      % panel E: 1 mm voxel needs reliable fiber voxels >= this fraction of its WM
MUS_LABEL           = '\mu_s'; % colour-bar label of panel A (add units, e.g. '\mu_s (mm^{-1})')
MAIN_N_BOOT         = 500;
MAIN_N_SHUFFLE      = 20;
MAIN_FONT           = 11;
MAIN_VIOLIN_BW_DEG  = 2;        % Fig 5 violins: Gaussian kernel SD (deg), reflected at 0 and 90 deg

if EXPLORATORY
    N_BOOT = 100; MAX_ANCHORS = 2e5; MAX_VOX = 5e6; TAG = 'EXPLORATORY';
else
    N_BOOT = 500; MAX_ANCHORS = Inf; MAX_VOX = 2e7; TAG = 'MANUSCRIPT';
end

ROOT = '/projectnb/npbssmic/ns/CAA/';
if any(strcmp(RUN_STAGE, {'figures', 'main_figures'}))
    assert(isfile(RESULTS_MAT), 'Set RESULTS_MAT to the results.mat of a previous run.');
    if strcmp(RUN_STAGE, 'figures'), pre_ = 'redraw_'; else, pre_ = 'main_figures_'; end
    OUT_DIR = fullfile(fileparts(RESULTS_MAT), [pre_ datestr(now, 'yyyymmdd_HHMMSS')]);
else
    assert(~isempty(ISO_DIR) && isfolder(ISO_DIR), 'Set ISO_DIR to a vessel_orientation_isosurface.m output folder.');
    OUT_DIR = fullfile(ROOT, 'figures/orientation/alps_geometry', sprintf('%s_%s', TAG, datestr(now, 'yyyymmdd_HHMMSS')));
end
if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end
rng(1);

prm = struct('vox', VOX_UM, 'units', ORIENT_UNITS, 'zeroAxis', ORIENT_ZERO_AXIS, 'ccw', ORIENT_CCW, ...
    'axisSource', AXIS_SOURCE, 'shell', SHELL_UM, 'maxDist', MAX_DIST_UM, 'primaryMax', PRIMARY_MAX_UM, ...
    'skip', BOUNDARY_SKIP_UM, 'maxIncl', MAX_INCL_DEG, 'minCoh', MIN_TUBE_COH, 'minVox', MIN_VOX, ...
    'minRows', MIN_ROWS, 'perp', PERP_DEG, 'par', PAR_DEG, 'radMax', RADIAL_MAX_DEG, 'tangMin', TANG_MIN_DEG, ...
    'qcStep', QC_STEP_UM, 'normalSigma', NORMAL_SIGMA_UM, 'normalMinIn', NORMAL_MIN_INPLANE, 'depthEdges', DEPTH_EDGES_UM, ...
    'localSigma', LOCAL_SIGMA_UM, 'localMinW', LOCAL_MIN_W, 'varioR', VARIO_R_UM, 'varioN', VARIO_N, ...
    'radiusEdges', RADIUS_EDGES_UM, 'histEdges', HIST_EDGES, 'jointEdges', JOINT_EDGES, ...
    'fieldSigma', FIELD_SIGMA_UM, 'fieldMinW', FIELD_MIN_W, 'shift', SHIFT_UM, 'nShift', N_SHIFT, ...
    'tile', TILE_UM, 'tileMinWM', TILE_MIN_WM, 'tileMinStruct', TILE_MIN_STRUCT, 'tileMinAnchors', TILE_MIN_ANCHORS, ...
    'block', BLOCK_UM, 'maxAnchors', MAX_ANCHORS, 'maxVox', MAX_VOX, ...
    'segFiberMax', SEG_FIBER_MAX_UM, 'segIntVox', SEG_INTERIOR_VOX, 'segMinOA', SEG_MIN_OA_VOX, ...
    'segMinAxisVox', SEG_MIN_AXIS_VOX, 'segMinAxisCoh', SEG_MIN_AXIS_COH, ...
    'slSlice', SL_SLICE_UM, 'slMinOA', SL_MIN_OA_VOX, 'slMinCover', SL_MIN_SHELL_COVER, 'slMinSegCoh', SL_MIN_SEG_AXIS_COH, 'slMinStructVox', SL_MIN_STRUCT_VOX, 'slMinSlabs', SL_MIN_SLABS, ...
    'alphaSource', ALPHA_SOURCE, 'alphaUseFloor', ALPHA_USE_RET_FLOOR, 'alphaEdges', ALPHA_BIN_EDGES, ...
    'retRefPctl', RET_REF_PCTL);
assert(SEG_FIBER_MAX_UM <= MAX_DIST_UM, 'SEG_FIBER_MAX_UM must not exceed MAX_DIST_UM.');

nS = numel(SUBJECTS); nR = numel(REGIONS);
nDep = numel(DEPTH_EDGES_UM) - 1; nRad = numel(RADIUS_EDGES_UM) - 1; nD = numel(SHIFT_UM);
nSh = ceil(MAX_DIST_UM / SHELL_UM); xShell = ((1:nSh)' - 0.5) * SHELL_UM;
DEP_LAB = edge_labels(DEPTH_EDGES_UM); RAD_LAB = edge_labels(RADIUS_EDGES_UM);
CLS = {'vessel','epvs'}; CLS3 = {'vessel','epvs','all'}; CLS_LAB = {'Vessel','EPVS'};

VOL = struct('sub', {}, 'reg', {}, 'name', {}, 'col', {}, 'mk', {}, 'ls', {});
for s = 1:nS
    for r = 1:nR
        VOL(end+1) = struct('sub', SUBJECTS{s}, 'reg', REGIONS{r}, ...
            'name', sprintf('%s %s', SUBJECTS{s}, REG_LABEL.(REGIONS{r})), ...
            'col', REG_COLOR.(REGIONS{r}), 'mk', SUBJ_MARKER{s}, 'ls', SUBJ_LS{s}); %#ok<SAGROW>
    end
end
nV = numel(VOL); vi = @(s, r) (s - 1) * nR + r;

% layouts: row labels of every bootstrapped statistic vector (see the stat_* functions)
M_ANCH  = {'median_dtheta','frac_perp','frac_par','excess_global','excess_block','frac_alps','alps_null','alps_excess'};
M_DEP   = {'median_dtheta','frac_perp','frac_par','frac_alps','alps_null','alps_excess'};
M_RADL  = {'median_dtheta','frac_perp','frac_par','excess_global'};
M_RDS   = {'median_dtheta','frac_perp','frac_par'};
M_PIECE = {'median_dtheta','frac_perp','frac_par','excess_global','frac_alps','alps_null','alps_excess','frac_radial','median_radius_um','median_incl_deg'};
M_PDEP  = {'frac_radial','median_dtheta','frac_perp','frac_par','frac_alps','alps_null','alps_excess'};
M_FIB   = {'coherence_R','crossing_index','frac_tangential','frac_radial','fiber_to_normal_deg'};
M_TILE  = {'agreement','spearman_tile_vs_micro','frac_tile_perp','frac_micro_perp','frac_tile_par', ...
           'frac_micro_par','median_R_tile','median_partial_volume'};
M_SEG   = {'median_dtheta','frac_perp','frac_par','excess_global','frac_alps','alps_null','alps_excess', ...
           'frac_radial','median_fiber_R','median_axis_coh','median_enface_surf_vs_interior_deg', ...
           'median_anchor_minus_segment_deg', ...
           'surfpair_median_dtheta_interior','surfpair_median_dtheta_surface', ...
           'surfpair_frac_perp_interior','surfpair_frac_perp_surface', ...
           'geopair_median_dtheta_interior','geopair_median_dtheta_geometric', ...
           'geopair_frac_perp_interior','geopair_frac_perp_geometric', ...
           'localpair_median_dtheta_segment','localpair_median_fixedaxis_mean_dtheta', ...
           'localpair_median_local_mean_dtheta','localpair_frac_perp_segment','localpair_mean_local_frac_perp', ...
           'median_curvature_effect_deg','median_dispersion_effect_deg','median_local_coverage'};
M_SLC   = {'median_dtheta','vw_median_dtheta','vw_q10','vw_q25','vw_q75','vw_q90','vw_frac_perp','vw_frac_par', ...
           'median_vessel_median_dtheta','median_vessel_iqr_dtheta','frac_vessels_majority_perp', ...
           'vw_excess_global','median_slabs_per_vessel'};      % vw = each vessel weighted equally
SHIFT_Q = [0.1 0.25 0.5 0.75 0.9]; SHIFT_M = {'vw_q10','vw_q25','vw_median_dtheta','vw_q75','vw_q90'};
M_ALPHA = {'median_alpha_fiber','median_alpha_struct','median_dalpha','frac_dalpha_lt_par','frac_dalpha_gt_perp', ...
           'excess_dalpha','spearman_alphaS_alphaF','median_gamma_min','median_gamma_max', ...
           'frac_gamma_min_perp','frac_gamma_max_perp'};     % gamma: 3-D angle bounds from dphi + alphas
LAY = struct();
LAY.anchor = [layout('metric', M_ANCH, 'class', CLS3); layout('metric', M_ANCH, 'class', {'vessel_minus_epvs'})];
LAY.depth  = layout('depth_bin', DEP_LAB, 'class', CLS, 'metric', M_DEP);
LAY.radial = layout('group', {'radial','non_radial'}, 'class', CLS, 'metric', M_RADL);
LAY.radius = layout('radius_bin', RAD_LAB, 'class', CLS, 'metric', M_RDS);
LAY.shift  = layout('shift_um', SHIFT_UM, 'class', CLS3);
LAY.shell  = layout('dist_um', xShell', 'class', CLS, 'metric', M_RDS);
LAY.piece  = [layout('metric', M_PIECE, 'class', CLS); layout('metric', M_PIECE, 'class', {'vessel_minus_epvs'})];
LAY.pdepth = layout('depth_bin', DEP_LAB, 'class', CLS, 'metric', M_PDEP);
LAY.fiber  = layout('depth_bin', DEP_LAB, 'metric', M_FIB);
LAY.frac   = layout('depth_bin', DEP_LAB, 'class', CLS);
LAY.dens   = layout('depth_bin', DEP_LAB, 'class', CLS);
LAY.tile   = layout('metric', M_TILE);
LAY.segment = [layout('metric', M_SEG, 'class', CLS); layout('metric', M_SEG, 'class', {'vessel_minus_epvs'})];
LAY.sdepth  = layout('depth_bin', DEP_LAB, 'class', CLS, 'metric', M_PDEP);
LAY.slice   = [layout('metric', M_SLC, 'class', CLS); layout('metric', M_SLC, 'class', {'vessel_minus_epvs'})];
LAY.alpha   = [layout('metric', M_ALPHA, 'class', CLS); layout('metric', M_ALPHA, 'class', {'vessel_minus_epvs'})];
LAY.salpha  = LAY.alpha;                                  % same rows, segment level

%% 1. Data: use workspace caa if present; load only missing subjects -------------
% 'all' needs every subject; the redraw stages only the Fig 4 example (native-resolution map)
exV = find(strcmp({VOL.name}, MAIN_EXAMPLE_VOLUME), 1);
if strcmp(RUN_STAGE, 'all')
    LOAD_SUBJ = SUBJECTS;
elseif ~isempty(exV) && ~isempty(ISO_DIR) && isfolder(ISO_DIR)
    LOAD_SUBJ = {VOL(exV).sub};
else
    LOAD_SUBJ = {};
end
MAT_PATH = struct('caa6',  'caa6/caa6.mat', ...
                  'caa17', 'caa17/occip/caa17.mat', ...
                  'caa22', 'caa22/caa22.mat', ...
                  'caa25', 'caa25/caa25.mat', ...
                  'caa26', 'caa26/caa26.mat');
if exist('caa', 'var') && isstruct(caa)
    fprintf('Using caa from workspace.\n');
else
    caa = struct();
end
for s = 1:numel(LOAD_SUBJ)
    key = regexprep(lower(LOAD_SUBJ{s}), '[^a-z0-9]', '');
    have = ~isempty(fieldnames(caa)) && ...
           any(strcmp(regexprep(lower(fieldnames(caa)), '[^a-z0-9]', ''), key));
    if ~have
        if exist(key, 'var') && isstruct(eval(key))
            fprintf('Using %s from workspace.\n', key); caa.(key) = eval(key);
        else
            fprintf('Loading %s\n', upper(key));
            tmp = load(fullfile(ROOT, MAT_PATH.(key)), key);
            caa.(key) = tmp.(key); clear tmp
        end
    end
end

%% Run all analyses
if strcmp(RUN_STAGE, 'all')

    %% 2. Retardance reliability floor (pooled control WM, per region) ----------------
    retFloor = struct(); retRef = struct();
    for r = 1:nR
        reg = REGIONS{r}; vals = [];
        for s = 1:nS
            Vt = get_vol(caa, SUBJECTS{s}, reg);
            m = logical(Vt.mask_wm) & ~logical(Vt.seg); if isfield(Vt, 'epvs'), m = m & ~logical(Vt.epvs); end
            idx = find(m); clear m
            if numel(idx) > RET_SAMPLE, idx = idx(randperm(numel(idx), RET_SAMPLE)); end
            rv_ = double(Vt.ret_full(idx)); vals = [vals; rv_(isfinite(rv_))]; %#ok<AGROW>
            clear Vt idx rv_
        end
        if RET_FLOOR_PCTL > 0, retFloor.(reg) = prctile(vals, RET_FLOOR_PCTL); else, retFloor.(reg) = -Inf; end
        fprintf('%s retardance floor (p%g of control WM): %.4g\n', reg, RET_FLOOR_PCTL, retFloor.(reg));
        retRef.(reg) = prctile(vals, RET_REF_PCTL);           % in-plane reference for alpha = acos(sqrt(ret / ref))
        fprintf('%s retardance reference for alpha (p%g of control WM): %.4g\n', reg, RET_REF_PCTL, retRef.(reg));
    end
    
    %% 3. Per-volume preparation -------------------------------------------------------
    X = cell(1, nV); CNT = table();
    for v = 1:nV
        base = sprintf('%s_%s', VOL(v).sub, VOL(v).reg);
        fprintf('\n%s\n', VOL(v).name); tV = tic;
        S_ = load(fullfile(ISO_DIR, base, [base '_tensor_voxel.mat']), 'TV');
        PT = readtable(fullfile(ISO_DIR, base, [base '_pieces.csv']), 'TextType', 'string');
        X{v} = prep_volume(get_vol(caa, VOL(v).sub, VOL(v).reg), S_.TV, PT, prm, retFloor.(VOL(v).reg), ...
            retRef.(VOL(v).reg));
        clear S_ PT
        I = X{v}.info; A = X{v}.A; P = X{v}.P;
        if isempty(P) || height(P) == 0, P = table(zeros(0, 1), 'VariableNames', {'cls'}); end
        fprintf('  [%5.0f s] anchors %d (vessel %d, EPVS %d) | pieces %d | segments valid %d | tiles %d | GM present %d | corr. length %.0f um\n', ...
            toc(tV), height(A), nnz(A.cls == 1), nnz(A.cls == 2), height(P), nnz_valid(X{v}.SG), height(X{v}.TL), ...
            I.has_gm, X{v}.vario.corrlen_um);
        CNT = [CNT; table(string(VOL(v).sub), string(VOL(v).reg), I.has_gm, nnz(A.cls == 1), nnz(A.cls == 2), ...
            nnz(A.cls == 1 & A.valid), nnz(A.cls == 2 & A.valid), nnz(P.cls == 1), nnz(P.cls == 2), height(X{v}.TL), ...
            X{v}.vario.corrlen_um, ...
            'VariableNames', {'subject','region','has_gm','n_anchor_vessel','n_anchor_epvs','n_anchor_vessel_valid', ...
            'n_anchor_epvs_valid','n_piece_vessel','n_piece_epvs','n_tiles','corrlen_um'})]; %#ok<AGROW>
    end
    
    %% 4. Statistics (block bootstrap within volume) ------------------------------------
    fAnch  = @(T, K) stat_anchor(T, K, prm);
    fDep   = @(T, K) stat_depth(T, K, prm, nDep);
    fRadl  = @(T, K) stat_radial(T, K, prm);
    fRds   = @(T, K) stat_radius(T, K, prm, nRad);
    fShift = @(T, K) stat_shift(T, nD, N_SHIFT, prm);
    fShell = @(T, K) stat_shell(T, nSh, prm);
    fPiece = @(T, K) stat_piece(T, K, prm);
    fPDep  = @(T, K) stat_piece_depth(T, K, prm, nDep);
    fTile  = @(T, K) stat_tiles(T, prm);
    fSeg   = @(T, K) stat_segment(T, K, prm, numel(M_SEG));
    fSlc   = @(T, K) stat_slices(T, K, prm, numel(M_SLC));
    fAlpha = @(T, K) stat_alpha(T, K, prm, numel(M_ALPHA));
    % layout check: each statistic once (no shuffles) on the first volume, before any bootstrapping
    Av = X{1}.A(X{1}.A.valid, :);
    CHK = {'anchor', fAnch, Av; 'depth', fDep, Av; 'radial', fRadl, Av; 'radius', fRds, Av; ...
           'shift', fShift, Av; 'shell', fShell, X{1}.SH(X{1}.SH.valid, :); 'piece', fPiece, X{1}.P; ...
           'pdepth', fPDep, X{1}.P; 'tile', fTile, X{1}.TL; 'segment', fSeg, X{1}.SG; 'slice', fSlc, X{1}.SL};
    CHK(end+1, :) = {'alpha', fAlpha, X{1}.A(X{1}.A.valid_alpha, :)};
    if height(X{1}.SG) > 0
        CHK(end+1, :) = {'sdepth', fPDep, X{1}.SG};
        CHK(end+1, :) = {'salpha', fAlpha, X{1}.SG(X{1}.SG.valid_alpha, :)};
    end
    for k = 1:size(CHK, 1)
        nv_ = numel(CHK{k, 2}(CHK{k, 3}, 0)); nl_ = height(LAY.(CHK{k, 1}));
        assert(nv_ == nl_, 'Statistic ''%s'' returns %d values but its layout has %d rows.', CHK{k, 1}, nv_, nl_);
    end
    clear Av CHK nv_ nl_
    
    ST = cell(1, nV);
    for v = 1:nV
        fprintf('Bootstrapping %s ...\n', VOL(v).name);
        A = X{v}.A; Av = A(A.valid, :); P = X{v}.P; B = struct();
        B.anchor   = boot_stat(Av, fAnch,  N_BOOT, N_NULL_SHUFFLE, N_NULL_BOOT);
        keepJ = (Av.cls == 1 & Av.dJ > JUNCTION_EXCL_VESSEL_UM) | (Av.cls == 2 & Av.dJ > JUNCTION_EXCL_EPVS_UM);
        B.anchorJ  = boot_stat(Av(keepJ, :), fAnch, N_BOOT, N_NULL_SHUFFLE, N_NULL_BOOT);
        B.alpha    = boot_stat(A(A.valid_alpha, :), fAlpha, N_BOOT, N_NULL_SHUFFLE, N_NULL_BOOT);   % no incl. limit
        B.nJ = [nnz(keepJ & Av.cls == 1), nnz(keepJ & Av.cls == 2)];
        Aalt = swap_axis(A, prm); B.anchorAlt = boot_stat(Aalt(Aalt.valid, :), fAnch, N_BOOT, N_NULL_SHUFFLE, N_NULL_BOOT);
        B.depth    = boot_stat(Av, fDep,   N_BOOT, N_NULL_SHUFFLE, N_NULL_BOOT);
        B.radial   = boot_stat(Av, fRadl,  N_BOOT, N_NULL_SHUFFLE, N_NULL_BOOT);
        B.radius   = boot_stat(Av, fRds,   N_BOOT, N_NULL_SHUFFLE, N_NULL_BOOT);
        B.shift    = boot_stat(Av, fShift, N_BOOT, 0, 0);
        B.shell    = boot_stat(X{v}.SH(X{v}.SH.valid, :), fShell, N_BOOT, 0, 0);
        B.piece    = boot_stat(P, fPiece, N_BOOT, N_NULL_SHUFFLE, N_NULL_BOOT);
        B.pdepth   = boot_stat(P, fPDep,  N_BOOT, N_NULL_SHUFFLE, N_NULL_BOOT);
        B.fiber    = boot_binned(X{v}.BS.fiber, @(S, N) stat_means(S, N, MIN_ROWS), N_BOOT);
        B.frac     = boot_binned(X{v}.BS.frac,  @(S, N) stat_means(S, N, MIN_ROWS), N_BOOT);
        B.dens     = boot_density(X{v}.DN, nDep, N_BOOT);
        B.tile     = boot_stat(X{v}.TL, fTile, N_BOOT, 0, 0);
        SG = X{v}.SG;
        if height(SG) > 0
            B.segment = boot_stat(SG, fSeg, N_BOOT, N_NULL_SHUFFLE, N_NULL_BOOT);
            B.sdepth  = boot_stat(SG, fPDep, N_BOOT, N_NULL_SHUFFLE, N_NULL_BOOT);
            B.salpha  = boot_stat(SG(SG.valid_alpha, :), fAlpha, N_BOOT, N_NULL_SHUFFLE, N_NULL_BOOT);
        else
            B.segment = nan_boot(height(LAY.segment), N_BOOT); B.sdepth = nan_boot(height(LAY.sdepth), N_BOOT);
            B.salpha  = nan_boot(height(LAY.salpha), N_BOOT);
        end
        if height(X{v}.SL) > 0
            B.slice = boot_stat(X{v}.SL, fSlc, N_BOOT, N_NULL_SHUFFLE, N_NULL_BOOT);
        else
            B.slice = nan_boot(height(LAY.slice), N_BOOT);
        end
        ST{v} = B; clear A Av Aalt P SG
    end
    CNT.n_anchor_vessel_valid_junction_excl = zeros(height(CNT), 1);
    CNT.n_anchor_epvs_valid_junction_excl   = zeros(height(CNT), 1);
    for v = 1:nV
        CNT.n_anchor_vessel_valid_junction_excl(v) = ST{v}.nJ(1);
        CNT.n_anchor_epvs_valid_junction_excl(v)   = ST{v}.nJ(2);
    end
    CNT.n_segment_vessel = zeros(height(CNT), 1); CNT.n_segment_epvs = CNT.n_segment_vessel;
    CNT.n_segment_vessel_valid = CNT.n_segment_vessel; CNT.n_segment_epvs_valid = CNT.n_segment_vessel;
    for v = 1:nV
        SG = X{v}.SG; if height(SG) == 0, continue; end
        CNT.n_segment_vessel(v) = nnz(SG.cls == 1); CNT.n_segment_epvs(v) = nnz(SG.cls == 2);
        CNT.n_segment_vessel_valid(v) = nnz(SG.cls == 1 & SG.valid); CNT.n_segment_epvs_valid(v) = nnz(SG.cls == 2 & SG.valid);
    end
    CNT.n_xsec_vessel_valid = zeros(height(CNT), 1); CNT.n_xsec_epvs_valid = CNT.n_xsec_vessel_valid;
    CNT.n_xsec_vessels_vessel = CNT.n_xsec_vessel_valid; CNT.n_xsec_vessels_epvs = CNT.n_xsec_vessel_valid;
    for v = 1:nV
        SG = X{v}.SG; SL = X{v}.SL; if height(SL) == 0, continue; end
        CNT.n_xsec_vessel_valid(v) = nnz(SL.cls == 1 & SL.valid); CNT.n_xsec_epvs_valid(v) = nnz(SL.cls == 2 & SL.valid);
        CNT.n_xsec_vessels_vessel(v) = nnz(SG.cls == 1 & isfinite(SG.slab_median_dtheta));
        CNT.n_xsec_vessels_epvs(v)   = nnz(SG.cls == 2 & isfinite(SG.slab_median_dtheta));
    end
    clear SL
    CNT.n_anchor_vessel_alpha = zeros(height(CNT), 1); CNT.n_anchor_epvs_alpha = CNT.n_anchor_vessel_alpha;
    CNT.n_segment_vessel_alpha = CNT.n_anchor_vessel_alpha; CNT.n_segment_epvs_alpha = CNT.n_anchor_vessel_alpha;
    for v = 1:nV
        A = X{v}.A;
        CNT.n_anchor_vessel_alpha(v) = nnz(A.cls == 1 & A.valid_alpha);
        CNT.n_anchor_epvs_alpha(v)   = nnz(A.cls == 2 & A.valid_alpha);
        SG = X{v}.SG; if height(SG) == 0, continue; end
        CNT.n_segment_vessel_alpha(v) = nnz(SG.cls == 1 & SG.valid_alpha);
        CNT.n_segment_epvs_alpha(v)   = nnz(SG.cls == 2 & SG.valid_alpha);
    end
    clear SG A
    fprintf('Saving results ...\n');
    save(fullfile(OUT_DIR, 'results.mat'), 'X', 'ST', 'CNT', 'retFloor', 'retRef', 'VOL', 'prm', '-v7.3');
    
    else   % RUN_STAGE = 'figures' or 'main_figures'
        R_ = load(RESULTS_MAT, 'X', 'ST', 'CNT', 'retFloor', 'VOL', 'prm');
        assert(isequal({R_.VOL.name}, {VOL.name}), 'SUBJECTS/REGIONS differ from the saved run.');
        X = R_.X; ST = R_.ST; CNT = R_.CNT; retFloor = R_.retFloor; prm = R_.prm; clear R_   % settings of that run
        if ~isfield(prm, 'alphaSource')       % run before the alpha analysis: alpha figure / tables are skipped
            prm.alphaSource = ALPHA_SOURCE; prm.alphaUseFloor = ALPHA_USE_RET_FLOOR; prm.alphaEdges = ALPHA_BIN_EDGES;
            prm.retRefPctl = RET_REF_PCTL;
        end
        fprintf('Loaded results from %s\n', RESULTS_MAT);
end

% Fig 4 example slice at native resolution (same anchor definition as the analysis) + supplementary maps
MICRO = []; SUPP = [];
if ~isempty(exV) && ~isempty(ISO_DIR) && isfolder(ISO_DIR)
    base = sprintf('%s_%s', VOL(exV).sub, VOL(exV).reg);
    fTV = fullfile(ISO_DIR, base, [base '_tensor_voxel.mat']);
    if isfile(fTV)
        fprintf('Fig 4: native-resolution map, %s slice z = %d ...\n', VOL(exV).name, MAIN_EXAMPLE_Z);
        S_ = load(fTV, 'TV');
        Vex = get_vol(caa, VOL(exV).sub, VOL(exV).reg);
        MICRO = micro_slice_map(Vex, S_.TV, MAIN_EXAMPLE_Z, prm, retFloor.(VOL(exV).reg));
        fprintf('Supplementary en-face maps ...\n');
        SUPP = supp_enface_maps(Vex, S_.TV, MAIN_EXAMPLE_Z, prm, retFloor.(VOL(exV).reg), ...
            SUPP_STRUCT_CLASSES, SUPP_VESSEL_SLAB_UM, SUPP_FIBER_MIN_FRAC);
        clear S_ Vex
    end
end
if isempty(MICRO)
    warning('Fig 4 panel A: ISO_DIR or tensor_voxel.mat missing; drawing the per-tile summary instead.');
end

mainOpt = struct('depthEdges', MAIN_DEPTH_EDGES_UM, 'nBoot', MAIN_N_BOOT, 'nShuffle', MAIN_N_SHUFFLE, ...
    'example', MAIN_EXAMPLE_VOLUME, 'exampleZ', MAIN_EXAMPLE_Z, 'rotate', ROTATE_UPRIGHT, 'font', MAIN_FONT, ...
    'regColor', REG_COLOR, 'violinBw', MAIN_VIOLIN_BW_DEG);
mainOpt.micro = MICRO; mainOpt.supp = SUPP; mainOpt.musLabel = MUS_LABEL;
% main figures first, so they exist even if a detailed figure fails later
if strcmp(RUN_STAGE, 'main_figures')
    make_main_figures(X, VOL, prm, OUT_DIR, mainOpt);
    fprintf('Done. Output: %s\n', OUT_DIR);
    return
end
MAIN_DIR = fullfile(OUT_DIR, 'main_figures');
try
    make_main_figures(X, VOL, prm, MAIN_DIR, mainOpt);
    fprintf('Main figures: %s\n', MAIN_DIR);
catch ME
    warning('Main figures failed (%s); continuing with the detailed figures. Redraw with RUN_STAGE = ''main_figures''.', ...
        ME.message);
end

%% 5. Figures -----------------------------------------------------------------------
names = {VOL.name}; off4 = linspace(-0.27, 0.27, nV);
pick = @(B, L, varargin) sel(B, L, varargin{:});        % rows of a bootstrapped vector by label

% Fig 1: fiber architecture vs depth + variogram
[f, tl] = new_fig(1, 5);
FM = {'frac_tangential','coherence_R','crossing_index','fiber_to_normal_deg'};
FL = {'Fraction tangential fibers','Fiber coherence R','Crossing index','Fiber angle to cortical normal (deg)'};
for q = 1:4
    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off'); h = gobjects(nV, 1);
    for v = 1:nV
        [pt, lo, hi] = pick(ST{v}.fiber, LAY.fiber, 'metric', FM{q});
        h(v) = plot_ci(ax, (1:nDep)', pt, lo, hi, VOL(v).col, VOL(v).mk, VOL(v).ls);
    end
    set(ax, 'XTick', 1:nDep, 'XTickLabel', DEP_LAB); xtickangle(ax, 30);
    xlabel(ax, 'Depth below GM/WM boundary (\mum)'); ylabel(ax, FL{q});
    if q == 4, yline(ax, 45, 'k:'); end
    if q == 1, legend(ax, h, names, 'Location', 'best', 'Box', 'off'); end
end
ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
for v = 1:nV
    Sv = X{v}.vario;
    plot(ax, Sv.r_um, Sv.rho, 'Color', VOL(v).col, 'LineStyle', VOL(v).ls, 'Marker', VOL(v).mk, 'MarkerFaceColor', 'w', 'LineWidth', 1.5);
end
yline(ax, exp(-1), 'k:'); xline(ax, BLOCK_UM, '--', 'Color', [0.5 0.5 0.5]); set(ax, 'XScale', 'log');
xlabel(ax, 'In-plane separation (\mum)'); ylabel(ax, 'Orientation correlation \rho'); title(ax, 'Variogram (dashed: block)');
title(tl, 'A. Fiber architecture');
save_fig(f, OUT_DIR, 'figA_fiber_architecture');

% Fig QC: cortical normal (gyrus on top). Arrows point away from GM into WM; length = in-plane fraction.
[f, tl] = new_fig(1, nV);
for v = 1:nV
    ax = nexttile(tl); Q = X{v}.QC;
    k = 0; if ROTATE_UPRIGHT, k = rot_k(VOL(v).sub, VOL(v).reg); end
    D = Q.depth; D(~Q.wm) = NaN; szq = size(D);
    imagesc(ax, rot90(D, k), 'AlphaData', rot90(double(Q.wm | Q.gm), k)); axis(ax, 'image'); axis(ax, 'off');
    colormap(ax, parula); cb = colorbar(ax); cb.Label.String = 'Depth (\mum)'; hold(ax, 'on');
    contour(ax, rot90(double(Q.gm), k), [0.5 0.5], 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8);
    contour(ax, rot90(double(Q.ves), k), [0.5 0.5], 'r', 'LineWidth', 0.5);
    contour(ax, rot90(double(Q.epv), k), [0.5 0.5], 'b', 'LineWidth', 0.8);
    L = 0.8 * Q.step * Q.nIn;
    p0 = rot_rc(Q.pts, k, szq); p1 = rot_rc(Q.pts + L .* Q.n(:, 1:2), k, szq);
    good = Q.nIn >= NORMAL_MIN_INPLANE;
    quiver(ax, p0(good, 2), p0(good, 1), p1(good, 2) - p0(good, 2), p1(good, 1) - p0(good, 1), 0, 'k', 'LineWidth', 0.8);
    quiver(ax, p0(~good, 2), p0(~good, 1), p1(~good, 2) - p0(~good, 2), p1(~good, 1) - p0(~good, 1), 0, ...
        'Color', [0.95 0.95 0.95], 'LineWidth', 0.8);
    title(ax, sprintf('%s, z = %d (white: normal mostly through-plane)', VOL(v).name, Q.z));
end
title(tl, 'QC: cortical normal (gray: GM boundary, red: vessels, blue: EPVS)');
save_fig(f, OUT_DIR, 'figQC_cortical_normal');

% Fig 2: vessel / EPVS architecture
[f, tl] = new_fig(2, 4);
for c = 1:2
    YL = {'Fraction radial', 'Volume fraction of WM', 'Pieces per mm^3 WM'};
    for q = 1:3
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off'); h = gobjects(nV, 1);
        for v = 1:nV
            switch q
                case 1, [pt, lo, hi] = pick(ST{v}.pdepth, LAY.pdepth, 'class', CLS{c}, 'metric', 'frac_radial');
                case 2, [pt, lo, hi] = pick(ST{v}.frac, LAY.frac, 'class', CLS{c});
                case 3, [pt, lo, hi] = pick(ST{v}.dens, LAY.dens, 'class', CLS{c});
            end
            h(v) = plot_ci(ax, (1:nDep)', pt, lo, hi, VOL(v).col, VOL(v).mk, VOL(v).ls);
        end
        set(ax, 'XTick', 1:nDep, 'XTickLabel', DEP_LAB); xtickangle(ax, 30);
        xlabel(ax, 'Depth (\mum)'); ylabel(ax, YL{q}); title(ax, CLS_LAB{c});
        if q == 1 && c == 1, legend(ax, h, names, 'Location', 'best', 'Box', 'off'); end
    end
    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
    for v = 1:nV
        if isempty(X{v}.P) || height(X{v}.P) == 0, continue; end
        rr = sort(X{v}.P.radius_um(X{v}.P.cls == c)); if isempty(rr), continue; end
        plot(ax, rr, (1:numel(rr)) / numel(rr), 'Color', VOL(v).col, 'LineStyle', VOL(v).ls, 'LineWidth', 1.5);
    end
    set(ax, 'XScale', 'log'); xlabel(ax, 'Piece radius (\mum)'); ylabel(ax, 'Cumulative fraction'); title(ax, CLS_LAB{c});
end
title(tl, 'B. Vessel and EPVS architecture');
save_fig(f, OUT_DIR, 'figB_structure_architecture');

% Fig 3: geometric test summary
[f, tl] = new_fig(2, 3);
for c = 1:2
    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off'); h = gobjects(nV, 1);
    ctr = (HIST_EDGES(1:end-1) + HIST_EDGES(2:end)) / 2;
    for v = 1:nV
        d = X{v}.A.dtheta(X{v}.A.valid & X{v}.A.cls == c);
        if isempty(d), continue; end
        hc = histcounts(d, HIST_EDGES, 'Normalization', 'pdf');
        h(v) = plot(ax, ctr, hc, 'Color', VOL(v).col, 'LineStyle', VOL(v).ls, 'LineWidth', 1.5);
    end
    yline(ax, 1/90, 'k:'); xline(ax, PAR_DEG, ':'); xline(ax, PERP_DEG, ':');
    xlim(ax, [0 90]); xlabel(ax, '\Delta\theta structure–fiber (deg)'); ylabel(ax, 'Density');
    title(ax, sprintf('%s: \\Delta\\theta (dotted: uniform)', CLS_LAB{c}));
    if c == 1, legend(ax, h(isgraphics(h)), names(isgraphics(h)), 'Location', 'best', 'Box', 'off'); end

    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
    MQ = {'frac_perp','frac_par','frac_alps'};
    for v = 1:nV
        for q = 1:3
            [pt, lo, hi] = pick(ST{v}.anchor, LAY.anchor, 'class', CLS{c}, 'metric', MQ{q});
            plot_pt(ax, q + off4(v), pt, lo, hi, VOL(v).col, VOL(v).mk);
        end
        pn = pick(ST{v}.anchor, LAY.anchor, 'class', CLS{c}, 'metric', 'alps_null');
        plot(ax, 3 + off4(v) + [-0.05 0.05], [pn pn], '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 2);
    end
    yline(ax, (90 - PERP_DEG) / 90, 'k:'); set(ax, 'XTick', 1:3, 'XTickLabel', {'Perpendicular','Parallel','ALPS-consistent (bar: null)'});
    xlim(ax, [0.5 3.5]); ylim(ax, [0 1]); ylabel(ax, 'Fraction of anchors'); title(ax, sprintf('%s: thresholds (dotted: random)', CLS_LAB{c}));

    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
    for v = 1:nV
        [p1, l1, h1] = pick(ST{v}.anchor, LAY.anchor, 'class', CLS{c}, 'metric', 'excess_global');
        [p2, l2, h2] = pick(ST{v}.anchor, LAY.anchor, 'class', CLS{c}, 'metric', 'excess_block');
        [p3, l3, h3] = pick(ST{v}.shift, LAY.shift, 'class', CLS{c});
        plot_pt(ax, (1:2 + nD) + off4(v), [p1; p2; p3], [l1; l2; l3], [h1; h2; h3], VOL(v).col, VOL(v).mk);
    end
    yline(ax, 0, 'k:');
    set(ax, 'XTick', 1:2 + nD, 'XTickLabel', [{'Global','Block'}, arrayfun(@(x) sprintf('Shift %g \\mum', x), SHIFT_UM, 'UniformOutput', false)]);
    xlim(ax, [0.5 2.5 + nD]); ylabel(ax, 'Alignment excess (deg; <0 = perpendicular)'); title(ax, sprintf('%s: excess vs nulls', CLS_LAB{c}));
end
title(tl, 'C. Structure–fiber geometry');
save_fig(f, OUT_DIR, 'figC1_geometry_summary');

% Fig 4: geometry vs depth
[f, tl] = new_fig(2, 4);
DL = {'Median \Delta\theta (deg)','Fraction perpendicular','Fraction parallel','ALPS-consistent (dotted: null)'};
for c = 1:2
    for q = 1:4
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off'); h = gobjects(nV, 1);
        for v = 1:nV
            [pt, lo, hi] = pick(ST{v}.depth, LAY.depth, 'class', CLS{c}, 'metric', M_DEP{q});
            h(v) = plot_ci(ax, (1:nDep)', pt, lo, hi, VOL(v).col, VOL(v).mk, VOL(v).ls);
            if q == 4
                pn = pick(ST{v}.depth, LAY.depth, 'class', CLS{c}, 'metric', 'alps_null');
                plot(ax, (1:nDep)', pn, ':', 'Color', VOL(v).col, 'LineWidth', 1.2);
            end
        end
        if q == 1, yline(ax, 45, 'k:'); ylim(ax, [0 90]); elseif q == 4, ylim(ax, [0 0.1]); else, ylim(ax, [0 1]); end
        set(ax, 'XTick', 1:nDep, 'XTickLabel', DEP_LAB); xtickangle(ax, 30);
        xlabel(ax, 'Depth (\mum)'); ylabel(ax, DL{q}); title(ax, CLS_LAB{c});
        if q == 1 && c == 1, legend(ax, h, names, 'Location', 'best', 'Box', 'off'); end
    end
end
title(tl, 'C. Geometry vs gyral white-matter depth (distance to the nearest GM)');
save_fig(f, OUT_DIR, 'figC2_geometry_depth');

% Fig 5: strata (radial, radius, distance from wall)
[f, tl] = new_fig(2, 3);
for c = 1:2
    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
    for v = 1:nV
        for g = 1:2
            G = {'radial','non_radial'};
            [pt, lo, hi] = pick(ST{v}.radial, LAY.radial, 'group', G{g}, 'class', CLS{c}, 'metric', 'median_dtheta');
            plot_pt(ax, g + off4(v), pt, lo, hi, VOL(v).col, VOL(v).mk);
        end
    end
    yline(ax, 45, 'k:'); ylim(ax, [0 90]); set(ax, 'XTick', [1 2], 'XTickLabel', {'Radial','Non-radial'}); xlim(ax, [0.5 2.5]);
    ylabel(ax, 'Median \Delta\theta (deg)'); title(ax, sprintf('%s: by orientation to cortex', CLS_LAB{c}));
    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
    for v = 1:nV
        [pt, lo, hi] = pick(ST{v}.radius, LAY.radius, 'class', CLS{c}, 'metric', 'median_dtheta');
        plot_ci(ax, (1:nRad)', pt, lo, hi, VOL(v).col, VOL(v).mk, VOL(v).ls);
    end
    yline(ax, 45, 'k:'); ylim(ax, [0 90]); set(ax, 'XTick', 1:nRad, 'XTickLabel', RAD_LAB);
    xlabel(ax, 'Piece radius (\mum)'); ylabel(ax, 'Median \Delta\theta (deg)'); title(ax, sprintf('%s: by radius', CLS_LAB{c}));
    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
    for v = 1:nV
        [pt, lo, hi] = pick(ST{v}.shell, LAY.shell, 'class', CLS{c}, 'metric', 'median_dtheta');
        plot_ci(ax, xShell, pt, lo, hi, VOL(v).col, VOL(v).mk, VOL(v).ls);
    end
    yline(ax, 45, 'k:'); xline(ax, PRIMARY_MAX_UM, ':'); ylim(ax, [0 90]);
    xlabel(ax, 'Distance from surface (\mum)'); ylabel(ax, 'Median \Delta\theta (deg)'); title(ax, sprintf('%s: by distance', CLS_LAB{c}));
end
title(tl, 'C. Geometry by structure type and distance');
save_fig(f, OUT_DIR, 'figC3_geometry_strata');

% Fig 6: joint distribution of structure-to-normal and fiber-to-normal angles
[f, tl] = new_fig(2, nV);
for c = 1:2
    for v = 1:nV
        ax = nexttile(tl);
        Hc = X{v}.JH{c}; Hn = Hc / max(1, sum(Hc(:)));
        imagesc(ax, JOINT_EDGES(1:end-1) + 5, JOINT_EDGES(1:end-1) + 5, Hn'); axis(ax, 'xy'); axis(ax, 'square');
        xlabel(ax, 'Structure to cortical normal (deg; 0 = radial)'); ylabel(ax, 'Fiber to normal (deg; 90 = tangential)');
        title(ax, sprintf('%s: %s (n = %d)', VOL(v).name, CLS_LAB{c}, sum(Hc(:)))); colorbar(ax);
        hold(ax, 'on'); rectangle(ax, 'Position', [0 TANG_MIN_DEG RADIAL_MAX_DEG 90 - TANG_MIN_DEG], 'EdgeColor', 'w', 'LineWidth', 1.5);
    end
end
title(tl, 'C. Joint geometry (white box: radial structure, tangential fibers)');
save_fig(f, OUT_DIR, 'figC4_joint_geometry');

% Fig 7: piece level
[f, tl] = new_fig(1, 2);
for c = 1:2
    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
    MQ = {'frac_perp','frac_par','frac_alps','frac_radial'};
    for v = 1:nV
        for q = 1:4
            [pt, lo, hi] = pick(ST{v}.piece, LAY.piece, 'class', CLS{c}, 'metric', MQ{q});
            plot_pt(ax, q + off4(v), pt, lo, hi, VOL(v).col, VOL(v).mk);
        end
    end
    set(ax, 'XTick', 1:4, 'XTickLabel', {'Perpendicular','Parallel','ALPS-consistent','Radial'}); xlim(ax, [0.5 4.5]); ylim(ax, [0 1]);
    ylabel(ax, 'Fraction of pieces'); title(ax, sprintf('%s pieces', CLS_LAB{c}));
end
title(tl, 'C. Piece-level geometry');
save_fig(f, OUT_DIR, 'figC5_piece_geometry');

% Fig 7b: segment level (whole-segment interior axis vs all optic-axis voxels within SEG_FIBER_MAX_UM)
hasSeg = all(cellfun(@(B) isfield(B, 'segment') && numel(B.segment.pt) == height(LAY.segment), ST)) && ...
         all(cellfun(@(x) isfield(x, 'SG'), X));
if hasSeg
    [f, tl] = new_fig(2, 6);
    ctr = (HIST_EDGES(1:end-1) + HIST_EDGES(2:end)) / 2;
    rctr = 1:nRad;
    for c = 1:2
        % distribution of segment dtheta
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off'); h = gobjects(nV, 1);
        for v = 1:nV
            SG = X{v}.SG; if height(SG) == 0, continue; end
            d = SG.dtheta(SG.valid & SG.cls == c); if isempty(d), continue; end
            h(v) = plot(ax, ctr, histcounts(d, HIST_EDGES, 'Normalization', 'pdf'), 'Color', VOL(v).col, ...
                'LineStyle', VOL(v).ls, 'LineWidth', 1.5);
        end
        yline(ax, 1/90, 'k:'); xline(ax, PAR_DEG, ':'); xline(ax, PERP_DEG, ':'); xlim(ax, [0 90]);
        xlabel(ax, '\Delta\theta segment–optic axis (deg)'); ylabel(ax, 'Density');
        title(ax, sprintf('%s segments: \\Delta\\theta (dotted: uniform)', CLS_LAB{c}));
        if c == 1 && any(isgraphics(h)), legend(ax, h(isgraphics(h)), names(isgraphics(h)), 'Location', 'best', 'Box', 'off'); end

        % thresholds
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
        MQ = {'frac_perp','frac_par','frac_alps','frac_radial'};
        for v = 1:nV
            for q = 1:4
                [pt, lo, hi] = pick(ST{v}.segment, LAY.segment, 'class', CLS{c}, 'metric', MQ{q});
                plot_pt(ax, q + off4(v), pt, lo, hi, VOL(v).col, VOL(v).mk);
            end
            pn = pick(ST{v}.segment, LAY.segment, 'class', CLS{c}, 'metric', 'alps_null');
            plot(ax, 3 + off4(v) + [-0.05 0.05], [pn pn], '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 2);
        end
        yline(ax, (90 - PERP_DEG) / 90, 'k:');
        set(ax, 'XTick', 1:4, 'XTickLabel', {'Perpendicular','Parallel','ALPS (bar: null)','Radial'});
        xlim(ax, [0.5 4.5]); ylim(ax, [0 1]); ylabel(ax, 'Fraction of segments'); title(ax, sprintf('%s segments', CLS_LAB{c}));

        % axis source on the same segments (paired)
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
        MQ = {'surfpair_median_dtheta_interior','surfpair_median_dtheta_surface', ...
              'geopair_median_dtheta_interior','geopair_median_dtheta_geometric'};
        for v = 1:nV
            for q = 1:4
                [pt, lo, hi] = pick(ST{v}.segment, LAY.segment, 'class', CLS{c}, 'metric', MQ{q});
                plot_pt(ax, q + off4(v), pt, lo, hi, VOL(v).col, VOL(v).mk);
            end
        end
        yline(ax, 45, 'k:'); ylim(ax, [0 90]); xlim(ax, [0.5 4.5]); xline(ax, 2.5, '-', 'Color', [0.8 0.8 0.8]);
        set(ax, 'XTick', 1:4, 'XTickLabel', {'Interior','Surface','Interior','Geometric'});
        ylabel(ax, 'Median \Delta\theta (deg)'); title(ax, sprintf('%s: axis source, same segments', CLS_LAB{c}));

        % segment vs the median of its own anchors
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
        for v = 1:nV
            SG = X{v}.SG; if height(SG) == 0, continue; end
            m = SG.valid & SG.cls == c & isfinite(SG.anchor_median_dtheta);
            scatter(ax, SG.dtheta(m), SG.anchor_median_dtheta(m), 8, VOL(v).col, VOL(v).mk, 'filled', 'MarkerFaceAlpha', 0.3);
        end
        plot(ax, [0 90], [0 90], 'k:'); axis(ax, 'square'); xlim(ax, [0 90]); ylim(ax, [0 90]);
        xlabel(ax, 'Segment \Delta\theta (deg)'); ylabel(ax, 'Median anchor \Delta\theta (deg)');
        title(ax, sprintf('%s: segment vs its anchors', CLS_LAB{c}));

        % average-then-compare vs compare-then-average (same segments, same fibers)
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
        MQ = {'localpair_median_dtheta_segment','localpair_median_fixedaxis_mean_dtheta','localpair_median_local_mean_dtheta'};
        for v = 1:nV
            pts = nan(3, 1); los = pts; his = pts;
            for q = 1:3, [pts(q), los(q), his(q)] = pick(ST{v}.segment, LAY.segment, 'class', CLS{c}, 'metric', MQ{q}); end
            plot(ax, (1:3) + off4(v), pts, '-', 'Color', VOL(v).col, 'LineWidth', 0.8);
            plot_pt(ax, (1:3)' + off4(v), pts, los, his, VOL(v).col, VOL(v).mk);
        end
        yline(ax, 45, 'k:'); ylim(ax, [0 90]); xlim(ax, [0.5 3.5]);
        set(ax, 'XTick', 1:3, 'XTickLabel', {'Segment (mean axis vs mean optic axis)', 'Per voxel, segment axis', 'Per voxel, local axis'});
        xtickangle(ax, 20); ylabel(ax, 'Median over segments (deg)');
        title(ax, sprintf('%s: averaging order', CLS_LAB{c}));

        % surface vs interior axis disagreement by radius (per volume, median per bin)
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
        for v = 1:nV
            SG = X{v}.SG; if height(SG) == 0, continue; end
            m = SG.cls == c & SG.valid_axis & SG.valid_surf & isfinite(SG.radius_um);
            b = discretize(SG.radius_um(m), RADIUS_EDGES_UM); y = SG.enface_surf_vs_int_deg(m);
            md = nan(nRad, 1);
            for k = 1:nRad, if nnz(b == k) >= MIN_ROWS, md(k) = median(y(b == k), 'omitnan'); end, end
            plot(ax, rctr, md, 'Color', VOL(v).col, 'LineStyle', VOL(v).ls, 'Marker', VOL(v).mk, ...
                'MarkerFaceColor', 'w', 'LineWidth', 1.5);
        end
        set(ax, 'XTick', 1:nRad, 'XTickLabel', RAD_LAB); xlim(ax, [0.5 nRad + 0.5]); ylim(ax, [0 45]);
        xlabel(ax, 'Segment radius (\mum)'); ylabel(ax, 'Median en-face angle, surface vs interior axis (deg)');
        title(ax, sprintf('%s: surface-axis error', CLS_LAB{c}));
    end
    title(tl, sprintf('C''. Segment-level geometry (interior axis, optic axis \\leq%g \\mum)', prm.segFiberMax));
    save_fig(f, OUT_DIR, 'figC6_segment_geometry');
    clear SG
else
    warning('No segment results in this run (older results.mat); segment figure and tables skipped.');
end

% Fig 7c: cross-sections along each vessel (a dtheta vector per vessel), frontal vs occipital
hasSlc = hasSeg && all(cellfun(@(B) isfield(B, 'slice') && numel(B.slice.pt) == height(LAY.slice), ST)) && ...
         all(cellfun(@(x) isfield(x, 'SL'), X));
if hasSlc
    [f, tl] = new_fig(2, 4);
    VEDGE = 0:0.25:90; HW = 0.4; xr = @(s, r) (s - 1) * 2.6 + r;
    ex = exV; if isempty(ex), ex = 1; end
    for c = 1:2
        % A / B: per-vessel median and within-vessel IQR of cross-section dtheta
        VQ = {'slab_median_dtheta', 'slab_iqr_dtheta'};
        VL = {'Per-vessel median \Delta\theta (deg)', 'Within-vessel IQR of \Delta\theta (deg)'};
        for q = 1:2
            ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
            S = cell(nS, nR); mx = 0;
            for s = 1:nS
                for r = 1:nR
                    G = X{vi(s, r)}.SG; if height(G) == 0, continue; end
                    m = G.cls == c & isfinite(G.(VQ{q}));
                    if nnz(m) < MIN_ROWS, continue; end
                    S{s, r} = violin_stats({G.(VQ{q})(m)}, {G.block(m)}, 100, MAIN_VIOLIN_BW_DEG, VEDGE, [PAR_DEG PERP_DEG]);
                    if ~isempty(S{s, r}.dens), mx = max(mx, max(S{s, r}.dens)); end
                end
            end
            for s = 1:nS
                for r = 1:nR
                    if isempty(S{s, r}) || isempty(S{s, r}.dens), continue; end
                    draw_violin(ax, xr(s, r), S{s, r}, HW / mx, REG_COLOR.(REGIONS{r}), 0.6);
                    text(ax, xr(s, r), 93, compact_n(S{s, r}.n), 'HorizontalAlignment', 'center', 'FontSize', 8, ...
                        'Color', [0.35 0.35 0.35]);
                end
            end
            if q == 1, yline(ax, PAR_DEG, 'k:'); yline(ax, PERP_DEG, 'k:'); end
            set(ax, 'XTick', arrayfun(@(s) xr(s, 1.5), 1:nS), 'XTickLabel', SUBJECTS); ylim(ax, [0 97]);
            xlim(ax, [0.3 xr(nS, 2) + 0.7]); ylabel(ax, VL{q});
            title(ax, sprintf('%s (blue frontal, orange occipital; n vessels)', CLS_LAB{c}));
        end

        % C: shift function, frontal - occipital at vessel-weighted quantiles, per subject
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off'); h = gobjects(nS, 1);
        for s = 1:nS
            Bf = ST{vi(s, 1)}.slice; Bo = ST{vi(s, 2)}.slice; pt = nan(5, 1); lo = pt; hi = pt;
            for q = 1:5
                mq = LAY.slice.metric == SHIFT_M{q} & LAY.slice.class == CLS{c};
                dd = Bf.reps(mq, :) - Bo.reps(mq, :);
                pt(q) = Bf.pt(mq) - Bo.pt(mq); lo(q) = prctile(dd, 2.5); hi(q) = prctile(dd, 97.5);
            end
            xq = 100 * SHIFT_Q + (s - 1.5) * 2;
            h(s) = errorbar(ax, xq, pt, pt - lo, hi - pt, '-', 'Marker', SUBJ_MARKER{s}, 'Color', 'k', ...
                'MarkerFaceColor', [0.6 0.6 0.6], 'LineWidth', 1.3, 'CapSize', 5);
        end
        yline(ax, 0, 'k:'); xlim(ax, [0 100]); set(ax, 'XTick', 100 * SHIFT_Q);
        xlabel(ax, 'Quantile of cross-section \Delta\theta (%, vessel-weighted)');
        ylabel(ax, 'Frontal - occipital (deg)'); title(ax, sprintf('%s: shift function', CLS_LAB{c}));
        legend(ax, h(isgraphics(h)), SUBJECTS(isgraphics(h)), 'Location', 'best', 'Box', 'off');

        % D: example vectors (longest vessels of the example volume)
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
        G = X{ex}.SG; SL = X{ex}.SL;
        if height(G) > 0 && height(SL) > 0
            cand = G(G.cls == c & isfinite(G.slab_median_dtheta), :);
            [~, o] = sort(cand.slab_n, 'descend'); cand = cand(o(1:min(6, height(cand))), :);
            cols = lines(max(1, height(cand)));
            for i = 1:height(cand)
                m = SL.piece_id == cand.piece_id(i) & SL.valid;
                sx = SL.s_um(m); sx = sx - min(sx);
                plot(ax, sx, SL.dtheta(m), '-o', 'Color', cols(i, :), 'MarkerSize', 3, 'LineWidth', 1);
            end
        end
        yline(ax, PERP_DEG, 'k:'); yline(ax, PAR_DEG, 'k:'); ylim(ax, [0 90]);
        xlabel(ax, 'Position along the vessel (\mum)'); ylabel(ax, 'Cross-section \Delta\theta (deg)');
        title(ax, sprintf('%s: examples, %s', CLS_LAB{c}, VOL(ex).name));
    end
    title(tl, sprintf('C''''. Cross-sections every %g \\mum along each vessel, optic axis \\leq%g \\mum', ...
        prm.slSlice, prm.segFiberMax));
    save_fig(f, OUT_DIR, 'figC7_cross_sections');
    clear G SL S
end

% Fig 7d: phi (en-face) and alpha (inclination) angles between structure and optic axis
hasAlpha  = all(cellfun(@(B) isfield(B, 'alpha') && numel(B.alpha.pt) == height(LAY.alpha), ST)) && ...
            all(cellfun(@(x) ismember('dalpha', x.A.Properties.VariableNames), X));
hasSAlpha = hasAlpha && hasSeg && all(cellfun(@(B) isfield(B, 'salpha') && numel(B.salpha.pt) == height(LAY.salpha), ST));
if hasAlpha
    [f, tl] = new_fig(2, 4);
    ctr = (HIST_EDGES(1:end-1) + HIST_EDGES(2:end)) / 2;
    AE = prm.alphaEdges; aCtr = (AE(1:end-1) + AE(2:end)) / 2; nAb = numel(aCtr);
    for c = 1:2
        % A: distribution of dalpha
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off'); h = gobjects(nV, 1);
        for v = 1:nV
            A = X{v}.A; d = A.dalpha(A.valid_alpha & A.cls == c); if isempty(d), continue; end
            h(v) = plot(ax, ctr, histcounts(d, HIST_EDGES, 'Normalization', 'pdf'), 'Color', VOL(v).col, ...
                'LineStyle', VOL(v).ls, 'LineWidth', 1.5);
        end
        xline(ax, PAR_DEG, ':'); xline(ax, PERP_DEG, ':'); xlim(ax, [0 90]);
        xlabel(ax, '\Delta\alpha = |\alpha_{structure} - \alpha_{fiber}| (deg)'); ylabel(ax, 'Density');
        title(ax, sprintf('%s anchors: \\Delta\\alpha', CLS_LAB{c}));
        if c == 1 && any(isgraphics(h)), legend(ax, h(isgraphics(h)), names(isgraphics(h)), 'Location', 'best', 'Box', 'off'); end

        % B: fiber inclination vs structure inclination (do fibers tilt with the structure?)
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
        for v = 1:nV
            A = X{v}.A; m = A.valid_alpha & A.cls == c;
            b = discretize(A.alphaS(m), AE); y = A.alphaF(m); md = nan(nAb, 1);
            for k = 1:nAb, if nnz(b == k) >= MIN_ROWS, md(k) = median(y(b == k)); end, end
            plot(ax, aCtr, md, 'Color', VOL(v).col, 'LineStyle', VOL(v).ls, 'Marker', VOL(v).mk, ...
                'MarkerFaceColor', 'w', 'LineWidth', 1.5);
        end
        plot(ax, [0 90], [0 90], 'k:'); axis(ax, 'square'); xlim(ax, [0 90]); ylim(ax, [0 90]);
        xlabel(ax, '\alpha structure (deg)'); ylabel(ax, 'Median \alpha fiber (deg)');
        title(ax, sprintf('%s: fiber vs structure inclination', CLS_LAB{c}));

        % C: median dalpha and its excess over the shuffled null (anchors; segments if available)
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
        MQ = {'median_dalpha', 'excess_dalpha'}; XL = {};
        for v = 1:nV
            for q = 1:2
                [pt, lo, hi] = pick(ST{v}.alpha, LAY.alpha, 'class', CLS{c}, 'metric', MQ{q});
                plot_pt(ax, 2 * q - 1 + off4(v), pt, lo, hi, VOL(v).col, VOL(v).mk);
                if hasSAlpha
                    [pt, lo, hi] = pick(ST{v}.salpha, LAY.salpha, 'class', CLS{c}, 'metric', MQ{q});
                    plot_pt(ax, 2 * q + off4(v), pt, lo, hi, VOL(v).col, VOL(v).mk);
                end
            end
        end
        yline(ax, 0, 'k:'); xlim(ax, [0.5 4.5]);
        set(ax, 'XTick', 1:4, 'XTickLabel', {'Median, anchors', 'Median, segments', 'Excess, anchors', 'Excess, segments'});
        xtickangle(ax, 20); ylabel(ax, '\Delta\alpha (deg; excess > 0 = co-inclined)');
        title(ax, sprintf('%s: \\Delta\\alpha', CLS_LAB{c}));

        % D: perpendicular fraction, en-face (dphi) vs 3-D bounds (dphi + alphas)
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
        for v = 1:nV
            [p1, l1, h1] = pick(ST{v}.anchor, LAY.anchor, 'class', CLS{c}, 'metric', 'frac_perp');
            [p2, l2, h2] = pick(ST{v}.alpha, LAY.alpha, 'class', CLS{c}, 'metric', 'frac_gamma_min_perp');
            [p3, l3, h3] = pick(ST{v}.alpha, LAY.alpha, 'class', CLS{c}, 'metric', 'frac_gamma_max_perp');
            plot(ax, [2 3] + off4(v), [p2 p3], '-', 'Color', VOL(v).col, 'LineWidth', 0.8);
            plot_pt(ax, (1:3)' + off4(v), [p1; p2; p3], [l1; l2; l3], [h1; h2; h3], VOL(v).col, VOL(v).mk);
        end
        yline(ax, (90 - PERP_DEG) / 90, 'k:'); ylim(ax, [0 1]); xlim(ax, [0.5 3.5]);
        set(ax, 'XTick', 1:3, 'XTickLabel', {'En-face \Delta\phi', '3-D, lower bound', '3-D, upper bound'});
        ylabel(ax, sprintf('Fraction of anchors > %g°', PERP_DEG));
        title(ax, sprintf('%s: perpendicular, 2-D vs 3-D', CLS_LAB{c}));
    end
    title(tl, sprintf('C. \\phi (en-face) and \\alpha (inclination), structure vs optic axis; \\alpha_{fiber} from %s', ...
        prm.alphaSource));
    save_fig(f, OUT_DIR, 'figC8_alpha_phi');
    clear A
else
    warning('No alpha results in this run (older results.mat); alpha figure and tables skipped.');
end

% Fig 8: MRI-scale bridge
[f, tl] = new_fig(1, 4);
ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off'); h = gobjects(nV, 1);
for v = 1:nV
    if isempty(X{v}.TL) || height(X{v}.TL) == 0, continue; end
    TLv = X{v}.TL(~X{v}.TL.inclined, :);
    h(v) = scatter(ax, TLv.micro_median, TLv.dtheta_tile, 12, VOL(v).col, VOL(v).mk, 'filled', 'MarkerFaceAlpha', 0.4);
end
plot(ax, [0 90], [0 90], 'k:'); axis(ax, 'square'); xlim(ax, [0 90]); ylim(ax, [0 90]);
xlabel(ax, 'Microscopic median \Delta\theta (deg)'); ylabel(ax, sprintf('%g mm tile \\Delta\\theta (deg)', TILE_UM / 1000));
legend(ax, h(isgraphics(h)), names(isgraphics(h)), 'Location', 'best', 'Box', 'off');
ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
MQ = {'agreement','frac_tile_perp','frac_micro_perp'};
for v = 1:nV
    for q = 1:3
        [pt, lo, hi] = pick(ST{v}.tile, LAY.tile, 'metric', MQ{q});
        plot_pt(ax, q + off4(v), pt, lo, hi, VOL(v).col, VOL(v).mk);
    end
end
set(ax, 'XTick', 1:3, 'XTickLabel', {'Class agreement','Tile perpendicular','Micro perpendicular'}); xlim(ax, [0.5 3.5]); ylim(ax, [0 1]);
ylabel(ax, 'Fraction of tiles');
ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
for v = 1:nV
    if isempty(X{v}.TL) || height(X{v}.TL) == 0, continue; end
    rr = sort(X{v}.TL.R_tile); plot(ax, rr, (1:numel(rr)) / max(1, numel(rr)), 'Color', VOL(v).col, 'LineStyle', VOL(v).ls, 'LineWidth', 1.5);
end
xlabel(ax, 'Tile fiber coherence R (1 = one direction)'); ylabel(ax, 'Cumulative fraction of tiles');
ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
for v = 1:nV
    if isempty(X{v}.TL) || height(X{v}.TL) == 0, continue; end
    rr = sort(X{v}.TL.pv_total); plot(ax, rr, (1:numel(rr)) / max(1, numel(rr)), 'Color', VOL(v).col, 'LineStyle', VOL(v).ls, 'LineWidth', 1.5);
end
set(ax, 'XScale', 'log'); xlabel(ax, 'Vessel + EPVS partial volume'); ylabel(ax, 'Cumulative fraction of tiles');
title(tl, sprintf('D. MRI-scale bridge (%g mm tiles)', TILE_UM / 1000));
save_fig(f, OUT_DIR, 'figD1_mri_bridge');

% Fig 9: tile maps (one tile layer per volume, rotated so the gyrus is on top)
[f, tl] = new_fig(2, nV);
cmap = [0.85 0.85 0.85; 0.80 0.20 0.15; 0.95 0.80 0.20; 0.15 0.45 0.80];   % none, perp, oblique, par
for q = 1:2
    for v = 1:nV
        ax = nexttile(tl); TLv = X{v}.TL;
        if isempty(TLv), axis(ax, 'off'); continue; end
        kz = mode(TLv.tk); m = TLv.tk == kz;
        nT1 = X{v}.info.nTiles(1); nT2 = X{v}.info.nTiles(2);
        M = zeros(nT1, nT2);
        if q == 1, val = TLv.cls_tile(m); else, val = TLv.cls_micro(m); end
        val(~isfinite(val) | TLv.inclined(m)) = 0;
        M(sub2ind([nT1 nT2], TLv.ti(m), TLv.tj(m))) = val;
        k = 0; if ROTATE_UPRIGHT, k = rot_k(VOL(v).sub, VOL(v).reg); end
        image(ax, rot90(M, k) + 1); colormap(ax, cmap); axis(ax, 'image'); axis(ax, 'off');
        if q == 1, ttl = 'tile geometry'; else, ttl = 'microscopic geometry'; end
        title(ax, sprintf('%s: %s (layer %d)', VOL(v).name, ttl, kz));
    end
end
title(tl, 'D. Tile classification (red perpendicular, yellow oblique, blue parallel, gray excluded)');
save_fig(f, OUT_DIR, 'figD2_tile_maps');

%% 6. Tables --------------------------------------------------------------------------
TAB = struct();
TNAME = {'anchor','anchorJ','anchorAlt','depth','radial','radius','shift','shell','piece','pdepth','fiber','frac','dens','tile'};
TLAY  = {'anchor','anchor','anchor','depth','radial','radius','shift','shell','piece','pdepth','fiber','frac','dens','tile'};
if hasSeg, TNAME = [TNAME, {'segment','sdepth'}]; TLAY = [TLAY, {'segment','sdepth'}]; end
if hasSlc, TNAME = [TNAME, {'slice'}]; TLAY = [TLAY, {'slice'}]; end
if hasAlpha, TNAME = [TNAME, {'alpha'}]; TLAY = [TLAY, {'alpha'}]; end
if hasSAlpha, TNAME = [TNAME, {'salpha'}]; TLAY = [TLAY, {'salpha'}]; end
for k = 1:numel(TNAME)
    T = table();
    for v = 1:nV
        B = ST{v}.(TNAME{k}); L = LAY.(TLAY{k});
        T = [T; [table(repmat(string(VOL(v).sub), height(L), 1), repmat(string(VOL(v).reg), height(L), 1), ...
            'VariableNames', {'subject','region'}), L, table(B.pt, B.lo, B.hi, 'VariableNames', {'pt','lo','hi'})]]; %#ok<AGROW>
    end
    TAB.(TNAME{k}) = T;
end
% replication of within-volume effects with a null of 0 (excess, vessel - EPVS)
REP = TAB.anchor(contains(TAB.anchor.metric, "excess") | TAB.anchor.class == "vessel_minus_epvs", :);
REP = add_replication(REP, {'region','metric','class'});
if hasSeg
    RS = TAB.segment(contains(TAB.segment.metric, ["excess", "anchor_minus"]) | TAB.segment.class == "vessel_minus_epvs", :);
    RS = add_replication(RS, {'region','metric','class'});
    REP = [table(repmat("anchor", height(REP), 1), 'VariableNames', {'unit'}), REP; ...
           table(repmat("segment", height(RS), 1), 'VariableNames', {'unit'}), RS];
    if hasSlc
        RX = TAB.slice(contains(TAB.slice.metric, "excess") | TAB.slice.class == "vessel_minus_epvs", :);
        RX = add_replication(RX, {'region','metric','class'});
        REP = [REP; table(repmat("cross_section", height(RX), 1), 'VariableNames', {'unit'}), RX];
    end
end
if hasAlpha
    if ~ismember('unit', REP.Properties.VariableNames)
        REP = [table(repmat("anchor", height(REP), 1), 'VariableNames', {'unit'}), REP];
    end
    ANM = {'alpha'}; AUN = ["anchor_alpha"]; if hasSAlpha, ANM{end+1} = 'salpha'; AUN(end+1) = "segment_alpha"; end
    for k = 1:numel(ANM)
        RA = TAB.(ANM{k}); RA = RA(contains(RA.metric, "excess") | RA.class == "vessel_minus_epvs", :);
        RA = add_replication(RA, {'region','metric','class'});
        REP = [REP; table(repmat(AUN(k), height(RA), 1), 'VariableNames', {'unit'}), RA]; %#ok<AGROW>
    end
end

% frontal - occipital within subject
CON = table();
CK = {'anchor','piece','tile','depth'}; if hasSeg, CK{end+1} = 'segment'; end
if hasSlc, CK{end+1} = 'slice'; end      % includes the shift function (vw_q10 ... vw_q90)
if hasAlpha, CK{end+1} = 'alpha'; end
if hasSAlpha, CK{end+1} = 'salpha'; end
for k = 1:numel(CK)
    L = LAY.(CK{k});
    for s = 1:nS
        Bf = ST{vi(s, 1)}.(CK{k}); Bo = ST{vi(s, 2)}.(CK{k}); d = Bf.reps - Bo.reps;
        CON = [CON; [table(repmat(string(CK{k}), height(L), 1), repmat(string(SUBJECTS{s}), height(L), 1), ...
            'VariableNames', {'analysis','subject'}), table(join_labels(L), 'VariableNames', {'label'}), ...
            table(Bf.pt, Bo.pt, Bf.pt - Bo.pt, prctile(d, 2.5, 2), prctile(d, 97.5, 2), ...
            'VariableNames', {'front_pt','occip_pt','diff_pt','diff_lo','diff_hi'})]]; %#ok<AGROW>
    end
end
CON.lo = CON.diff_lo; CON.hi = CON.diff_hi;
CON = add_replication(CON, {'analysis','label'}); CON = removevars(CON, {'lo','hi'});

% piece and tile tables, joint histograms, variogram
PCS = table(); TLS = table(); JNT = table(); VAR = table(); SGS = table(); SLS = table();
[gx, gy] = ndgrid(JOINT_EDGES(1:end-1), JOINT_EDGES(1:end-1));
for v = 1:nV
    if hasSlc && height(X{v}.SL) > 0
        G = X{v}.SL; G.subject = repmat(string(VOL(v).sub), height(G), 1); G.region = repmat(string(VOL(v).reg), height(G), 1);
        SLS = [SLS; G]; %#ok<AGROW>
    end
    if hasSeg && height(X{v}.SG) > 0
        G = X{v}.SG; G.subject = repmat(string(VOL(v).sub), height(G), 1); G.region = repmat(string(VOL(v).reg), height(G), 1);
        SGS = [SGS; G]; %#ok<AGROW>
    end
    P = X{v}.P;
    if ~isempty(P) && height(P) > 0
        P.subject = repmat(string(VOL(v).sub), height(P), 1); P.region = repmat(string(VOL(v).reg), height(P), 1);
        PCS = [PCS; P]; %#ok<AGROW>
    end
    T = X{v}.TL;
    if ~isempty(T) && height(T) > 0
        T.subject = repmat(string(VOL(v).sub), height(T), 1); T.region = repmat(string(VOL(v).reg), height(T), 1);
        TLS = [TLS; T]; %#ok<AGROW>
    end
    for c = 1:2
        Hc = X{v}.JH{c};
        JNT = [JNT; table(repmat(string(VOL(v).sub), numel(Hc), 1), repmat(string(VOL(v).reg), numel(Hc), 1), ...
            repmat(string(CLS{c}), numel(Hc), 1), gx(:), gy(:), Hc(:), ...
            'VariableNames', {'subject','region','class','structure_to_normal_lo','fiber_to_normal_lo','count'})]; %#ok<AGROW>
    end
    Sv = X{v}.vario; n = numel(Sv.r_um);
    VAR = [VAR; table(repmat(string(VOL(v).sub), n, 1), repmat(string(VOL(v).reg), n, 1), Sv.r_um, Sv.rho, Sv.n_pairs, ...
        repmat(Sv.corrlen_um, n, 1), 'VariableNames', {'subject','region','r_um','rho','n_pairs','corrlen_um'})]; %#ok<AGROW>
end

disp(CNT); disp(TAB.anchor); disp(REP); disp(TAB.tile);
writetable(CNT, fullfile(OUT_DIR, 'counts.csv'));
FN = struct('anchor','C_anchor_geometry','anchorJ','C_anchor_geometry_junction_excluded', ...
    'anchorAlt','C_anchor_geometry_alt_axis','depth','C_geometry_by_depth','radial','C_geometry_radial', ...
    'radius','C_geometry_by_radius','shift','C_spatial_null','shell','C_geometry_by_distance', ...
    'piece','C_piece_geometry','pdepth','B_C_piece_by_depth','fiber','A_fiber_by_depth', ...
    'frac','B_volume_fraction_by_depth','dens','B_density_by_depth','tile','D_tile_metrics', ...
    'segment','C_segment_geometry','sdepth','C_segment_by_depth','slice','C_cross_section_geometry', ...
    'alpha','C_alpha_phi_anchor','salpha','C_alpha_phi_segment');
for k = 1:numel(TNAME), writetable(TAB.(TNAME{k}), fullfile(OUT_DIR, [FN.(TNAME{k}) '.csv'])); end
writetable(REP, fullfile(OUT_DIR, 'C_replication.csv'));
writetable(CON, fullfile(OUT_DIR, 'region_contrast.csv'));
writetable(PCS, fullfile(OUT_DIR, 'pieces_geometry.csv'));
writetable(TLS, fullfile(OUT_DIR, 'D_tiles.csv'));
writetable(JNT, fullfile(OUT_DIR, 'C_joint_histograms.csv'));
writetable(VAR, fullfile(OUT_DIR, 'A_variogram.csv'));
if hasSeg, writetable(SGS, fullfile(OUT_DIR, 'segments_geometry.csv')); end
if hasSlc, writetable(SLS, fullfile(OUT_DIR, 'segment_cross_sections.csv')); end   % the dtheta vector of each vessel
% cross-section exclusions per volume and class; inclination counted among slabs passing every other criterion
if hasSlc && ismember('ok_except_incl', SLS.Properties.VariableNames)
    XSC = table();
    for v = 1:nV
        SL = X{v}.SL; if height(SL) == 0, continue; end
        for c = 1:2
            m = SL.cls == c; q = m & SL.ok_except_incl; nq = nnz(q);
            XSC = [XSC; table(string(VOL(v).sub), string(VOL(v).reg), string(CLS{c}), nnz(m), ...
                nnz(m & ~SL.seg_axis_ok), nnz(m & SL.seg_axis_ok & ~SL.slab_axis_ok), ...
                nnz(m & SL.seg_axis_ok & SL.slab_axis_ok & ~SL.oa_ok), nq, ...
                nnz(q & SL.incl_deg >= 30) / max(nq, 1), nnz(q & SL.incl_deg >= 45) / max(nq, 1), ...
                nnz(q & SL.incl_deg >= 60) / max(nq, 1), nnz(q & SL.incl_deg >= prm.maxIncl), nnz(SL.valid & m), ...
                median(SL.shell_cover(m & SL.seg_axis_ok & SL.slab_axis_ok), 'omitnan'), ...
                'VariableNames', {'subject','region','class','n_slabs','excl_segment_axis','excl_slab_axis', ...
                'excl_optic_axis_coverage','n_candidates','frac_incl_ge30','frac_incl_ge45','frac_incl_ge60', ...
                'excl_inclination','n_valid','median_shell_cover'})]; %#ok<AGROW>
        end
    end
    disp(XSC); writetable(XSC, fullfile(OUT_DIR, 'C_cross_section_exclusions.csv'));
    clear SL
end

fid = fopen(fullfile(OUT_DIR, 'README.txt'), 'w');
fprintf(fid, ['A microscopic test of the DTI-ALPS geometric assumption. Run %s, %s.\n' ...
    'Axes: vessel_orientation_isosurface.m outputs in %s (combined vessel + EPVS tensor); anchor axis source: %s ' ...
    '(the other in *_alt_axis).\nFibers: WM, outside vessels/EPVS, retardance >= p%g of control WM (reliability only); ' ...
    'anchor fiber angle = circular mean of fibers %g-%g um from the nearest structure surface voxel.\n' ...
    'dtheta in [0,90]: structure en-face axis vs fibers. Perpendicular > %g, parallel < %g deg. Structures inclined ' ...
    '>= %g deg from the en-face (coronal) plane or with tube coherence < %g excluded from angle metrics.\n' ...
    'Cortical frame: depth = distance to GM (mask & ~mask_wm); normal = gradient of the GM distance map smoothed at ' ...
    '%g um. Radial structure: 3-D axis within %g deg of the normal. Tangential fiber: fiber-to-normal >= %g deg ' ...
    '(normal in-plane fraction >= %g). ALPS-consistent: radial structure, tangential fibers, dtheta > %g; its null ' ...
    'shuffles fiber angles across rows (structure, radial class and normal kept) and alps_excess = observed - null.\n' ...
    'Depth = distance to the nearest GM, i.e. gyral / subcortical WM depth (the blocks do not reach periventricular WM). ' ...
    'Junction-excluded sensitivity: vessel anchors > %g um from EPVS, EPVS anchors > %g um from vessel segments.\n' ...
    'excess = median(null) - median(observed): negative = more perpendicular than the null. Nulls: global shuffle, ' ...
    'shuffle within %g um blocks, smoothed fiber field (sigma %g um) shifted by %s um (%d directions).\n' ...
    'Tiles: %g um cubes on the full-volume grid; tile fiber direction = circular mean of all fiber voxels; tile ' ...
    'structure direction = principal axis of the orientation tensor of valid structure voxels; agreement = same ' ...
    'class (perpendicular / oblique / parallel) for tile dtheta and the median microscopic dtheta of its anchors.\n' ...
    'CIs: %g um blocks resampled within volume (N_BOOT %d). Replicated = both subjects same sign, CIs excluding 0. ' ...
    'n = 2 subjects; CIs describe these specimens only.\n'], TAG, datestr(now), ISO_DIR, AXIS_SOURCE, RET_FLOOR_PCTL, ...
    BOUNDARY_SKIP_UM, PRIMARY_MAX_UM, PERP_DEG, PAR_DEG, MAX_INCL_DEG, MIN_TUBE_COH, NORMAL_SIGMA_UM, RADIAL_MAX_DEG, ...
    TANG_MIN_DEG, NORMAL_MIN_INPLANE, PERP_DEG, JUNCTION_EXCL_VESSEL_UM, JUNCTION_EXCL_EPVS_UM, BLOCK_UM, FIELD_SIGMA_UM, mat2str(SHIFT_UM), N_SHIFT, TILE_UM, ...
    BLOCK_UM, N_BOOT);
if hasSeg
    fprintf(fid, ['Segments (= pieces): axis = principal axis of the orientation tensor (weights: tube coherence) ' ...
        'of voxels >= %g voxels deep inside the structure (thinner segments: their deepest voxels); fiber angle = ' ...
        'circular mean of all eligible optic-axis voxels <= %g um from the surface whose nearest structure voxel is in the ' ...
        'segment. Valid: >= %d optic-axis voxels, >= %d axis voxels, axis coherence >= %g, inclination < %g deg. ' ...
        'surfpair_* / geopair_*: the same segments with the surface-voxel axis / the voxel-cloud PCA axis. ' ...
        'anchor_minus_segment: median over segments of (median anchor dtheta - segment dtheta).\n' ...
        'Local (compare, then average): each fiber vs the interior axis nearest its surface voxel in the same ' ...
        'segment, averaged per segment (local_mean_dtheta); fixedaxis_mean_dtheta: the same fibers vs the ' ...
        'whole-segment axis. curvature_effect = local - fixedaxis; dispersion_effect = fixedaxis - segment dtheta ' ...
        '(per-fiber averages include fiber dispersion and drift toward 45 deg even for a straight segment).\n'], ...
        prm.segIntVox, prm.segFiberMax, prm.segMinOA, prm.segMinAxisVox, prm.segMinAxisCoh, prm.maxIncl);
end
if hasSlc
    fprintf(fid, ['Cross-sections: slabs %g um thick perpendicular to each segment''s primary axis; per slab, tensor-averaged ' ...
        'axis of its interior voxels vs doubled-angle circular mean of the eligible optic-axis voxels (no individual ' ...
        'fibers are identified) assigned to the segment in the same slab, <= %g um from the surface. Valid: segment ' ...
        'axis valid with coherence >= %g; >= %d slab axis voxels with coherence >= %g; slab axis inclined < %g deg ' ...
        'from the en-face plane (the optic axis is in-plane only); >= %d optic-axis voxels and shell coverage >= %g ' ...
        '(eligible / all non-structure voxels of the slab''s shell). Exclusions per volume: ' ...
        'C_cross_section_exclusions.csv. Vessel-level metrics use vessels with >= %d valid slabs; vw_* weight every ' ...
        'vessel equally; vw_q10..vw_q90 with region_contrast.csv give the frontal - occipital shift function. ' ...
        'Per-vessel vectors: segment_cross_sections.csv.\n'], ...
        prm.slSlice, prm.segFiberMax, prm.slMinSegCoh, prm.slMinStructVox, prm.minCoh, prm.maxIncl, prm.slMinOA, ...
        prm.slMinCover, prm.slMinSlabs);
end
if hasAlpha
    if strcmp(prm.alphaSource, 'retardance')
        asrc = sprintf('retardance, alpha = acos(sqrt(ret / ret_ref)), ret_ref = p%g of control WM per region', prm.retRefPctl);
    else
        asrc = sprintf('the inclination volume caa.(sub).(reg).%s (deg)', prm.alphaSource);
    end
    if prm.alphaUseFloor, afl = 'the phi voxels (retardance floor applied)'; else, afl = 'all WM voxels with finite retardance (no floor)'; end
    fprintf(fid, ['phi and alpha: phi = en-face angle (dtheta in every table is dphi); alpha = inclination from the ' ...
        'en-face plane, [0, 90] deg. Structure alpha = asin(|t3|) of its tensor axis (anchor: the voxel axis; segment: ' ...
        'interior axis; cross-section: slab axis). Fiber alpha from %s, mean over %s in the same distance window as phi; ' ...
        'its tilt direction is unknown. dalpha = |alphaS - alphaF|; excess_dalpha = median(null) - median(observed) with ' ...
        'alphaF shuffled (> 0 = co-inclined). gamma_min / gamma_max = 3-D structure-fiber angle for the two fiber tilt ' ...
        'signs: cos(gamma) = cos(aS)cos(aF)cos(dphi) +- sin(aS)sin(aF); the 3-D perpendicular fraction lies between ' ...
        'frac_gamma_min_perp and frac_gamma_max_perp. Alpha rows: coherent structure axis, no inclination limit (so the ' ...
        'en-face frac_perp and the 3-D fractions are on overlapping but different anchor sets). Tables: C_alpha_phi_anchor.csv, ' ...
        'C_alpha_phi_segment.csv; per-row values in segments_geometry.csv, segment_cross_sections.csv, D_tiles.csv.\n'], asrc, afl);
end
fclose(fid);
fprintf('Done. Output: %s\n', OUT_DIR);

%% ========================= Local functions ==================================

% ---- main figures ----

function make_main_figures(X, VOL, prm, OUT_DIR, opt)
    % Simplified main-text figures (lobe = colour, subject = marker, 95% block-bootstrap CIs):
    %   Fig 1 perpendicular geometry, Fig 2 configuration, Fig 3 depth (vessels; EPVS supplementary),
    %   Fig 4 MRI bridge, Fig 5 dtheta distributions (violins). Saved as PNG, SVG and .fig with one CSV of
    %   plotted values per figure.
    if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end
    rng(1);
    DEPTH_EDGES_UM = opt.depthEdges; N_BOOT = opt.nBoot; N_SHUFFLE = opt.nShuffle;
    EXAMPLE_VOLUME = opt.example; ROTATE_UPRIGHT = opt.rotate; FONT = opt.font;
    REG_COLOR = opt.regColor;
    REG_LABEL = struct('front', 'Frontal', 'occip', 'Occipital');
    CFG_COLOR = [0.75 0.10 0.10; 0.15 0.35 0.75; 0.70 0.70 0.70; 0.95 0.95 0.95];
    CFG_LABEL = {'ALPS-type: radial structure \perp tangential fibers', ...
                 'Reverse: tangential structure \perp radial fibers', 'Other perpendicular', 'Not perpendicular'};
    CLS_LABEL = {'Vessels', 'EPVS'};
    FIBER_COL = [0.10 0.65 0.65]; VESSEL_COL = [0.80 0.15 0.15]; CORTEX_COL = [0.80 0.80 0.80];
    set(groot, 'defaultAxesFontSize', FONT, 'defaultTextFontSize', FONT);
    nV = numel(VOL);
    SUBJ = unique({VOL.sub}, 'stable'); REGS = {'front', 'occip'};
    MK = {'o', 's', '^', 'd'};
    volOf = @(sub, reg) find(strcmp({VOL.sub}, sub) & strcmp({VOL.reg}, reg), 1);
    P = prm;

    % ---- statistics ----------------------------------------------------------------
    F1 = table(); F2 = table(); F3 = table(); F4 = table();
    perp  = nan(nV, 2, 3);       % (volume, class, [pt lo hi])
    nullP = nan(nV, 2);
    cfg   = nan(nV, 2, 4);       % configuration shares
    cfgN  = nan(nV, 2, 2);       % null shares for ALPS-type and reverse
    cfgCI = nan(nV, 2, 2, 2);    % CIs for ALPS-type and reverse
    nDep  = numel(DEPTH_EDGES_UM) - 1;
    dep   = nan(nV, 2, nDep, 3);
    for v = 1:nV
        A = X{v}.A;
        for c = 1:2
            T = A(A.valid & A.cls == c, :);
            if height(T) < P.minRows, continue; end
            isP = T.dtheta > P.perp;
            perp(v, c, :) = [mean(isP), boot_mean(isP, T.block, N_BOOT)];
            nl = zeros(N_SHUFFLE, 1); n = height(T);
            for k = 1:N_SHUFFLE, nl(k) = mean(axial_diff_deg(T.thetaF(randperm(n)), T.thetaS) > P.perp); end
            nullP(v, c) = mean(nl);
            F1 = [F1; table(string(VOL(v).sub), string(VOL(v).reg), string(CLS_LABEL{c}), n, ...
                perp(v, c, 1), perp(v, c, 2), perp(v, c, 3), nullP(v, c), ...
                'VariableNames', {'subject','region','class','n_anchors','frac_perp','lo','hi','shuffled_null'})]; %#ok<AGROW>

            % configurations (anchors where the cortical normal is mostly in-plane)
            U = T(isfinite(T.radS) & isfinite(T.fibN) & isfinite(T.thetaN), :);
            if height(U) >= P.minRows
                [k1, k2, k3] = config_flags(U.radS, U.fibN, U.dtheta, P);
                cfg(v, c, :) = [mean(k1), mean(k2), mean(k3 & ~k1 & ~k2), mean(~k3)];
                cfgCI(v, c, 1, :) = boot_mean(k1, U.block, N_BOOT);
                cfgCI(v, c, 2, :) = boot_mean(k2, U.block, N_BOOT);
                m = height(U); n1 = zeros(N_SHUFFLE, 1); n2 = n1;
                for k = 1:N_SHUFFLE
                    f = U.thetaF(randperm(m));
                    [a1, a2] = config_flags(U.radS, axial_diff_deg(f, U.thetaN), axial_diff_deg(f, U.thetaS), P);
                    n1(k) = mean(a1); n2(k) = mean(a2);
                end
                cfgN(v, c, :) = [mean(n1), mean(n2)];
                F2 = [F2; table(string(VOL(v).sub), string(VOL(v).reg), string(CLS_LABEL{c}), m, ...
                    cfg(v, c, 1), cfgCI(v, c, 1, 1), cfgCI(v, c, 1, 2), cfgN(v, c, 1), ...
                    cfg(v, c, 2), cfgCI(v, c, 2, 1), cfgCI(v, c, 2, 2), cfgN(v, c, 2), cfg(v, c, 3), cfg(v, c, 4), ...
                    'VariableNames', {'subject','region','class','n_anchors_inplane_normal','alps_type','alps_lo','alps_hi', ...
                    'alps_null','reverse','reverse_lo','reverse_hi','reverse_null','other_perp','not_perp'})]; %#ok<AGROW>
            end

            % depth
            b = discretize(T.depth_um, DEPTH_EDGES_UM);
            for k = 1:nDep
                m = b == k;
                if nnz(m) < P.minRows, continue; end
                dep(v, c, k, :) = [mean(isP(m)), boot_mean(isP(m), T.block(m), N_BOOT)];
                F3 = [F3; table(string(VOL(v).sub), string(VOL(v).reg), string(CLS_LABEL{c}), DEPTH_EDGES_UM(k), ...
                    DEPTH_EDGES_UM(k+1), nnz(m), dep(v, c, k, 1), dep(v, c, k, 2), dep(v, c, k, 3), ...
                    'VariableNames', {'subject','region','class','depth_lo_um','depth_hi_um','n_anchors','frac_perp','lo','hi'})]; %#ok<AGROW>
            end
        end
    end

    % tiles
    agr = nan(nV, 3); agrChance = nan(nV, 1); pv = nan(nV, 3);
    for v = 1:nV
        TL = X{v}.TL;
        if isempty(TL) || height(TL) == 0, continue; end
        TL = TL(~TL.inclined & isfinite(TL.cls_tile) & isfinite(TL.cls_micro), :);
        if height(TL) < P.minRows, continue; end
        ok = TL.cls_tile == TL.cls_micro;
        agr(v, :) = [mean(ok), boot_mean(ok, TL.block, N_BOOT)];
        pt = histcounts(TL.cls_tile, 0.5:1:3.5, 'Normalization', 'probability');
        pm = histcounts(TL.cls_micro, 0.5:1:3.5, 'Normalization', 'probability');
        agrChance(v) = sum(pt .* pm);                     % agreement expected if the two were unrelated
        pv(v, :) = 100 * prctile(TL.pv_total, [50 25 75]);
        F4 = [F4; table(string(VOL(v).sub), string(VOL(v).reg), height(TL), agr(v, 1), agr(v, 2), agr(v, 3), ...
            agrChance(v), pv(v, 1), pv(v, 2), pv(v, 3), ...
            'VariableNames', {'subject','region','n_tiles','agreement','lo','hi','chance_agreement', ...
            'pv_median_pct','pv_q25_pct','pv_q75_pct'})]; %#ok<AGROW>
    end
    writetable(F1, fullfile(OUT_DIR, 'fig1_perpendicular.csv'));
    writetable(F2, fullfile(OUT_DIR, 'fig2_configuration.csv'));
    writetable(F3, fullfile(OUT_DIR, 'fig3_depth.csv'));
    writetable(F4, fullfile(OUT_DIR, 'fig4_mri_bridge.csv'));

    % ---- Fig 1: is there a perpendicular geometry? ----
    f = figure('Color', 'w', 'Position', [60 60 1250 430]);
    tl = tiledlayout(f, 1, 3, 'TileSpacing', 'loose', 'Padding', 'compact');
    ax = nexttile(tl); draw_dtheta_schematic(ax, FIBER_COL, VESSEL_COL, P.perp); panel(ax, 'A');
    for c = 1:2
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
        paired_plot(ax, squeeze(perp(:, c, :)) * 100, nullP(:, c) * 100, SUBJ, VOL, volOf, REG_COLOR, MK);
        yline(ax, 100 * (90 - P.perp) / 90, 'k:', 'chance', 'LabelHorizontalAlignment', 'left', 'FontSize', FONT - 1);
        ylim(ax, [0 80]); ylabel(ax, sprintf('%% of anchors with \\Delta\\theta > %d°', P.perp));
        title(ax, CLS_LABEL{c}); panel(ax, char('A' + c));
    end
    lg = legend_subjects(nexttile(tl, 3), SUBJ, MK); lg.Location = 'northeast';
    save_main(f, OUT_DIR, 'Fig1_perpendicular_geometry');

    % ---- Fig 5: distribution of dtheta, vessel vs EPVS by region (subject level and both subjects) ----
    % same anchors as Fig 1 (valid vessel / EPVS anchors); violins = kernel density (reflected at 0 and 90),
    % white dot = median, black bar = interquartile range. Both subjects: equal weight per subject.
    VEDGE = 0:0.25:90; BW = 2; if isfield(opt, 'violinBw'), BW = opt.violinBw; end
    nSubj = numel(SUBJ); GRP = [num2cell(1:nSubj), {1:nSubj}];
    VS = cell(numel(GRP), 2, 2); F5 = table(); maxD = 0;
    for g = 1:numel(GRP)
        for r = 1:2
            for c = 1:2
                Dg = {}; Bg = {};
                for s = GRP{g}
                    v = volOf(SUBJ{s}, REGS{r}); if isempty(v), continue; end
                    A = X{v}.A; m = A.valid & A.cls == c;
                    if nnz(m) < P.minRows, continue; end
                    Dg{end+1} = A.dtheta(m); Bg{end+1} = A.block(m); %#ok<AGROW>
                end
                S = violin_stats(Dg, Bg, N_BOOT, BW, VEDGE, [P.par P.perp]); VS{g, r, c} = S;
                if isempty(S.dens), continue; end
                maxD = max(maxD, max(S.dens));
                if g <= nSubj, gname = string(SUBJ{g}); else, gname = "both (equal weight)"; end
                F5 = [F5; table(gname, string(REGS{r}), string(CLS_LABEL{c}), numel(Dg), S.n, S.q(2), S.ci(1), S.ci(2), ...
                    S.q(1), S.q(3), S.fperp, S.fpar, 'VariableNames', {'subjects','region','class','n_subjects', ...
                    'n_anchors','median_dtheta','median_lo','median_hi','q25','q75','frac_perp','frac_par'})]; %#ok<AGROW>
            end
        end
    end
    writetable(F5, fullfile(OUT_DIR, 'fig5_dtheta_violins.csv'));
    f = figure('Color', 'w', 'Position', [60 60 420 * numel(GRP) + 100 480]);
    tl = tiledlayout(f, 1, numel(GRP), 'TileSpacing', 'compact', 'Padding', 'compact');
    CLS_ALPHA = [0.85 0.30]; DX = [-0.21 0.21]; HW = 0.19;
    for g = 1:numel(GRP)
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
        yline(ax, P.par, 'k:'); yline(ax, P.perp, 'k:');
        for r = 1:2
            for c = 1:2
                S = VS{g, r, c}; if isempty(S) || isempty(S.dens), continue; end
                x = r + DX(c); col = REG_COLOR.(REGS{r});
                draw_violin(ax, x, S, HW / maxD, col, CLS_ALPHA(c));
                text(ax, x, 93, sprintf('%s', compact_n(S.n)), 'HorizontalAlignment', 'center', 'FontSize', FONT - 3, ...
                    'Color', [0.35 0.35 0.35]);
            end
        end
        set(ax, 'XTick', [1 2], 'XTickLabel', {'Frontal', 'Occipital'}, 'YTick', 0:15:90);
        xlim(ax, [0.45 2.55]); ylim(ax, [0 97]);
        if g == 1, ylabel(ax, '\Delta\theta structure axis – fiber optic axis (deg)'); end
        if g <= nSubj, title(ax, SUBJ{g}); else, title(ax, 'Both subjects (equal weight)'); end
        panel(ax, char('A' + g - 1));
    end
    hl = gobjects(3, 1);
    hl(1) = patch(ax, nan, nan, [0.5 0.5 0.5], 'FaceAlpha', CLS_ALPHA(1), 'EdgeColor', [0.3 0.3 0.3]);
    hl(2) = patch(ax, nan, nan, [0.5 0.5 0.5], 'FaceAlpha', CLS_ALPHA(2), 'EdgeColor', [0.3 0.3 0.3]);
    hl(3) = plot(ax, nan, nan, 'k:');
    lgd = legend(ax, hl, {'Vessels (left of each pair)', 'EPVS (right)', ...
        sprintf('Parallel < %d° / perpendicular > %d°', P.par, P.perp)}, 'Box', 'off');
    lgd.Layout.Tile = 'south'; lgd.NumColumns = 3;
    title(tl, sprintf('\\Delta\\theta per anchor (numbers: anchors; dot: median, bar: IQR; kernel SD %g°)', BW));
    save_main(f, OUT_DIR, 'Fig5_dtheta_violins');

    % ---- Fig 2: which configuration? ----
    f = figure('Color', 'w', 'Position', [60 60 1350 470]);
    tl = tiledlayout(f, 1, 3, 'TileSpacing', 'loose', 'Padding', 'compact');
    ax = nexttile(tl); draw_config_schematic(ax, FIBER_COL, VESSEL_COL, CORTEX_COL, CFG_COLOR); panel(ax, 'A');
    order = [volOf(SUBJ{1}, 'front'), volOf(SUBJ{1}, 'occip'), volOf(SUBJ{2}, 'front'), volOf(SUBJ{2}, 'occip')];
    xl = arrayfun(@(v) sprintf('%s\\newline%s', VOL(v).sub, REG_LABEL.(VOL(v).reg)), order, 'UniformOutput', false);
    for c = 1:2
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
        S = 100 * squeeze(cfg(order, c, :));
        hb = bar(ax, 1:numel(order), S, 0.65, 'stacked', 'EdgeColor', [0.4 0.4 0.4]);
        for q = 1:4, hb(q).FaceColor = CFG_COLOR(q, :); end
        for i = 1:numel(order)
            v = order(i);
            plot(ax, i + [-0.33 0.33], 100 * cfgN(v, c, 1) * [1 1], 'k-', 'LineWidth', 2);              % ALPS-type null
            plot(ax, i + [-0.33 0.33], 100 * (cfg(v, c, 1) + cfgN(v, c, 2)) * [1 1], 'k--', 'LineWidth', 1.5);  % reverse null
        end
        set(ax, 'XTick', 1:numel(order), 'XTickLabel', xl); xlim(ax, [0.4 numel(order) + 0.6]); ylim(ax, [0 100]);
        ylabel(ax, '% of anchors'); title(ax, CLS_LABEL{c}); panel(ax, char('A' + c));
    end
    lgd = legend(ax, [hb, plot(ax, nan, nan, 'k-', 'LineWidth', 2), plot(ax, nan, nan, 'k--', 'LineWidth', 1.5)], ...
        [CFG_LABEL, {'Chance level of the ALPS-type share', 'Chance level of the reverse share'}], 'Box', 'off');
    lgd.Layout.Tile = 'south'; lgd.NumColumns = 3;
    save_main(f, OUT_DIR, 'Fig2_configuration');

    % ---- Fig 3: depth (vessels main, EPVS supplementary) ----
    dlab = edge_labels(DEPTH_EDGES_UM);
    for c = 1:2
        f = figure('Color', 'w', 'Position', [60 60 900 420]);
        tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
        for r = 1:2
            ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off'); h = gobjects(numel(SUBJ), 1);
            for s = 1:numel(SUBJ)
                v = volOf(SUBJ{s}, REGS{r}); if isempty(v), continue; end
                d = squeeze(dep(v, c, :, :)) * 100; x = (1:nDep)' + (s - 1.5) * 0.08;
                h(s) = errorbar(ax, x, d(:, 1), d(:, 1) - d(:, 2), d(:, 3) - d(:, 1), '-', 'Marker', MK{s}, ...
                    'Color', REG_COLOR.(REGS{r}), 'MarkerFaceColor', REG_COLOR.(REGS{r}), 'MarkerEdgeColor', 'k', ...
                    'MarkerSize', 8, 'LineWidth', 1.6, 'CapSize', 6);
            end
            yline(ax, 100 * (90 - P.perp) / 90, 'k:', 'chance', 'LabelHorizontalAlignment', 'left', 'FontSize', FONT - 1);
            set(ax, 'XTick', 1:nDep, 'XTickLabel', dlab); xlim(ax, [0.6 nDep + 0.4]); ylim(ax, [0 80]);
            xlabel(ax, 'Depth below the gray/white boundary (\mum)');
            ylabel(ax, sprintf('%% of anchors with \\Delta\\theta > %d°', P.perp));
            title(ax, REG_LABEL.(REGS{r})); panel(ax, char('A' + r - 1));
            if r == 1, legend(ax, h(isgraphics(h)), SUBJ(isgraphics(h)), 'Location', 'northwest', 'Box', 'off'); end
        end
        title(tl, sprintf('%s: perpendicular geometry vs depth', CLS_LABEL{c}));
        if c == 1, save_main(f, OUT_DIR, 'Fig3_depth_vessels'); else, save_main(f, OUT_DIR, 'FigS_depth_EPVS'); end
    end

    % ---- Fig 4: what would MRI see? ----
    % A: native 20 um - each perivascular fiber voxel coloured by the geometry of its own vessel / EPVS
    % B: the same slice as MRI would sample it - one geometry per 1 mm voxel (tile layer containing z)
    f = figure('Color', 'w', 'Position', [60 60 1500 520]);
    tl = tiledlayout(f, 1, 4, 'TileSpacing', 'loose', 'Padding', 'compact');
    ex = find(strcmp({VOL.name}, EXAMPLE_VOLUME), 1); if isempty(ex), ex = 1; end
    TL = X{ex}.TL; nT = X{ex}.info.nTiles; Tv = max(1, round(prm.tile / prm.vox));
    CLS_RGB = [0.80 0.20 0.15; 0.95 0.78 0.35; 0.15 0.40 0.80];          % perpendicular, oblique, parallel
    % codes: 1 outside, 2 GM, 3 WM, 4 vessel/EPVS, 5-7 geometry class
    cmapS = [1 1 1; 0.70 0.70 0.70; 0.92 0.92 0.92; 0.15 0.15 0.15; CLS_RGB];
    k = 0; if ROTATE_UPRIGHT, k = rot_k(VOL(ex).sub, VOL(ex).reg); end
    M = opt.micro;
    if ~isempty(M) && ~isempty(TL) && height(TL) > 0
        kz = ceil(M.z / Tv);
        m = TL.tk == kz & ~TL.inclined & isfinite(TL.cls_tile);
        Mt = zeros(nT(1), nT(2)); Mt(sub2ind(nT(1:2), TL.ti(m), TL.tj(m))) = TL.cls_tile(m);
        Up = kron(Mt, ones(Tv)); Up = Up(1:size(M.base, 1), 1:size(M.base, 2));
        IB = M.base; sel_ = M.base > 1 & Up > 0; IB(sel_) = 4 + Up(sel_);
        IMG = {M.img, IB}; c1 = M.crop{1}; c2 = M.crop{2};
        TTL = {sprintf('Native %g \\mum: fibers \\leq%g \\mum from each vessel / EPVS', prm.vox, prm.primaryMax), ...
               sprintf('%g mm voxels (layer %d, sections %d-%d)', prm.tile / 1000, kz, (kz - 1) * Tv + 1, kz * Tv)};
        for q = 1:2
            ax = nexttile(tl); I = IMG{q}(c1, c2); szI = size(I);
            image(ax, rot90(I, k)); colormap(ax, cmapS); axis(ax, 'image'); axis(ax, 'off'); hold(ax, 'on');
            % 1 mm tile grid (full-volume grid, cropped)
            gr = (Tv:Tv:size(M.base, 1)) + 0.5 - (c1(1) - 1); gr = gr(gr > 0.5 & gr < szI(1) + 0.5);
            gc = (Tv:Tv:size(M.base, 2)) + 0.5 - (c2(1) - 1); gc = gc(gc > 0.5 & gc < szI(2) + 0.5);
            for g = gr, P2 = rot_rc([g 0.5; g szI(2) + 0.5], k, szI); plot(ax, P2(:, 2), P2(:, 1), '-', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.3); end
            for g = gc, P2 = rot_rc([0.5 g; szI(1) + 0.5 g], k, szI); plot(ax, P2(:, 2), P2(:, 1), '-', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.3); end
            szR = size(rot90(I, k));
            plot(ax, [0.04 * szR(2), 0.04 * szR(2) + Tv], 0.97 * szR(1) * [1 1], 'k-', 'LineWidth', 3);
            text(ax, 0.04 * szR(2) + Tv / 2, 0.97 * szR(1), '1 mm', 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'bottom');
            title(ax, TTL{q}); panel(ax, char('A' + q - 1));
        end
        hp = gobjects(4, 1); lab = {'Perpendicular (>60°)', 'Oblique', 'Parallel (<30°)', 'Vessel / EPVS (panel A)'};
        for q = 1:4, hp(q) = patch(ax, nan, nan, cmapS(q + 4 - (q == 4) * 4, :), 'EdgeColor', [0.4 0.4 0.4]); end
        lg = legend(ax, hp, lab, 'Box', 'off', 'NumColumns', 2); lg.Location = 'southoutside';
        title(tl, sprintf('%s, section %d: the same tissue at microscopic and MRI resolution', VOL(ex).name, M.z));
        fprintf('Fig 4 slice %d: perivascular fiber voxels perpendicular %.1f%%, oblique %.1f%%, parallel %.1f%% (n = %d)\n', ...
            M.z, 100 * M.frac(1), 100 * M.frac(2), 100 * M.frac(3), M.nFib);
    elseif ~isempty(TL) && height(TL) > 0
        % fallback: no volume / tensor files - both maps on the tile grid
        cmap = [1 1 1; CLS_RGB];
        kz = mode(TL.tk); if isfield(opt, 'exampleZ') && ~isempty(opt.exampleZ), kz = ceil(opt.exampleZ / Tv); end
        m = TL.tk == kz & ~TL.inclined;
        TTL = {'Microscopic, summarised per tile', sprintf('%g mm voxels', prm.tile / 1000)};
        VAL = {TL.cls_micro(m), TL.cls_tile(m)};
        for q = 1:2
            ax = nexttile(tl); Mq = zeros(nT(1), nT(2)); val = VAL{q}; val(~isfinite(val)) = 0;
            Mq(sub2ind(nT(1:2), TL.ti(m), TL.tj(m))) = val;
            image(ax, rot90(Mq, k) + 1); colormap(ax, cmap); axis(ax, 'image'); axis(ax, 'off');
            title(ax, TTL{q}); panel(ax, char('A' + q - 1));
        end
        hp = gobjects(3, 1); lab = {'Perpendicular (>60°)', 'Oblique', 'Parallel (<30°)'};
        for q = 1:3, hp(q) = patch(ax, nan, nan, cmap(q + 1, :), 'EdgeColor', [0.4 0.4 0.4]); end
        lg = legend(ax, hp, lab, 'Box', 'off'); lg.Location = 'southoutside';
        title(tl, sprintf('%s, %g mm layer %d', VOL(ex).name, prm.tile / 1000, kz));
    end
    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
    paired_plot(ax, agr * 100, agrChance * 100, SUBJ, VOL, volOf, REG_COLOR, MK);
    ylim(ax, [0 100]); ylabel(ax, '% of tiles: 1 mm geometry = microscopic geometry');
    title(ax, 'Agreement (dash: chance)'); panel(ax, 'C');
    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
    paired_plot(ax, pv, nan(nV, 1), SUBJ, VOL, volOf, REG_COLOR, MK);
    ylabel(ax, 'Vessel + EPVS volume per 1 mm voxel (%)'); ylim(ax, [0 max(2, ceil(max(pv(:)) + 0.5))]);
    title(ax, 'Median (bars: interquartile range)'); panel(ax, 'D');
    lg = legend_subjects(ax, SUBJ, MK); lg.Location = 'northeast';
    save_main(f, OUT_DIR, 'Fig4_mri_bridge');

    % ---- Supplementary: en-face maps of the Fig 4 section, native and 1 mm ----
    if isfield(opt, 'supp') && ~isempty(opt.supp)
        draw_supp_enface(opt.supp, VOL(ex).name, k, prm, opt.musLabel, OUT_DIR);
    end

    fprintf('Main figures: %s\n', OUT_DIR);
end

% ---- main-figure helpers ----

function [alps, rev, isPerp] = config_flags(radS, fibN, dtheta, P)
    isPerp = dtheta > P.perp;
    alps = radS <= P.radMax & fibN >= P.tangMin & isPerp;                 % radial structure, tangential fibers
    rev  = radS >= 90 - P.radMax & fibN <= 90 - P.tangMin & isPerp;       % tangential structure, radial fibers
end

function ci = boot_mean(x, block, nBoot)
    % 95% CI of mean(x) with spatial blocks resampled
    x = double(x(:)); [~, ~, g] = unique(block(:)); nU = max(g);
    S = accumarray(g, x, [nU 1]); N = accumarray(g, 1, [nU 1]); r = nan(nBoot, 1);
    for b = 1:nBoot
        w = accumarray(randi(nU, nU, 1), 1, [nU 1]);
        r(b) = (w' * S) / (w' * N);
    end
    ci = prctile(r, [2.5 97.5]);
end

function paired_plot(ax, Y, ref, SUBJ, VOL, volOf, REG_COLOR, MK)
    % frontal (x = 1) vs occipital (x = 2) per subject: dots with CIs joined by a line; dash = reference
    regs = {'front', 'occip'}; dx = linspace(-0.08, 0.08, numel(SUBJ));
    for s = 1:numel(SUBJ)
        vv = [volOf(SUBJ{s}, 'front'), volOf(SUBJ{s}, 'occip')];
        if numel(vv) < 2, continue; end
        x = [1 2] + dx(s);
        plot(ax, x, Y(vv, 1), '-', 'Color', [0.55 0.55 0.55], 'LineWidth', 1.2);
        for r = 1:2
            v = vv(r); col = REG_COLOR.(regs{r});
            errorbar(ax, x(r), Y(v, 1), Y(v, 1) - Y(v, 2), Y(v, 3) - Y(v, 1), 'Marker', MK{s}, 'Color', col, ...
                'MarkerFaceColor', col, 'MarkerEdgeColor', 'k', 'MarkerSize', 9, 'LineWidth', 1.6, 'CapSize', 7);
            if isfinite(ref(v)), plot(ax, x(r) + [-0.1 0.1], ref(v) * [1 1], 'k-', 'LineWidth', 2); end
        end
    end
    set(ax, 'XTick', [1 2], 'XTickLabel', {'Frontal', 'Occipital'}); xlim(ax, [0.5 2.5]);
end

function lg = legend_subjects(ax, SUBJ, MK)
    hold(ax, 'on'); h = gobjects(numel(SUBJ), 1);
    for s = 1:numel(SUBJ)
        h(s) = plot(ax, nan, nan, MK{s}, 'MarkerFaceColor', [0.6 0.6 0.6], 'MarkerEdgeColor', 'k', 'MarkerSize', 8, 'LineStyle', 'none');
    end
    lg = legend(ax, h, SUBJ, 'Box', 'off');
end

function draw_dtheta_schematic(ax, fcol, vcol, perpDeg)
    hold(ax, 'on'); axis(ax, 'equal'); axis(ax, 'off'); xlim(ax, [-1.2 1.2]); ylim(ax, [-1.25 1.25]);
    a = deg2rad(15);                                    % fiber direction
    for o = -0.6:0.2:0.6
        p = [-sin(a) cos(a)] * o;
        plot(ax, p(1) + [-1 1] * cos(a), p(2) + [-1 1] * sin(a), '-', 'Color', fcol, 'LineWidth', 1.5);
    end
    b = deg2rad(85);                                    % vessel direction
    plot(ax, [-1 1] * cos(b) * 1.1, [-1 1] * sin(b) * 1.1, '-', 'Color', vcol, 'LineWidth', 7);
    t = linspace(a, b, 40); plot(ax, 0.45 * cos(t), 0.45 * sin(t), 'k-', 'LineWidth', 1.2);
    text(ax, 0.5 * cos((a + b) / 2) + 0.05, 0.5 * sin((a + b) / 2), '\Delta\theta', 'FontWeight', 'bold');
    text(ax, -1.15, -1.1, {'\\Delta\\theta = angle between the vessel/EPVS axis and the local fibers', ...
        sprintf('0° parallel, 90° perpendicular; random: %.0f%% exceed %d°', 100 * (90 - perpDeg) / 90, perpDeg)}, ...
        'VerticalAlignment', 'top', 'FontSize', 9);
    text(ax, 0.75, 0.25, 'fibers', 'Color', fcol); text(ax, 0.12, 1.05, 'vessel', 'Color', vcol);
    title(ax, 'Measure');
end

function draw_config_schematic(ax, fcol, vcol, ccol, cfgCol)
    hold(ax, 'on'); axis(ax, 'equal'); axis(ax, 'off'); xlim(ax, [0 2.2]); ylim(ax, [-0.25 1.35]);
    ttl = {'ALPS-type', 'Reverse'};
    for i = 1:2
        x0 = (i - 1) * 1.15;
        patch(ax, x0 + [0 1 1 0], [1 1 1.2 1.2], ccol, 'EdgeColor', 'none');          % cortex
        text(ax, x0 + 0.5, 1.1, 'cortex', 'HorizontalAlignment', 'center', 'FontSize', 9);
        if i == 1      % radial vessel, tangential fibers
            for y = 0.15:0.15:0.8, plot(ax, x0 + [0.05 0.95], [y y], '-', 'Color', fcol, 'LineWidth', 1.5); end
            plot(ax, x0 + [0.5 0.5], [0.05 0.95], '-', 'Color', vcol, 'LineWidth', 6);
        else           % tangential vessel, radial fibers
            for x = 0.15:0.15:0.85, plot(ax, x0 + [x x], [0.05 0.95], '-', 'Color', fcol, 'LineWidth', 1.5); end
            plot(ax, x0 + [0.05 0.95], [0.5 0.5], '-', 'Color', vcol, 'LineWidth', 6);
        end
        rectangle(ax, 'Position', [x0 -0.2 1 0.12], 'FaceColor', cfgCol(i, :), 'EdgeColor', 'none');
        text(ax, x0 + 0.5, -0.05, ttl{i}, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'VerticalAlignment', 'bottom');
    end
    title(ax, 'Configurations');
end

function S = violin_stats(D, B, nBoot, bw, edges, thr)
    % D, B: cells (one per subject) of dtheta and block ids; subjects get equal weight.
    % Returns the density on the bin centres (pdf per deg, Gaussian kernel SD bw reflected at the
    % range ends), quartiles, 95% block-bootstrap CI of the median, and threshold fractions.
    ctr = (edges(1:end-1) + edges(2:end)) / 2; nb = numel(ctr); dx = edges(2) - edges(1);
    S = struct('y', ctr, 'dens', [], 'q', nan(1, 3), 'ci', [NaN NaN], 'n', 0, 'fperp', NaN, 'fpar', NaN);
    H = {}; n = 0;
    for g = 1:numel(D)
        d = D{g}(:); b = B{g}(:); ok = isfinite(d); d = d(ok); b = b(ok);
        if isempty(d), continue; end
        [~, ~, u] = unique(b); k = discretize(min(max(d, edges(1)), edges(end)), edges);
        H{end+1} = accumarray([u k], 1, [max(u) nb]); n = n + numel(d); %#ok<AGROW>
    end
    if isempty(H), return; end
    p = zeros(1, nb);
    for g = 1:numel(H), h = sum(H{g}, 1); p = p + h / sum(h) / numel(H); end
    S.n = n; S.q = hist_quant(p, edges, [0.25 0.5 0.75]);
    S.fpar = sum(p(ctr < thr(1))); S.fperp = sum(p(ctr > thr(2)));
    % reflected Gaussian kernel density
    sg = bw / dx; K = min(ceil(4 * sg), nb - 1); ker = exp(-0.5 * ((-K:K) / sg) .^ 2); ker = ker / sum(ker);
    pr = [fliplr(p(1:K)), p, fliplr(p(end - K + 1:end))];
    sm = conv(pr, ker, 'same'); S.dens = sm(K + 1:K + nb) / dx;
    % median CI: blocks resampled within each subject
    med = nan(nBoot, 1);
    for r = 1:nBoot
        pb = zeros(1, nb);
        for g = 1:numel(H)
            nU = size(H{g}, 1); w = accumarray(randi(nU, nU, 1), 1, [nU 1]);
            h = w' * H{g}; pb = pb + h / sum(h) / numel(H);
        end
        med(r) = hist_quant(pb, edges, 0.5);
    end
    S.ci = prctile(med, [2.5 97.5]);
end

function q = hist_quant(p, edges, qs)
    c = [0, cumsum(p(:)')]; c = c / c(end);
    [cu, ia] = unique(c, 'stable');
    q = interp1(cu, edges(ia), qs);
end

function draw_violin(ax, x, S, scale, col, alpha)
    w = scale * S.dens; y = S.y; keep = w > 1e-3 * max(w);
    lo = find(keep, 1); hi = find(keep, 1, 'last'); y = y(lo:hi); w = w(lo:hi);
    fill(ax, [x - w, fliplr(x + w)], [y, fliplr(y)], col, 'FaceAlpha', alpha, 'EdgeColor', 0.6 * col, 'LineWidth', 0.8);
    plot(ax, [x x], S.q([1 3]), 'k-', 'LineWidth', 3.5);
    plot(ax, x, S.q(2), 'o', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'MarkerSize', 6);
end

function s = compact_n(n)
    if n >= 1e4, s = sprintf('%.0fk', n / 1e3); elseif n >= 1e3, s = sprintf('%.1fk', n / 1e3); else, s = sprintf('%d', n); end
end

function panel(ax, letter)
    text(ax, -0.14, 1.07, letter, 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 15);
end

function M = micro_slice_map(V, TV, z, prm, floorB)
    % Native-resolution geometry map of one dim-3 section, with the anchor definition of prep_volume:
    % each eligible fiber voxel is assigned to its nearest vessel / EPVS voxel; the anchor's fiber angle is
    % the circular mean of its fibers between BOUNDARY_SKIP_UM and PRIMARY_MAX_UM; its class follows the
    % angle to the anchor's axis (AXIS_SOURCE). A slab of +-3 x PRIMARY_MAX around z is enough for exact
    % nearest-structure assignment of every fiber that belongs to an anchor seen on the section.
    szF = size(V.mask_wm); if numel(szF) < 3, szF(3) = 1; end
    z = min(max(round(z), 1), szF(3));
    hz = 3 * ceil(prm.primaryMax / prm.vox) + 1;
    zs = max(1, z - hz):min(szF(3), z + hz); zc = z - zs(1) + 1;
    if isfield(V, 'mask'), tis = logical(V.mask(:, :, zs)); else, tis = true([szF(1:2) numel(zs)]); end
    wm = logical(V.mask_wm(:, :, zs)) & tis; sz = size(wm); if numel(sz) < 3, sz(3) = 1; end
    th = single(decode_orient(V.orient(:, :, zs), prm.units, wm));
    ret = single(V.ret_full(:, :, zs));
    SR = struct_rows(TV);
    in = SR.sub(:, 3) >= zs(1) & SR.sub(:, 3) <= zs(end);
    sub = SR.sub(in, :); sub(:, 3) = sub(:, 3) - zs(1) + 1;
    if strcmp(prm.axisSource, 'piece'), ax = SR.axP(in, :); coh = SR.cohP(in); else, ax = SR.axV(in, :); coh = SR.cohV(in); end
    li = sub2ind(sz, sub(:, 1), sub(:, 2), sub(:, 3));
    comb = false(sz); comb(li) = true;
    rowS = zeros(sz, 'uint32'); rowS(li) = 1:numel(li);
    elig = wm & ~comb & isfinite(th) & isfinite(ret) & ret >= floorB; clear ret
    % background of the section
    base = ones(sz(1:2)); t0 = tis(:, :, zc); w0 = wm(:, :, zc);
    base(t0 & ~w0) = 2; base(w0) = 3; img = base; img(comb(:, :, zc)) = 4;
    frac = nan(1, 3); nFib = 0;
    if any(comb(:))
        [dS, iS] = bwdist(comb); dS = double(dS) * prm.vox;
        lo = floor(prm.skip / prm.shell) * prm.shell; hi = round(prm.primaryMax / prm.shell) * prm.shell;
        fv = find(elig & dS > lo & dS <= hi); clear dS
        aS = double(rowS(iS(fv))); clear iS
        [aU, ~, pid] = unique(aS);
        t2 = 2 * double(th(fv));
        C = accumarray(pid, cos(t2)); S = accumarray(pid, sin(t2)); N = accumarray(pid, 1);
        thF = mod(rad2deg(0.5 * atan2(S, C)), 180);
        [thS, incl] = axis_angles(ax(aU, :), prm);
        dth = axial_diff_deg(thF, thS);
        ok = N >= prm.minVox & coh(aU) >= prm.minCoh & incl < prm.maxIncl & isfinite(dth);
        cls = geom_class(dth, prm); cls(~ok) = NaN;
        [f1, f2, f3] = ind2sub(sz, fv);
        on = f3 == zc & isfinite(cls(pid));
        c = cls(pid(on)); img(sub2ind(sz(1:2), f1(on), f2(on))) = 4 + c;
        nFib = numel(c); frac = [mean(c == 1), mean(c == 2), mean(c == 3)];
    end
    [r1, r2] = find(t0);
    if isempty(r1), crop = {1:sz(1), 1:sz(2)};
    else, crop = {max(1, min(r1) - 5):min(sz(1), max(r1) + 5), max(1, min(r2) - 5):min(sz(2), max(r2) + 5)}; end
    M = struct('z', z, 'img', img, 'base', base, 'crop', {crop}, 'frac', frac, 'nFib', nFib);
end

function S = supp_enface_maps(V, TV, z, prm, floorB, useCls, slabUm, minFibFrac)
    % En-face maps of section z (native) and of the 1 mm layer containing it (downsampled, on the
    % full-volume tile grid used by the analysis). Angles in the orient convention (deg, [0, 180)).
    szF = size(V.mask_wm); if numel(szF) < 3, szF(3) = 1; end
    z = min(max(round(z), 1), szF(3)); n = szF(1:2);
    Tv = max(1, round(prm.tile / prm.vox)); nTl = ceil(szF / Tv); kz = ceil(z / Tv); nT2 = prod(nTl(1:2));
    SR = struct_rows(TV);
    if strcmp(prm.axisSource, 'piece'), ax = SR.axP; coh = SR.cohP; else, ax = SR.axV; coh = SR.cohV; end
    [thS, incl] = axis_angles(ax, prm);
    okS = coh >= prm.minCoh & incl < prm.maxIncl & isfinite(thS);
    useS = ismember(SR.cls, useCls);
    tisOf = @(zz) tis_section(V, zz, n);
    % ---- native section ----
    tis = tisOf(z); wm = logical(V.mask_wm(:, :, z)) & tis;
    if isfield(V, 'mus'), mus = double(V.mus(:, :, z)); else, mus = nan(n); end
    h = round(slabUm / prm.vox);
    r = find(useS & abs(SR.sub(:, 3) - z) <= h);
    [~, o] = sort(abs(SR.sub(r, 3) - z), 'descend'); r = r(o);           % nearest section written last
    li = sub2ind(n, SR.sub(r, 1), SR.sub(r, 2));
    vesAng = nan(n); vesOk = false(n); ves = false(n);
    vesAng(li) = thS(r); vesOk(li) = okS(r); ves(li) = true; ves = ves & tis; vesOk = vesOk & ves;
    [fibAng, fibOk] = fiber_section(V, z, wm, SR, prm, floorB, n);
    % ---- 1 mm layer: tissue / WM fractions and fiber circular mean ----
    zl = (kz - 1) * Tv + 1 : min(kz * Tv, szF(3));
    [I1, I2] = ndgrid(1:n(1), 1:n(2)); t2d = sub2ind(nTl(1:2), ceil(I1 / Tv), ceil(I2 / Tv)); clear I1 I2
    nVox = accumarray(t2d(:), 1, [nT2 1]) * numel(zl);
    nTis = zeros(nT2, 1); nWm = nTis; C = nTis; Sn = nTis; Nf = nTis;
    for zz = zl
        tz = tisOf(zz); wz = logical(V.mask_wm(:, :, zz)) & tz;
        [az, oz] = fiber_section(V, zz, wz, SR, prm, floorB, n);
        nTis = nTis + accumarray(t2d(tz), 1, [nT2 1]); nWm = nWm + accumarray(t2d(wz), 1, [nT2 1]);
        t2 = 2 * deg2rad(az(oz)); tt = t2d(oz);
        C = C + accumarray(tt, cos(t2), [nT2 1]); Sn = Sn + accumarray(tt, sin(t2), [nT2 1]);
        Nf = Nf + accumarray(tt, 1, [nT2 1]);
    end
    isT = nTis >= 0.5 * nVox; isW = isT & nWm >= prm.tileMinWM * max(nTis, 1);
    fibT = mod(0.5 * atan2d(Sn, C), 180); RT = hypot(C, Sn) ./ max(Nf, 1);
    fibTok = isW & Nf >= minFibFrac * nWm & Nf > 0;
    % ---- 1 mm layer: structure orientation tensor (valid-coherence voxels, as in the tile analysis) ----
    rl = find(useS & coh >= prm.minCoh & all(isfinite(ax), 2) & SR.sub(:, 3) >= zl(1) & SR.sub(:, 3) <= zl(end));
    ts = sub2ind(nTl(1:2), ceil(SR.sub(rl, 1) / Tv), ceil(SR.sub(rl, 2) / Tv));
    u = ax(rl, :) ./ vecnorm(ax(rl, :), 2, 2);
    pairs = [1 1; 1 2; 1 3; 2 2; 2 3; 3 3]; Jv = zeros(nT2, 6);
    for p = 1:6, Jv(:, p) = accumarray(ts, u(:, pairs(p, 1)) .* u(:, pairs(p, 2)), [nT2 1]); end
    nSv = accumarray(ts, 1, [nT2 1]);
    vesT = nan(nT2, 1); inclT = nan(nT2, 1); cohT = nan(nT2, 1);
    hv = find(isW & nSv >= prm.tileMinStruct);
    if ~isempty(hv)
        [e1, lam] = orient_axis(Jv(hv, :));
        vesT(hv) = rad2deg(display_to_conv(atan2(-e1(:, 1), e1(:, 2)), prm.zeroAxis, prm.ccw));
        inclT(hv) = asind(min(1, abs(e1(:, 3)))); cohT(hv) = (lam(:, 1) - lam(:, 2)) ./ (lam(:, 1) + lam(:, 2) + eps);
    end
    [ti, tj] = ind2sub(nTl(1:2), (1:nT2)');
    T = table(ti, tj, nTis ./ nVox, nWm ./ max(nTis, 1), Nf, fibT, RT, fibTok, nSv, vesT, inclT, cohT, ...
        'VariableNames', {'ti','tj','tissue_fraction','wm_fraction','n_fiber_vox','thetaF_tile','R_tile', ...
        'fiber_shown','n_struct_vox','thetaS_tile','incl_tile','coh_tile'});
    T = T(isT, :);
    [r1, r2] = find(tis);
    if isempty(r1), crop = {1:n(1), 1:n(2)};
    else, crop = {max(1, min(r1) - 5):min(n(1), max(r1) + 5), max(1, min(r2) - 5):min(n(2), max(r2) + 5)}; end
    S = struct('z', z, 'kz', kz, 'zl', zl([1 end]), 'Tv', Tv, 'nTl', nTl, 'crop', {crop}, 'tis', tis, 'wm', wm, ...
        'mus', mus, 'vesAng', vesAng, 'vesOk', vesOk, 'ves', ves, 'fibAng', fibAng, 'fibOk', fibOk, ...
        'tileTis', reshape(isT, nTl(1:2)), 'tileWm', reshape(isW, nTl(1:2)), ...
        'fibT', reshape(fibT, nTl(1:2)), 'fibTok', reshape(fibTok, nTl(1:2)), ...
        'vesT', reshape(vesT, nTl(1:2)), 'vesTok', reshape(isfinite(vesT) & inclT < prm.maxIncl, nTl(1:2)), ...
        'vesTincl', reshape(isfinite(vesT) & inclT >= prm.maxIncl, nTl(1:2)), 'slabUm', slabUm, 'T', T);
end

function t = tis_section(V, zz, n)
    if isfield(V, 'mask'), t = logical(V.mask(:, :, zz)); else, t = true(n); end
end

function [ang, ok] = fiber_section(V, zz, wm, SR, prm, floorB, n)
    % fiber angle (deg) and the analysis eligibility (WM, not vessel / EPVS, retardance floor)
    comb = false(n); r = SR.sub(:, 3) == zz;
    comb(sub2ind(n, SR.sub(r, 1), SR.sub(r, 2))) = true;
    ang = rad2deg(decode_orient(V.orient(:, :, zz), prm.units, wm));
    ret = double(V.ret_full(:, :, zz));
    ok = wm & ~comb & isfinite(ang) & isfinite(ret) & ret >= floorB;
end

function RGB = hue_image(ang, ok, tis, wm, dark, darkCol)
    % white outside tissue, GM mid gray, WM light gray, 'dark' pixels darkCol, ok pixels hue = angle / 180
    RGB = ones([size(ang) 3]);
    paint = @(R, m, c) R .* ~m + reshape(c, 1, 1, 3) .* m;
    RGB = paint(RGB, tis & ~wm, [0.70 0.70 0.70]);
    RGB = paint(RGB, wm, [0.92 0.92 0.92]);
    if ~isempty(dark), RGB = paint(RGB, dark, darkCol); end
    if any(ok(:))
        hsvv = hsv2rgb([mod(ang(ok), 180) / 180, ones(nnz(ok), 2)]);
        for c = 1:3, ch = RGB(:, :, c); ch(ok) = hsvv(:, c); RGB(:, :, c) = ch; end
    end
end

function draw_supp_enface(S, volName, k, prm, musLabel, OUT_DIR)
    c1 = S.crop{1}; c2 = S.crop{2}; Tv = S.Tv; n = size(S.tis);
    up = @(M) up_tiles(M, Tv, n);
    cr = @(M) rot90(M(c1, c2, :), k);
    gm = S.tis & ~S.wm; gmT = up(S.tileTis & ~S.tileWm); tisT = up(S.tileTis); wmT = up(S.tileWm);
    DARK = [0.25 0.25 0.25];
    f = figure('Color', 'w', 'Position', [60 60 1500 980]);
    tl = tiledlayout(f, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    % A: scattering coefficient
    ax = nexttile(tl, 1); M = S.mus; v = M(S.tis & isfinite(M));
    if isempty(v), v = [0 1]; end
    lim = prctile(v, [1 99]); if ~(lim(2) > lim(1)), lim = [min(v) max(v) + eps]; end
    imagesc(ax, cr(M), 'AlphaData', double(cr(S.tis))); colormap(ax, gray); set(ax, 'CLim', lim);
    set(ax, 'Color', 'w'); axis(ax, 'image'); axis(ax, 'off'); hold(ax, 'on');
    contour(ax, double(cr(gm)), [0.5 0.5], 'LineColor', [0.85 0.15 0.15], 'LineWidth', 0.6);
    cb = colorbar(ax, 'eastoutside'); cb.Label.String = musLabel;
    title(ax, 'Scattering coefficient'); scale_bar(ax, size(cr(M)), Tv); panel(ax, 'A');
    % B / C native, D / E 1 mm
    IM = { hue_image(S.vesAng, S.vesOk, S.tis, S.wm, S.ves & ~S.vesOk, DARK), ...
           hue_image(S.fibAng, S.fibOk, S.tis, S.wm, [], []), ...
           hue_image(up(S.vesT), up(S.vesTok) & tisT, tisT, wmT, up(S.vesTincl) & tisT, DARK), ...
           hue_image(up(S.fibT), up(S.fibTok) & tisT, tisT, wmT, [], []) };
    GMB = {gm, gm, gmT, gmT}; slot = [2 3 5 6];
    if S.slabUm > 0, sl = sprintf(' (\\pm%g \\mum)', S.slabUm); else, sl = ''; end
    TTL = {sprintf('Vessel axis, %g \\mum%s', prm.vox, sl), sprintf('Fiber optic axis, %g \\mum', prm.vox), ...
           sprintf('Vessel axis, %g mm voxels', prm.tile / 1000), sprintf('Fiber optic axis, %g mm voxels', prm.tile / 1000)};
    for q = 1:4
        ax = nexttile(tl, slot(q)); I = cr(IM{q});
        image(ax, I); axis(ax, 'image'); axis(ax, 'off'); hold(ax, 'on');
        contour(ax, double(cr(GMB{q})), [0.5 0.5], 'LineColor', 'k', 'LineWidth', 0.6);
        title(ax, TTL{q}); scale_bar(ax, size(I), Tv); panel(ax, char('A' + q));
    end
    % colour wheel and key
    ax = nexttile(tl, 4); draw_axis_wheel(ax, k, prm); hold(ax, 'on');
    lab = {'Gray matter (black line: boundary)', 'White matter, no reliable value', ...
           sprintf('Structure inclined \\geq%g° or low coherence', prm.maxIncl)};
    col = [0.70 0.70 0.70; 0.92 0.92 0.92; DARK]; hp = gobjects(3, 1);
    for q = 1:3, hp(q) = patch(ax, nan, nan, col(q, :), 'EdgeColor', [0.4 0.4 0.4]); end
    lg = legend(ax, hp, lab, 'Box', 'off'); lg.Location = 'southoutside';
    title(ax, 'In-plane axis orientation');
    title(tl, sprintf('%s, section %d (1 mm layer: sections %d-%d)', volName, S.z, S.zl(1), S.zl(2)));
    save_main(f, OUT_DIR, 'FigS_enface_resolution');
    writetable(S.T, fullfile(OUT_DIR, 'figS_enface_tiles.csv'));
end

function U = up_tiles(M, Tv, n)
    U = kron(M, ones(Tv)); U = U(1:n(1), 1:n(2));
    if islogical(M), U = logical(U); end
end

function scale_bar(ax, szR, Tv)
    plot(ax, [0.04 * szR(2), 0.04 * szR(2) + Tv], 0.97 * szR(1) * [1 1], 'k-', 'LineWidth', 3);
    text(ax, 0.04 * szR(2) + Tv / 2, 0.97 * szR(1), '1 mm', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
end

function draw_axis_wheel(ax, k, prm)
    % hue of each on-screen direction, accounting for the rot90 of the displayed images
    N = 301; [cc, rr] = meshgrid(linspace(-1, 1, N));
    rad = hypot(cc, rr); phi = atan2(-rr, cc);                     % screen angle (image rows point down)
    conv = rad2deg(display_to_conv(phi - k * pi / 2, prm.zeroAxis, prm.ccw));
    rgb = reshape(hsv2rgb([mod(conv(:), 180) / 180, ones(N^2, 2)]), N, N, 3);
    ring = rad >= 0.5 & rad <= 1; rgb(repmat(~ring, 1, 1, 3)) = 1;
    image(ax, rgb); axis(ax, 'image'); axis(ax, 'off');
end

function save_main(f, outDir, name)
    exportgraphics(f, fullfile(outDir, [name '.png']), 'Resolution', 300);
    exportgraphics(f, fullfile(outDir, [name '.svg']), 'ContentType', 'vector');
    savefig(f, fullfile(outDir, [name '.fig']));
end


% ---- per-volume preparation ----

function X = prep_volume(V, TV, PT, prm, floorB, retRef)
    szFull = size(V.mask_wm); if numel(szFull) < 3, szFull(3) = 1; end
    assert(isequal(double(TV.meta.size(:)'), szFull), 'tensor_voxel.mat size %s does not match the volume %s.', ...
        mat2str(TV.meta.size), mat2str(szFull));
    if isfield(V, 'mask'), tisF = logical(V.mask); else, tisF = true(szFull); end
    [r1, r2, r3] = bbox_ranges(tisF, 1);
    tis = tisF(r1, r2, r3); clear tisF
    wm  = logical(V.mask_wm(r1, r2, r3)) & tis;
    sz  = size(wm); if numel(sz) < 3, sz(3) = 1; end
    off = [r1(1) r2(1) r3(1)] - 1;
    [th, info] = decode_orient(V.orient(r1, r2, r3), prm.units, wm); th = single(th);
    ret = single(V.ret_full(r1, r2, r3));
    Bv = max(1, round(prm.block / prm.vox)); nBk = ceil(szFull / Bv);
    blockOf = @(F) sub2ind(nBk, ceil(F(:,1) / Bv), ceil(F(:,2) / Bv), ceil(F(:,3) / Bv));
    Tv = max(1, round(prm.tile / prm.vox)); nTl = ceil(szFull / Tv); nT = prod(nTl);
    tileOf  = @(F) sub2ind(nTl, ceil(F(:,1) / Tv), ceil(F(:,2) / Tv), ceil(F(:,3) / Tv));
    info.nTiles = nTl;

    % ---- structures (vessel / EPVS voxels with their axes) ----
    SR = struct_rows(TV);
    sc = SR.sub - off;
    li = sub2ind(sz, sc(:,1), sc(:,2), sc(:,3));
    nSR = numel(li);
    comb = false(sz); comb(li) = true;
    clsVol = zeros(sz, 'uint8'); clsVol(li) = SR.cls;
    rowS = zeros(sz, 'uint32'); rowS(li) = 1:nSR;
    if strcmp(prm.axisSource, 'piece'), axS = SR.axP; cohS = SR.cohP; else, axS = SR.axV; cohS = SR.cohV; end
    elig = wm & ~comb & isfinite(th) & isfinite(ret) & ret >= floorB;     % phi (en-face optic axis) voxels
    % alpha (fiber inclination) voxels: WM outside structures with a defined alpha
    alphaVol = fiber_alpha(V, ret, r1, r2, r3, prm, retRef);
    clear ret
    eligA = wm & ~comb & isfinite(alphaVol);
    if prm.alphaUseFloor, eligA = eligA & elig; end
    alphaVol(~eligA) = NaN;
    info.median_alpha_wm = median(double(alphaVol(eligA)), 'omitnan');

    % ---- cortical frame: depth and normal ----
    [~, zq] = max(squeeze(sum(sum(wm, 1), 2)));          % QC slice: most white matter
    gmQ = tis(:, :, zq) & ~wm(:, :, zq);
    gm = tis & ~wm; clear tis
    info.has_gm = any(gm(:));
    if info.has_gm
        Dg = single(bwdist(gm)) * prm.vox; clear gm
        Dgs = imgaussfilt3(Dg, prm.normalSigma / prm.vox);
    else
        warning('No gray matter in the tissue mask: depth and cortical-normal metrics are NaN.');
        Dg = nan(sz, 'single'); Dgs = Dg; clear gm
    end
    normalAt = @(C) unit_rows(grad_at(Dgs, C(:,1), C(:,2), C(:,3)));
    depthSR = double(Dg(li));

    % ---- QC: depth map, structures and cortical-normal glyphs on one slice ----
    st = max(1, round(prm.qcStep / prm.vox));
    [g1, g2] = ndgrid(st:st:sz(1), st:st:sz(2));
    wq = wm(:, :, zq); mq = wq(sub2ind(sz(1:2), g1(:), g2(:)));
    qp = [g1(mq) g2(mq)]; qn = normalAt([qp, zq * ones(size(qp, 1), 1)]);
    X.QC = struct('z', zq + off(3), 'depth', Dg(:, :, zq), 'wm', wq, 'gm', gmQ, ...
        'ves', clsVol(:, :, zq) == 1, 'epv', clsVol(:, :, zq) == 2, 'pts', qp, 'n', qn, ...
        'nIn', hypot(qn(:,1), qn(:,2)), 'step', st);
    clear g1 g2 wq mq qp qn gmQ

    % ---- anchoring fibers to the nearest structure surface voxel ----
    [dS, iS] = bwdist(comb);
    nSh = ceil(prm.maxDist / prm.shell);
    % shell denominator for coverage: every non-structure voxel <= segFiberMax from a structure (eligible or not)
    shL = find(dS > 0 & dS * prm.vox <= prm.segFiberMax);
    pS_ = SR.piece(double(rowS(iS(shL)))); pS_(~isfinite(pS_) | pS_ < 1) = 0;
    segSh = struct('pid', uint32(pS_), 'lin', uint32(shL)); clear shL pS_
    % candidate voxels: phi-eligible (en-face optic axis) or alpha-eligible (inclination); isPh flags the former
    fv  = find((elig | eligA) & dS > 0 & dS * prm.vox <= prm.maxDist);
    isPh = elig(fv);
    dv  = double(dS(fv)) * prm.vox; clear dS
    aS  = double(rowS(iS(fv))); clear iS
    % segment level: every eligible optic-axis voxel within segFiberMax, pooled by the segment of its nearest
    % structure voxel (no anchor subsampling, no per-anchor minimum); t2 is NaN for alpha-only voxels
    inSeg = dv > prm.skip & dv <= prm.segFiberMax;
    t2s = 2 * double(th(fv(inSeg))); t2s(~isPh(inSeg)) = NaN;
    segF  = struct('pid', SR.piece(aS(inSeg)), 'row', aS(inSeg), 'lin', uint32(fv(inSeg)), ...
                   't2', t2s, 'isPhi', isPh(inSeg), 'alpha', double(alphaVol(fv(inSeg)))); clear inSeg t2s
    shv = min(nSh, ceil(dv / prm.shell)); clear dv
    [aU, ~, pid] = unique(aS); clear aS
    nA = numel(aU);
    keep = subsample(true(nA, 1), prm.maxAnchors);
    t2 = 2 * double(th(fv)); t2(~isPh) = 0; wP = double(isPh);
    alF = double(alphaVol(fv)); isAl = isfinite(alF); alF(~isAl) = 0; clear fv
    key = (pid - 1) * nSh + shv; clear shv
    acc = @(x) reshape(accumarray(key, x, [nA * nSh, 1]), nSh, nA)';
    C = acc(cos(t2) .* wP); S = acc(sin(t2) .* wP); N = acc(wP); clear t2 wP
    AL = acc(alF); NAl = acc(double(isAl)); clear alF isAl isPh key pid
    kS = floor(prm.skip / prm.shell) + 1; kP = round(prm.primaryMax / prm.shell);
    Cp = sum(C(:, kS:kP), 2); Sp = sum(S(:, kS:kP), 2); Np = sum(N(:, kS:kP), 2);
    ALp = sum(AL(:, kS:kP), 2); NAp = sum(NAl(:, kS:kP), 2); clear AL NAl
    % an anchor needs >= minVox voxels for phi or for alpha; the other angle is NaN if it has fewer
    okA = keep & (Np >= prm.minVox | NAp >= prm.minVox);
    phiOk = Np(okA) >= prm.minVox;
    a = aU(okA);                                         % rows into SR
    thF = mod(rad2deg(0.5 * atan2(Sp(okA), Cp(okA))), 180); thF(~phiOk) = NaN;
    Rf  = hypot(Cp(okA), Sp(okA)) ./ Np(okA); Rf(~phiOk) = NaN;
    alphaF = ALp(okA) ./ max(NAp(okA), 1); alphaF(NAp(okA) < prm.minVox) = NaN;
    nrm = normalAt(sc(a, :));
    [thN, nIn] = normal_enface(nrm, prm);
    fibN = axial_diff_deg(thF, thN); fibN(~(nIn >= prm.normalMinIn)) = NaN;
    [thP, inP] = axis_angles(SR.axP(a, :), prm); [thVx, inVx] = axis_angles(SR.axV(a, :), prm);
    radP = acosd(min(1, abs(sum(SR.axP(a, :) .* nrm, 2)))); radVx = acosd(min(1, abs(sum(SR.axV(a, :) .* nrm, 2))));
    if strcmp(prm.axisSource, 'piece')
        pri = {thP, inP, SR.cohP(a), radP}; alt = {thVx, inVx, SR.cohV(a), radVx};
    else
        pri = {thVx, inVx, SR.cohV(a), radVx}; alt = {thP, inP, SR.cohP(a), radP};
    end
    F = SR.sub(a, :);
    A = table(blockOf(F), tileOf(F), SR.cls(a), SR.piece(a), depthSR(a), SR.dJ(a), thF, Rf, Np(okA), thN, nIn, fibN, ...
        pri{1}, pri{2}, pri{3}, pri{4}, alt{1}, alt{2}, alt{3}, alt{4}, alphaF, NAp(okA), ...
        'VariableNames', {'block','tile','cls','piece','depth_um','dJ','thetaF','R','nF','thetaN','nInplane','fibN', ...
        'thetaS','incl','coh','radS','thetaS_alt','incl_alt','coh_alt','radS_alt','alphaF','nF_alpha'});
    A = finish_anchor(A, prm);

    % per-shell table (distance profile)
    Nk = N; Nk(~keep, :) = 0;
    [pp, ss] = find(Nk >= prm.minVox); lk = sub2ind(size(N), pp, ss); clear Nk
    thFs = mod(rad2deg(0.5 * atan2(S(lk), C(lk))), 180);
    [thPs, inPs] = axis_angles(axS(aU(pp), :), prm);
    dsh = axial_diff_deg(thFs, thPs);
    X.SH = table(blockOf(SR.sub(aU(pp), :)), SR.cls(aU(pp)), ss, dsh, ...
        cohS(aU(pp)) >= prm.minCoh & inPs < prm.maxIncl & isfinite(dsh), ...
        'VariableNames', {'block','cls','shell','dtheta','valid'});
    clear C S N pp ss lk thFs thPs inPs dsh

    % ---- spatial null: smoothed fiber field at the anchor vs rigidly shifted ----
    sg = prm.fieldSigma / prm.vox;
    tmp = zeros(sz, 'single'); tmp(elig) = cos(2 * th(elig)); Fc = imgaussfilt3(tmp, sg);
    tmp(:) = 0;                tmp(elig) = sin(2 * th(elig)); Fs = imgaussfilt3(tmp, sg); clear tmp
    Fw = imgaussfilt3(single(elig), sg);
    s3 = sc(a, :);
    dField = axial_diff_deg(field_angle(Fc, Fs, Fw, wm, s3(:,1), s3(:,2), s3(:,3), prm.fieldMinW, false), A.thetaS);
    nD = numel(prm.shift); K = prm.nShift; dShift = nan(numel(a), nD * K, 'single');
    for j = 1:nD
        for k = 1:K
            ang = 2 * pi * rand;
            o1 = round(prm.shift(j) / prm.vox * cos(ang)); o2 = round(prm.shift(j) / prm.vox * sin(ang));
            tf = field_angle(Fc, Fs, Fw, wm, s3(:,1) + o1, s3(:,2) + o2, s3(:,3), prm.fieldMinW, true);
            dShift(:, (j-1)*K + k) = axial_diff_deg(tf, A.thetaS);
        end
    end
    clear Fc Fs Fw
    A.dField = dField; A.dShift = dShift;

    % ---- pieces (B and piece-level C) ----
    % pieces: phi from anchors with enough phi voxels (as before the alpha analysis)
    X.P = piece_table(PT, A, Cp(okA) .* phiOk, Sp(okA) .* phiOk, Np(okA) .* phiOk, SR, depthSR, off, sz, normalAt, blockOf, prm);
    clear Cp Sp Np ALp NAp phiOk
    A.radius_um = nan(height(A), 1);
    if ~isempty(X.P) && height(X.P) > 0
        [tf, loc] = ismember(A.piece, X.P.piece_id); A.radius_um(tf) = X.P.radius_um(loc(tf));
    end
    X.A = A;

    % ---- C': segments (whole-piece interior axis vs pooled fibers) ----
    [X.SG, X.SL] = segment_table(segF, segSh, SR, axS, cohS, comb, li, depthSR, off, sz, normalAt, blockOf, PT, A, prm);
    clear segF segSh

    % ---- A: fiber architecture on a voxel sample ----
    ev = find(elig);
    if numel(ev) > prm.maxVox, ev = sort(ev(randperm(numel(ev), prm.maxVox))); end
    [e1, e2, e3] = ind2sub(sz, ev); E = [e1 e2 e3]; clear e1 e2 e3
    sg = prm.localSigma / prm.vox;
    w = single(elig); t2 = 2 * th; t2(~elig) = 0;
    Fw = imgaussfilt3(w, sg);
    Fc = imgaussfilt3(w .* cos(t2), sg); Fs = imgaussfilt3(w .* sin(t2), sg);
    F4c = imgaussfilt3(w .* cos(2 * t2), sg); F4s = imgaussfilt3(w .* sin(2 * t2), sg); clear w t2
    fw = double(Fw(ev)); Rl = hypot(double(Fc(ev)), double(Fs(ev))) ./ fw;
    Xl = hypot(double(F4c(ev)), double(F4s(ev))) ./ fw - Rl.^4;
    bad = fw < prm.localMinW; Rl(bad) = NaN; Xl(bad) = NaN;
    clear Fw Fc Fs F4c F4s fw bad
    thE = rad2deg(double(th(ev)));
    [thNe, nInE] = normal_enface(normalAt(E), prm);
    fN = axial_diff_deg(thE, thNe); fN(~(nInE >= prm.normalMinIn)) = NaN;
    tg = double(fN >= prm.tangMin); rd = double(fN <= prm.radMax); tg(isnan(fN)) = NaN; rd(isnan(fN)) = NaN;
    dbin = discretize(double(Dg(ev)), prm.depthEdges);
    X.BS.fiber = binned_sums(blockOf(E + off), dbin, numel(prm.depthEdges) - 1, [Rl Xl tg rd fN]);
    clear E thE thNe nInE fN tg rd dbin Rl Xl ev
    X.vario = orient_variogram(th, elig, prm.varioR, prm.vox, prm.varioN);

    % ---- B: volume fraction and density by depth (WM voxel sample) ----
    wv = find(wm); nWM = numel(wv);
    if nWM > prm.maxVox, wv = sort(wv(randperm(nWM, prm.maxVox))); end
    scale = nWM / numel(wv);
    [w1, w2, w3] = ind2sub(sz, wv); Wf = [w1 w2 w3] + off; clear w1 w2 w3
    cv = double(clsVol(wv)); wbin = discretize(double(Dg(wv)), prm.depthEdges); wblk = blockOf(Wf);
    X.BS.frac = binned_sums(wblk, wbin, numel(prm.depthEdges) - 1, [double(cv == 1) double(cv == 2)]);
    if isempty(X.P) || height(X.P) == 0, pB = zeros(0, 1); pD = zeros(0, 1); pC = zeros(0, 1);
    else, pB = X.P.block; pD = discretize(X.P.depth_um, prm.depthEdges); pC = X.P.cls; end
    X.DN = struct('pBlk', pB, 'pBin', pD, 'pCls', pC, ...
        'wBlk', wblk, 'wBin', wbin, 'scale', scale, 'voxMm3', (prm.vox / 1000)^3);
    clear wv Wf cv wbin wblk

    % ---- C: joint histogram of structure-to-normal and fiber-to-normal angles ----
    for c = 1:2
        m = A.valid & A.cls == c & isfinite(A.radS) & isfinite(A.fibN);
        X.JH{c} = histcounts2(A.radS(m), A.fibN(m), prm.jointEdges, prm.jointEdges);
    end

    % ---- D: 1 mm tiles ----
    X.TL = tile_table(elig, wm, clsVol, th, off, sz, szFull, Tv, nTl, nT, SR, axS, cohS, A, blockOf, prm, eligA, alphaVol);
    clear alphaVol eligA
    info.n_struct = nSR;
    X.info = info;
end

function SR = struct_rows(TV)
    F = {'vessel','epvs'};
    SR = struct('sub', zeros(0, 3), 'cls', zeros(0, 1), 'axP', zeros(0, 3), 'cohP', zeros(0, 1), ...
        'axV', zeros(0, 3), 'cohV', zeros(0, 1), 'dJ', zeros(0, 1), 'piece', zeros(0, 1));
    for c = 1:2
        if ~isfield(TV, F{c}), continue; end
        E = TV.(F{c}); n = numel(E.idx);
        SR.sub = [SR.sub; double(E.sub)]; SR.cls = [SR.cls; c * ones(n, 1)];
        SR.axP = [SR.axP; double(E.axis_piece)]; SR.cohP = [SR.cohP; double(E.tube_coh_piece)];
        SR.axV = [SR.axV; double(E.axis)];       SR.cohV = [SR.cohV; double(E.tube_coh)];
        SR.dJ  = [SR.dJ; double(E.junction_dist_um)]; SR.piece = [SR.piece; double(E.piece_id)];
    end
end

function A = finish_anchor(A, prm)
    A.dtheta = axial_diff_deg(A.thetaF, A.thetaS);
    A.dtheta_alt = axial_diff_deg(A.thetaF, A.thetaS_alt);
    A.inclined = A.incl >= prm.maxIncl;
    A.valid = A.coh >= prm.minCoh & ~A.inclined & isfinite(A.dtheta);
    A = alpha_cols(A, prm);
end

function A = swap_axis(A, prm)
    % anchor table with the alternative structure axis as the primary one
    sw = {'thetaS','incl','coh','radS','dtheta'};
    for k = 1:numel(sw)
        tmp = A.(sw{k}); A.(sw{k}) = A.([sw{k} '_alt']); A.([sw{k} '_alt']) = tmp;
    end
    A.inclined = A.incl >= prm.maxIncl;
    A.valid = A.coh >= prm.minCoh & ~A.inclined & isfinite(A.dtheta);
    if ismember('alphaF', A.Properties.VariableNames), A = alpha_cols(A, prm); end
end

function A = alpha_cols(A, prm)
    % phi = en-face angle (dtheta = dphi); alpha = inclination from the en-face plane, [0, 90] deg.
    % Alpha rows have no inclination limit: a coherent structure axis and a defined fiber alpha.
    A.alphaS = A.incl;
    A.dalpha = abs(A.alphaS - A.alphaF);
    [A.gamma_min, A.gamma_max] = gamma_bounds(A.dtheta, A.alphaS, A.alphaF);
    A.valid_alpha = A.coh >= prm.minCoh & isfinite(A.dalpha);
end

function [gmin, gmax] = gamma_bounds(dphi, aS, aF)
    % 3-D angle (deg, axial, [0, 90]) between a structure axis (inclination aS, sign known) and a fiber axis
    % (inclination aF, tilt sign unknown) whose en-face projections differ by dphi:
    %   |cos gamma| = c + s or |c - s|,  c = cos aS cos aF cos dphi,  s = sin aS sin aF
    c = cosd(aS) .* cosd(aF) .* cosd(dphi); s = sind(aS) .* sind(aF);
    hi = c + s; hi(hi > 1) = 1; lo = abs(c - s); lo(lo > 1) = 1;     % NaN stays NaN
    gmin = acosd(hi); gmax = acosd(lo);
end

function a = fiber_alpha(V, ret, r1, r2, r3, prm, retRef)
    % fiber inclination from the en-face plane (deg, [0, 90], NaN where undefined), cropped like ret
    if strcmp(prm.alphaSource, 'retardance')
        % normal-incidence retardance ~ cos^2(alpha): alpha = acos(sqrt(ret / ret_ref)), ret_ref = in-plane fibers.
        % Also lowered by myelin loss, dispersion / crossing and depth: an upper bound on true inclination.
        assert(isfinite(retRef) && retRef > 0, 'Retardance reference for alpha must be positive (got %g).', retRef);
        q = single(ret) ./ single(retRef);
        q(q > 1) = 1; q(q < 0) = 0;                                      % NaN stays NaN
        a = acosd(sqrt(q));
    else
        assert(isfield(V, prm.alphaSource), 'ALPHA_SOURCE ''%s'' is neither ''retardance'' nor a field of the volume.', ...
            prm.alphaSource);
        a = abs(single(V.(prm.alphaSource)(r1, r2, r3)));
        a(a > 90) = 180 - a(a > 90);                                     % axial: fold to [0, 90]
        a(a > 90 | a < 0) = NaN;
    end
end

function P = piece_table(PT, A, Cp, Sp, Np, SR, depthSR, off, sz, normalAt, blockOf, prm)
    % one row per piece in pieces.csv, with depth, cortical frame and its fibers (all its anchors)
    if isempty(PT) || height(PT) == 0, P = table(); return; end
    id = double(PT.piece_id); nP = max([id; SR.piece; A.piece]);
    cls = 1 + double(PT.class == "epvs");
    dep = accumarray(SR.piece, depthSR, [nP 1], @(x) median(x, 'omitnan'), NaN);
    cs = accumarray(A.piece, Cp, [nP 1]); ss = accumarray(A.piece, Sp, [nP 1]); ns = accumarray(A.piece, Np, [nP 1]);
    cs = cs(id); ss = ss(id); ns = ns(id); dep = dep(id);
    thFp = mod(rad2deg(0.5 * atan2(ss, cs)), 180); thFp(ns < prm.minVox) = NaN;
    Rp = hypot(cs, ss) ./ ns;
    cen = [PT.centroid_dim1_um PT.centroid_dim2_um PT.centroid_dim3_um] / prm.vox + 1;   % full-volume voxels
    cc = min(max(round(cen - off), 1), sz);
    nrm = normalAt(cc);
    t = [PT.t_dim1 PT.t_dim2 PT.t_dim3]; t = t ./ vecnorm(t, 2, 2);
    radS = acosd(min(1, abs(sum(t .* nrm, 2))));
    [thN, nIn] = normal_enface(nrm, prm);
    thS = double(PT.enface_angle_deg); incl = double(PT.incl_deg);
    dth = axial_diff_deg(thFp, thS);
    fibN = axial_diff_deg(thFp, thN); fibN(~(nIn >= prm.normalMinIn)) = NaN;
    L = double(PT.skel_length_um); vol = double(PT.vol_um3);
    rad = sqrt(vol ./ (pi * max(L, prm.vox)));
    validAx = logical(PT.valid_axis);
    P = table(id, cls, blockOf(max(round(cen), 1)), dep, double(PT.nvox), vol, L, rad, incl, double(PT.tube_coh), validAx, ...
        radS, thS, thFp, thN, Rp, ns, dth, fibN, double(PT.min_junction_dist_um), ...
        'VariableNames', {'piece_id','cls','block','depth_um','nvox','vol_um3','length_um','radius_um','incl_deg', ...
        'tube_coh','valid_axis','radS','thetaS','thetaF','thetaN','R','nF','dtheta','fibN','min_junction_dist_um'});
    P.valid = P.valid_axis & P.incl_deg < prm.maxIncl & isfinite(P.dtheta);
end

function [G, SL] = segment_table(segF, segSh, SR, axS, cohS, comb, li, depthSR, off, sz, normalAt, blockOf, PT, A, prm)
    % "Fibers" below = eligible optic-axis voxels (WM, outside vessels / EPVS, finite orientation, retardance
    % >= floor); no individual fibers are identified. segSh: all non-structure voxels <= segFiberMax from a
    % structure (the shell), for coverage = eligible voxels / shell voxels.
    % One row per segment (piece id). Axes (3-D, unit):
    %   interior  : orientation tensor of voxel axes (weight = tube coherence) over voxels >= segIntVox deep
    %               inside the structure; segments thinner than that use their deepest voxels (medial line)
    %   surface   : the same over surface voxels only (QC: what an anchor sees)
    %   geometric : principal axis of the segment's voxel coordinates (independent of the tensor)
    % Fibers: circular mean of all eligible fibers <= segFiberMax from the surface assigned to the segment.
    % SL: one row per cross-section (slab of thickness slSlice perpendicular to the segment's primary axis).
    G = table(); SL = table();
    pid = SR.piece; okP = isfinite(pid) & pid >= 1;
    if ~any(okP), return; end
    r = find(okP); p = pid(r); nP = max(p);
    nvox = accumarray(p, 1, [nP 1]);

    % depth inside the structure (1 = surface voxel)
    dIn = bwdist(~comb); dIn = double(dIn(li(r)));
    mxD = accumarray(p, dIn, [nP 1], @max, 0);
    isSurf = dIn < 1.75;                                          % 26-connected to background
    isInt  = dIn >= min(prm.segIntVox, mxD(p));                   % thin segments: their deepest voxels
    u = axS(r, :) ./ vecnorm(axS(r, :), 2, 2); w = min(max(cohS(r), 0), 1);
    [eI, cohI, nI] = weighted_axis(p, u, w, isInt, nP, prm.segMinAxisVox);
    [eS, cohSf, nSf] = weighted_axis(p, u, w, isSurf, nP, prm.segMinAxisVox);

    % geometric axis: covariance of voxel coordinates (um)
    Xc = SR.sub(r, :) * prm.vox; mu = zeros(nP, 3);
    for k = 1:3, mu(:, k) = accumarray(p, Xc(:, k), [nP 1]) ./ max(nvox, 1); end
    pairs = [1 1; 1 2; 1 3; 2 2; 2 3; 3 3]; Cv = zeros(nP, 6);
    for k = 1:6
        Cv(:, k) = accumarray(p, Xc(:, pairs(k,1)) .* Xc(:, pairs(k,2)), [nP 1]) ./ max(nvox, 1) ...
                   - mu(:, pairs(k,1)) .* mu(:, pairs(k,2));
    end
    eG = nan(nP, 3); elG = nan(nP, 1); hg = find(nvox >= prm.segMinAxisVox);
    if ~isempty(hg)
        [e_, l_] = orient_axis(Cv(hg, :)); eG(hg, :) = e_;
        elG(hg) = (l_(:,1) - l_(:,2)) ./ (l_(:,1) + l_(:,2) + eps);
    end

    % fibers: phi from the phi-eligible voxels (okF), alpha from the alpha-eligible voxels (okFa)
    okF0 = isfinite(segF.pid) & segF.pid >= 1 & segF.pid <= nP;
    if isfield(segF, 'isPhi'), okF = okF0 & segF.isPhi(:); else, okF = okF0; end
    if isfield(segF, 'alpha'), okFa = okF0 & isfinite(segF.alpha(:)); else, okFa = false(size(okF0)); end
    fpA = segF.pid(okFa); fpA = fpA(:); alA = zeros(0, 1); if any(okFa), alA = segF.alpha(okFa); alA = alA(:); end
    NfA = accumarray(fpA, 1, [nP 1]);
    alphaFs = accumarray(fpA, alA, [nP 1]) ./ max(NfA, 1); alphaFs(NfA < prm.segMinOA) = NaN;
    fp = segF.pid(okF); t2 = segF.t2(okF);
    Cf = accumarray(fp, cos(t2), [nP 1]); Sf = accumarray(fp, sin(t2), [nP 1]); Nf = accumarray(fp, 1, [nP 1]);
    thF = mod(rad2deg(0.5 * atan2(Sf, Cf)), 180); thF(Nf < prm.segMinOA) = NaN;
    Rf = hypot(Cf, Sf) ./ max(Nf, 1); Rf(Nf < prm.segMinOA) = NaN;

    % ---- local version: each fiber vs the interior axis nearest its own surface voxel ----
    % the fiber's nearest structure voxel (a surface voxel) takes the axis of its nearest interior voxel of the
    % SAME segment (nearest interior voxel in another segment, e.g. at a junction: fiber excluded). Same fibers:
    %   local     = mean over fibers of dtheta(fiber, local interior axis)      (compare, then average)
    %   fixedaxis = mean over fibers of dtheta(fiber, whole-segment axis)       (same averaging, one axis)
    % local - fixedaxis = effect of axis variation along the segment (curvature);
    % fixedaxis - segment dtheta = effect of fiber dispersion around the segment.
    nSR = size(SR.sub, 1);
    uA = axS ./ vecnorm(axS, 2, 2); okAx = all(isfinite(uA), 2) & cohS >= prm.minCoh;
    intRow = false(nSR, 1); intRow(r(isInt)) = true; intRow = intRow & okAx;
    locRow = zeros(nSR, 1);
    if any(intRow)
        intVol = false(size(comb)); intVol(li(intRow)) = true;
        [~, iN] = bwdist(intVol); clear intVol
        [~, locRow] = ismember(double(iN(li)), li); clear iN
        locRow(locRow > 0 & SR.piece(max(locRow, 1)) ~= SR.piece) = 0;
    end
    [thAx, inAx] = axis_angles(uA, prm);
    hasLoc = locRow > 0; thLocRow = nan(nSR, 1); okLocRow = false(nSR, 1);
    thLocRow(hasLoc) = thAx(locRow(hasLoc));
    okLocRow(hasLoc) = inAx(locRow(hasLoc)) < prm.maxIncl & isfinite(thLocRow(hasLoc));
    thIp = axis_angles(eI, prm);                                 % whole-segment interior axis, per piece id
    rowF = segF.row(okF); fDeg = mod(rad2deg(0.5 * t2), 180);
    okL = okLocRow(rowF); pL = fp(okL);
    dLoc = axial_diff_deg(fDeg(okL), thLocRow(rowF(okL)));
    dFix = axial_diff_deg(fDeg(okL), thIp(pL));
    nL    = accumarray(pL, 1, [nP 1]);
    mLoc  = accumarray(pL, dLoc, [nP 1]) ./ max(nL, 1);
    mdLoc = accumarray(pL, dLoc, [nP 1], @median, NaN);
    pLoc  = accumarray(pL, double(dLoc > prm.perp), [nP 1]) ./ max(nL, 1);
    mFix  = accumarray(pL, dFix, [nP 1]) ./ max(nL, 1);
    low = nL < prm.segMinOA; mLoc(low) = NaN; mdLoc(low) = NaN; pLoc(low) = NaN; mFix(low) = NaN;
    cover = nL ./ max(Nf, 1);
    clear uA okAx intRow locRow thAx inAx hasLoc thLocRow okLocRow rowF fDeg okL pL dLoc dFix

    % ---- cross-sections along the primary axis ----
    % Structure voxels and fibers (already assigned to this segment, <= segFiberMax from its surface) are binned
    % by their position s along the primary (interior) axis: slab k = floor(s / slSlice). Per slab:
    %   structure axis = principal axis of the orientation tensor of its interior voxels (axial average)
    %   fiber angle    = doubled-angle circular mean of its fibers (the cross-section extended into the parenchyma)
    %   dtheta         = axial angle between the two en-face angles
    % A straight axis cuts curved segments obliquely: slabs are kept only for segments with axis coherence
    % >= slMinSegCoh. "Fibers" = eligible optic-axis voxels; shell_cover = their share of the slab's shell.
    KMUL = 1e5; KOFF = 5e4;
    hasAx = all(isfinite(eI), 2);
    rs = find(hasAx(p)); ps = p(rs);
    sS = zeros(numel(rs), 1);
    for d = 1:3, sS = sS + (Xc(rs, d) - mu(ps, d)) .* eI(ps, d); end
    kS = floor(sS / prm.slSlice); clear sS
    [uKey, ~, gS] = unique(ps * KMUL + kS + KOFF); nG = numel(uKey);
    if nG > 0
        [eSl, cohSl, nSl] = weighted_axis(gS, u(rs, :), w(rs), isInt(rs), nG, prm.slMinStructVox);
        nAllS = accumarray(gS, 1, [nG 1]);
        clsG = accumarray(gS, SR.cls(r(rs)), [nG 1], @max, 0);
        depG = accumarray(gS, depthSR(r(rs)), [nG 1], @(x) median(x, 'omitnan'), NaN);
        keyOf = @(lin, pp) slab_key(lin, pp, sz, off, prm.vox, mu, eI, hasAx, prm.slSlice, KMUL, KOFF);
        % eligible optic-axis voxels
        [tf, gF] = ismember(keyOf(segF.lin(okF), fp), uKey);
        t2f = t2(tf); gF = gF(tf);
        Cs = accumarray(gF, cos(t2f), [nG 1]); Ss = accumarray(gF, sin(t2f), [nG 1]); Ns = accumarray(gF, 1, [nG 1]);
        clear t2f gF tf
        % shell voxels (all non-structure voxels <= segFiberMax whose nearest structure voxel is in the segment)
        okH = segSh.pid >= 1 & segSh.pid <= nP;
        [tf, gH] = ismember(keyOf(segSh.lin(okH), double(segSh.pid(okH))), uKey);
        Nsh = accumarray(gH(tf), 1, [nG 1]); clear tf gH okH
        cov = Ns ./ max(Nsh, 1);
        low = Ns < prm.slMinOA;
        thFl = mod(rad2deg(0.5 * atan2(Ss, Cs)), 180); thFl(low) = NaN;
        Rl = hypot(Cs, Ss) ./ max(Ns, 1); Rl(low) = NaN;
        [thSl, inSl] = axis_angles(eSl, prm);
        % fiber alpha per slab (alpha-eligible voxels of the segment in the same slab)
        NAs = zeros(nG, 1); alSl = nan(nG, 1);
        if any(okFa)
            [tf, gA] = ismember(keyOf(segF.lin(okFa), fpA), uKey);
            NAs = accumarray(gA(tf), 1, [nG 1]);
            alSl = accumarray(gA(tf), alA(tf), [nG 1]) ./ max(NAs, 1); clear tf gA
        end
        alSl(NAs < prm.slMinOA) = NaN;
        pG = floor(uKey / KMUL); kG = uKey - pG * KMUL - KOFF;
        SL = table(pG, clsG, kG, (kG + 0.5) * prm.slSlice, depG, nAllS, nSl, cohSl, thSl, inSl, Ns, Nsh, cov, ...
            thFl, Rl, axial_diff_deg(thFl, thSl), NAs, alSl, ...
            'VariableNames', {'piece_id','cls','slab','s_um','depth_um','n_struct_vox','n_axis_vox','axis_coh', ...
            'thetaS','incl_deg','n_oa_vox','n_shell_vox','shell_cover','thetaF','R','dtheta','n_alpha_vox','alphaF'});
        SL.alphaS = SL.incl_deg; SL.dalpha = abs(SL.alphaS - SL.alphaF);
        [SL.gamma_min, SL.gamma_max] = gamma_bounds(SL.dtheta, SL.alphaS, SL.alphaF);
    end

    % keep segments that exist; cortical frame at the centroid
    id = find(nvox > 0);
    cen = mu(id, :) / prm.vox;                                    % full-volume voxel coordinates
    nrm = normalAt(min(max(round(cen - off), 1), sz));
    [thN, nIn] = normal_enface(nrm, prm);
    cls = accumarray(p, SR.cls(r), [nP 1], @max, 0); cls = cls(id);
    dep = accumarray(p, depthSR(r), [nP 1], @(x) median(x, 'omitnan'), NaN); dep = dep(id);
    eI = eI(id, :); eS = eS(id, :); eG = eG(id, :);
    radOf = @(e) acosd(min(1, abs(sum(e .* nrm, 2))));
    [thI, inI] = axis_angles(eI, prm); [thSs, inS] = axis_angles(eS, prm); [thG, inG] = axis_angles(eG, prm);
    thF = thF(id); fibN = axial_diff_deg(thF, thN); fibN(~(nIn >= prm.normalMinIn)) = NaN;

    % anchors of the same segment
    am = A.valid & A.piece >= 1 & A.piece <= nP;
    aMed = accumarray(A.piece(am), A.dtheta(am), [nP 1], @median, NaN);
    aN   = accumarray(A.piece(am), 1, [nP 1]);

    % piece geometry from pieces.csv
    rad = nan(numel(id), 1); len = rad; mjd = rad;
    if ~isempty(PT) && height(PT) > 0
        [tf, loc] = ismember(id, double(PT.piece_id));
        L = double(PT.skel_length_um(loc(tf))); vol = double(PT.vol_um3(loc(tf)));
        rad(tf) = sqrt(vol ./ (pi * max(L, prm.vox))); len(tf) = L; mjd(tf) = double(PT.min_junction_dist_um(loc(tf)));
    end

    G = table(id, cls, blockOf(max(round(cen), 1)), dep, nvox(id), mxD(id), rad, len, mjd, ...
        nI(id), cohI(id), thI, inI, radOf(eI), ...
        nSf(id), cohSf(id), thSs, inS, radOf(eS), ...
        elG(id), thG, inG, radOf(eG), ...
        acosd(min(1, abs(sum(eI .* eS, 2)))), axial_diff_deg(thI, thSs), acosd(min(1, abs(sum(eI .* eG, 2)))), ...
        thF, Rf(id), Nf(id), thN, nIn, fibN, ...
        axial_diff_deg(thF, thI), axial_diff_deg(thF, thSs), axial_diff_deg(thF, thG), aMed(id), aN(id), ...
        'VariableNames', {'piece_id','cls','block','depth_um','nvox','max_depth_vox','radius_um','length_um', ...
        'min_junction_dist_um', ...
        'n_axis_vox','axis_coh','thetaS','incl_deg','radS', ...
        'n_surf_vox','axis_coh_surf','thetaS_surf','incl_surf','radS_surf', ...
        'elong_geo','thetaS_geo','incl_geo','radS_geo', ...
        'surf_vs_int_deg','enface_surf_vs_int_deg','geo_vs_int_deg', ...
        'thetaF','R','n_oa_vox','thetaN','nInplane','fibN', ...
        'dtheta','dtheta_surf','dtheta_geo','anchor_median_dtheta','n_anchor'});
    G.enface_surf_vs_int_deg(~(G.incl_deg < prm.maxIncl & G.incl_surf < prm.maxIncl)) = NaN;  % en-face angle ill-defined
    G.thin = G.max_depth_vox < prm.segIntVox;
    G.valid_axis = G.n_axis_vox >= prm.segMinAxisVox & G.axis_coh >= prm.segMinAxisCoh;
    G.valid      = G.valid_axis & G.incl_deg < prm.maxIncl & isfinite(G.dtheta);
    G.valid_surf = G.n_surf_vox >= prm.segMinAxisVox & G.axis_coh_surf >= prm.segMinAxisCoh & G.incl_surf < prm.maxIncl;
    G.valid_geo  = G.elong_geo >= prm.segMinAxisCoh & G.incl_geo < prm.maxIncl;
    okH = segSh.pid >= 1 & segSh.pid <= nP;
    nShell = accumarray(double(segSh.pid(okH)), 1, [nP 1]);
    G.n_shell_vox = nShell(id); G.shell_cover = G.n_oa_vox ./ max(G.n_shell_vox, 1);
    G.local_n = nL(id); G.local_coverage = cover(id);
    G.local_mean_dtheta = mLoc(id); G.local_median_dtheta = mdLoc(id); G.local_frac_perp = pLoc(id);
    G.fixedaxis_mean_dtheta = mFix(id);
    G.valid_local = G.valid & isfinite(G.local_mean_dtheta) & isfinite(G.fixedaxis_mean_dtheta);
    % alpha: interior-axis inclination vs mean fiber alpha of the segment's alpha voxels (no inclination limit)
    G.n_alpha_vox = NfA(id); G.alphaF = alphaFs(id); G.alphaS = G.incl_deg;
    G.dalpha = abs(G.alphaS - G.alphaF);
    [G.gamma_min, G.gamma_max] = gamma_bounds(G.dtheta, G.alphaS, G.alphaF);
    G.valid_alpha = G.valid_axis & isfinite(G.dalpha);

    % cross-sections: segment block (vessels stay whole in the bootstrap), validity, per-vessel summaries
    G.slab_n = zeros(height(G), 1); G.slab_median_dtheta = nan(height(G), 1);
    G.slab_iqr_dtheta = G.slab_median_dtheta; G.slab_frac_perp = G.slab_median_dtheta;
    if height(SL) > 0
        [~, loc] = ismember(SL.piece_id, G.piece_id);
        SL.block = G.block(loc);
        SL.seg_axis_ok = G.valid_axis(loc) & G.axis_coh(loc) >= prm.slMinSegCoh;     % straight enough to slice
        SL.slab_axis_ok = SL.n_axis_vox >= prm.slMinStructVox & SL.axis_coh >= prm.minCoh & isfinite(SL.thetaS);
        SL.oa_ok = SL.n_oa_vox >= prm.slMinOA & SL.shell_cover >= prm.slMinCover & isfinite(SL.dtheta);
        SL.ok_except_incl = SL.seg_axis_ok & SL.slab_axis_ok & SL.oa_ok;               % for the exclusion counts
        SL.valid = SL.ok_except_incl & SL.incl_deg < prm.maxIncl;
        SL = sortrows(SL, {'piece_id', 'slab'});
        m = SL.valid; [~, gl] = ismember(SL.piece_id(m), G.piece_id); d = SL.dtheta(m); nG2 = height(G);
        G.slab_n = accumarray(gl, 1, [nG2 1]);
        ok = G.slab_n >= prm.slMinSlabs;
        md = accumarray(gl, d, [nG2 1], @median, NaN);
        iq = accumarray(gl, d, [nG2 1], @(x) diff(prctile(x, [25 75])), NaN);
        fp_ = accumarray(gl, double(d > prm.perp), [nG2 1]) ./ max(G.slab_n, 1);
        G.slab_median_dtheta(ok) = md(ok); G.slab_iqr_dtheta(ok) = iq(ok); G.slab_frac_perp(ok) = fp_(ok);
        % alpha per cross-section: straight segment, coherent slab axis, alpha defined (no inclination limit)
        SL.valid_alpha = SL.seg_axis_ok & SL.slab_axis_ok & isfinite(SL.dalpha);
        m = SL.valid_alpha; [~, gl] = ismember(SL.piece_id(m), G.piece_id); d = SL.dalpha(m);
        G.slab_n_alpha = accumarray(gl, 1, [nG2 1]);
        md = accumarray(gl, d, [nG2 1], @median, NaN); md(G.slab_n_alpha < prm.slMinSlabs) = NaN;
        G.slab_median_dalpha = md;
    else
        G.slab_n_alpha = zeros(height(G), 1); G.slab_median_dalpha = nan(height(G), 1);
    end
end

function key = slab_key(lin, pp, sz, off, vox, mu, eI, hasAx, slice, KMUL, KOFF)
    % slab key (segment id, slab index along its primary axis) of voxels given by cropped-volume linear index
    key = nan(numel(lin), 1); a = find(hasAx(pp)); pa = pp(a);
    [a1, a2, a3] = ind2sub(sz, double(lin(a))); A3 = {a1, a2, a3}; clear a1 a2 a3
    s = zeros(numel(a), 1);
    for d = 1:3, s = s + ((A3{d} + off(d)) * vox - mu(pa, d)) .* eI(pa, d); end
    key(a) = pa * KMUL + floor(s / slice) + KOFF;
end

function [e1, coh, n] = weighted_axis(p, u, w, sel, nP, minN)
    % per-group principal axis of the weighted orientation tensor sum(w u u'); coh = (l1 - l2) / (l1 + l2)
    sel = sel & all(isfinite(u), 2) & isfinite(w) & w > 0;
    pairs = [1 1; 1 2; 1 3; 2 2; 2 3; 3 3]; Jv = zeros(nP, 6);
    for k = 1:6, Jv(:, k) = accumarray(p(sel), w(sel) .* u(sel, pairs(k,1)) .* u(sel, pairs(k,2)), [nP 1]); end
    n = accumarray(p(sel), 1, [nP 1]);
    e1 = nan(nP, 3); coh = nan(nP, 1); h = find(n >= minN);
    if ~isempty(h)
        [e, lam] = orient_axis(Jv(h, :));
        e1(h, :) = e; coh(h) = (lam(:,1) - lam(:,2)) ./ (lam(:,1) + lam(:,2) + eps);
    end
end

function n = nnz_valid(G)
    if istable(G) && height(G) > 0, n = nnz(G.valid); else, n = 0; end
end

function TL = tile_table(elig, wm, clsVol, th, off, sz, szFull, Tv, nTl, nT, SR, axS, cohS, A, blockOf, prm, eligA, alphaVol)
    % D: MRI-scale tiles on the full-volume grid (alpha: mean fiber inclination of the tile's alpha voxels)
    cF = zeros(nT, 1); sF = cF; nF = cF; nW = cF; nVe = cF; nEp = cF; aSum = cF; nAl = cF;
    for k = 1:nTl(3)
        zf = (k-1)*Tv + 1 : min(k*Tv, szFull(3)); zc = zf - off(3); zc = zc(zc >= 1 & zc <= sz(3));
        if isempty(zc), continue; end
        s3 = [sz(1) sz(2) numel(zc)];
        tid = @(idx) tile_of_chunk(idx, s3, off, Tv, nTl, k);
        E = elig(:, :, zc); idx = find(E);
        if ~isempty(idx)
            t2 = 2 * double(th(:, :, zc)); t2 = t2(idx); tl = tid(idx);
            cF = cF + accumarray(tl, cos(t2), [nT 1]); sF = sF + accumarray(tl, sin(t2), [nT 1]);
            nF = nF + accumarray(tl, 1, [nT 1]);
        end
        idx = find(wm(:, :, zc)); if ~isempty(idx), nW = nW + accumarray(tid(idx), 1, [nT 1]); end
        idx = find(eligA(:, :, zc));
        if ~isempty(idx)
            al = alphaVol(:, :, zc); al = double(al(idx)); tl = tid(idx);
            aSum = aSum + accumarray(tl, al, [nT 1]); nAl = nAl + accumarray(tl, 1, [nT 1]);
        end
        Cl = clsVol(:, :, zc); idx = find(Cl);
        if ~isempty(idx)
            tl = tid(idx); cv = double(Cl(idx));
            nVe = nVe + accumarray(tl, double(cv == 1), [nT 1]); nEp = nEp + accumarray(tl, double(cv == 2), [nT 1]);
        end
    end
    % structure orientation tensor per tile (valid structure voxels)
    okS = cohS >= prm.minCoh & all(isfinite(axS), 2);
    ts = sub2ind(nTl, ceil(SR.sub(okS,1) / Tv), ceil(SR.sub(okS,2) / Tv), ceil(SR.sub(okS,3) / Tv));
    u = axS(okS, :) ./ vecnorm(axS(okS, :), 2, 2);
    pairs = [1 1; 1 2; 1 3; 2 2; 2 3; 3 3]; Jv = zeros(nT, 6);
    for p = 1:6, Jv(:, p) = accumarray(ts, u(:, pairs(p,1)) .* u(:, pairs(p,2)), [nT 1]); end
    nSv = accumarray(ts, 1, [nT 1]);
    % microscopic geometry of the tile's anchors
    m = A.valid; ta = A.tile(m); da = A.dtheta(m);
    nMi = accumarray(ta, 1, [nT 1]);
    mMed = accumarray(ta, da, [nT 1], @median, NaN);
    mPerp = accumarray(ta, double(da > prm.perp), [nT 1]) ./ nMi;
    mPar  = accumarray(ta, double(da < prm.par), [nT 1]) ./ nMi;
    ma = A.valid_alpha; mDa = accumarray(A.tile(ma), A.dalpha(ma), [nT 1], @median, NaN);
    tileVox = Tv^3;
    keep = find(nW >= prm.tileMinWM * tileVox & nSv >= prm.tileMinStruct & nMi >= prm.tileMinAnchors & nF > 0);
    if isempty(keep), TL = table(); return; end
    [e1, lam] = orient_axis(Jv(keep, :));
    thS = rad2deg(display_to_conv(atan2(-e1(:,1), e1(:,2)), prm.zeroAxis, prm.ccw));
    incl = asind(min(1, abs(e1(:,3))));
    cohT = (lam(:,1) - lam(:,2)) ./ (lam(:,1) + lam(:,2) + eps);
    thF = mod(0.5 * atan2d(sF(keep), cF(keep)), 180);
    Rt = hypot(cF(keep), sF(keep)) ./ nF(keep);
    dT = axial_diff_deg(thF, thS);
    [ti, tj, tk] = ind2sub(nTl, keep);
    ctr = ([ti tj tk] - 0.5) * Tv;
    TL = table(keep, ti, tj, tk, blockOf(min(max(round(ctr), 1), szFull)), nW(keep) / tileVox, nF(keep), nSv(keep), ...
        nVe(keep) ./ nW(keep), nEp(keep) ./ nW(keep), (nVe(keep) + nEp(keep)) ./ nW(keep), thF, Rt, thS, incl, cohT, dT, ...
        nMi(keep), mMed(keep), mPerp(keep), mPar(keep), ...
        'VariableNames', {'tile','ti','tj','tk','block','wm_fraction','n_fiber_vox','n_struct_vox','pv_vessel', ...
        'pv_epvs','pv_total','thetaF_tile','R_tile','thetaS_tile','incl_tile','coh_tile','dtheta_tile', ...
        'n_micro','micro_median','micro_frac_perp','micro_frac_par'});
    TL.inclined = TL.incl_tile >= prm.maxIncl;
    TL.cls_tile  = geom_class(TL.dtheta_tile, prm);
    TL.cls_micro = geom_class(TL.micro_median, prm);
    TL.n_alpha_vox = nAl(keep);
    TL.alphaF_tile = aSum(keep) ./ max(nAl(keep), 1); TL.alphaF_tile(nAl(keep) == 0) = NaN;
    TL.dalpha_tile = abs(TL.incl_tile - TL.alphaF_tile);
    [TL.gamma_min_tile, TL.gamma_max_tile] = gamma_bounds(TL.dtheta_tile, TL.incl_tile, TL.alphaF_tile);
    TL.micro_median_dalpha = mDa(keep);
end

function tl = tile_of_chunk(idx, s3, off, Tv, nTl, k)
    [i1, i2, ~] = ind2sub(s3, idx);
    tl = sub2ind(nTl, ceil((i1 + off(1)) / Tv), ceil((i2 + off(2)) / Tv), k * ones(numel(idx), 1));
end

function c = geom_class(d, prm)
    % 1 = perpendicular, 2 = oblique, 3 = parallel
    c = 2 * ones(size(d)); c(d > prm.perp) = 1; c(d < prm.par) = 3; c(~isfinite(d)) = NaN;
end

function [e1, lam] = orient_axis(Jv)
    % principal (largest-eigenvalue) axis of orientation tensors; lam sorted descending, normalised to trace 1
    n = size(Jv, 1); e1 = nan(n, 3); lam = nan(n, 3);
    for i = 1:n
        J = [Jv(i,1) Jv(i,2) Jv(i,3); Jv(i,2) Jv(i,4) Jv(i,5); Jv(i,3) Jv(i,5) Jv(i,6)];
        [Ve, Lm] = eig(J); [l, o] = sort(diag(Lm), 'descend');
        e1(i, :) = Ve(:, o(1))'; lam(i, :) = l' / max(sum(l), eps);
    end
end

function U = unit_rows(G)
    U = G ./ vecnorm(G, 2, 2);
end

function [thN, nIn] = normal_enface(n, prm)
    % en-face angle of the normal (orient convention, deg) and its in-plane fraction
    nIn = hypot(n(:,1), n(:,2));
    thN = rad2deg(display_to_conv(atan2(-n(:,1), n(:,2)), prm.zeroAxis, prm.ccw));
    thN(~isfinite(nIn)) = NaN;
end

function [thV, phi] = axis_angles(t, prm)
    phi = rad2deg(asin(min(1, abs(t(:,3)))));
    phi(any(~isfinite(t), 2)) = NaN;
    thV = rad2deg(display_to_conv(atan2(-t(:,1), t(:,2)), prm.zeroAxis, prm.ccw));
    thV(any(~isfinite(t), 2)) = NaN;
end

% ---- statistics on anchor / piece / tile tables ----

function g = geom_stats(T, K, prm)
    % [median dtheta; frac perp; frac par; excess global; excess block; frac ALPS; ALPS null; ALPS excess]
    g = nan(8, 1); n = height(T);
    if n < prm.minRows, return; end
    d = T.dtheta; g(1) = median(d); g(2) = mean(d > prm.perp); g(3) = mean(d < prm.par);
    [~, ~, b] = unique(T.block); ng = zeros(K, 1); nb = zeros(K, 1);
    for k = 1:K
        ng(k) = median(axial_diff_deg(T.thetaF(randperm(n)), T.thetaS));
        nb(k) = median(axial_diff_deg(T.thetaF(perm_within(b)), T.thetaS));
    end
    if K > 0, g(4) = mean(ng) - g(1); g(5) = mean(nb) - g(1); end
    g(6:8) = alps_stats(T, prm, K);
end

function a = alps_stats(T, prm, K)
    % [fraction ALPS-consistent; null fraction; observed - null]. Null: fiber angles shuffled across rows
    % with each row's structure axis, radial class and cortical normal kept, so fiber-to-normal and
    % dtheta are recomputed together (they are not independent for radial in-plane structures).
    a = nan(3, 1);
    ok = isfinite(T.fibN) & isfinite(T.radS) & isfinite(T.thetaN) & isfinite(T.dtheta);
    n = nnz(ok);
    if n < prm.minRows, return; end
    rad = T.radS(ok) <= prm.radMax; thF = T.thetaF(ok); thN = T.thetaN(ok); thS = T.thetaS(ok);
    a(1) = mean(rad & T.fibN(ok) >= prm.tangMin & T.dtheta(ok) > prm.perp);
    if K > 0
        nl = zeros(K, 1);
        for k = 1:K
            f = thF(randperm(n));
            nl(k) = mean(rad & axial_diff_deg(f, thN) >= prm.tangMin & axial_diff_deg(f, thS) > prm.perp);
        end
        a(2) = mean(nl); a(3) = a(1) - a(2);
    end
end

function v = stat_anchor(T, K, prm)
    out = nan(8, 3);                       % rows as geom_stats (M_ANCH)
    for c = 1:3
        m = c == 3 | T.cls == c;
        out(:, c) = geom_stats(T(m, :), K, prm);
    end
    v = [out(:); out(:, 1) - out(:, 2)];
end

function v = stat_depth(T, K, prm, nb)
    out = nan(nb, 2, 6); b = discretize(T.depth_um, prm.depthEdges);
    for c = 1:2
        for k = 1:nb
            m = T.cls == c & b == k;
            if nnz(m) < prm.minRows, continue; end
            d = T.dtheta(m);
            out(k, c, :) = [median(d), mean(d > prm.perp), mean(d < prm.par), alps_stats(T(m, :), prm, K)'];
        end
    end
    v = out(:);
end

function v = stat_radial(T, K, prm)
    out = nan(2, 2, 4);
    for g = 1:2
        if g == 1, mg = T.radS <= prm.radMax; else, mg = T.radS > prm.radMax; end
        for c = 1:2
            m = mg & T.cls == c; n = nnz(m);
            if n < prm.minRows, continue; end
            d = T.dtheta(m); thF = T.thetaF(m); thS = T.thetaS(m); nm = zeros(K, 1);
            for k = 1:K, nm(k) = median(axial_diff_deg(thF(randperm(n)), thS)); end
            ex = NaN; if K > 0, ex = mean(nm) - median(d); end
            out(g, c, :) = [median(d), mean(d > prm.perp), mean(d < prm.par), ex];
        end
    end
    v = out(:);
end

function v = stat_radius(T, K, prm, nb)
    out = nan(nb, 2, 3);
    if ~ismember('radius_um', T.Properties.VariableNames), v = out(:); return; end
    b = discretize(T.radius_um, prm.radiusEdges);
    for c = 1:2
        for k = 1:nb
            m = T.cls == c & b == k;
            if nnz(m) < prm.minRows, continue; end
            d = T.dtheta(m); out(k, c, :) = [median(d), mean(d > prm.perp), mean(d < prm.par)];
        end
    end
    v = out(:);
end

function v = stat_shift(T, nD, K, prm)
    out = nan(nD, 3);
    for c = 1:3
        m = c == 3 | T.cls == c;
        for j = 1:nD
            e = nan(K, 1);
            for k = 1:K
                x = double(T.dShift(m, (j-1)*K + k)); y = T.dField(m); ok = isfinite(x) & isfinite(y);
                if nnz(ok) >= prm.minRows, e(k) = median(x(ok)) - median(y(ok)); end
            end
            out(j, c) = mean(e, 'omitnan');
        end
    end
    v = out(:);
end

function v = stat_shell(T, nSh, prm)
    out = nan(nSh, 2, 3);
    for c = 1:2
        for k = 1:nSh
            m = T.cls == c & T.shell == k;
            if nnz(m) < prm.minRows, continue; end
            d = T.dtheta(m); out(k, c, :) = [median(d), mean(d > prm.perp), mean(d < prm.par)];
        end
    end
    v = out(:);
end

function v = stat_piece(P, K, prm)
    % per class: [median dtheta, perp, par, excess global, ALPS, ALPS null, ALPS excess, frac radial,
    % median radius, median incl]; then vessel - EPVS
    out = nan(10, 2);
    for c = 1:2
        Pc = P(P.cls == c, :);
        Pv = Pc(Pc.valid, :); n = height(Pv);
        if n >= prm.minRows
            d = Pv.dtheta; nm = zeros(K, 1);
            for k = 1:K, nm(k) = median(axial_diff_deg(Pv.thetaF(randperm(n)), Pv.thetaS)); end
            ex = NaN; if K > 0, ex = mean(nm) - median(d); end
            out(1:7, c) = [median(d); mean(d > prm.perp); mean(d < prm.par); ex; alps_stats(Pv, prm, K)];
        end
        r = Pc.valid_axis & isfinite(Pc.radS);
        if nnz(r) >= prm.minRows, out(8, c) = mean(Pc.radS(r) <= prm.radMax); end
        if height(Pc) >= prm.minRows
            out(9, c)  = median(Pc.radius_um, 'omitnan');
            out(10, c) = median(Pc.incl_deg(Pc.valid_axis), 'omitnan');
        end
    end
    v = [out(:); out(:, 1) - out(:, 2)];
end

function v = stat_segment(G, K, prm, nm)
    % per class, rows as M_SEG; then vessel - EPVS. Unit = segment (unweighted). Paired rows use the
    % segments valid under both axes, so interior vs surface / geometric is compared on the same segments.
    out = nan(nm, 2);
    if ~istable(G) || height(G) == 0 || ~ismember('cls', G.Properties.VariableNames)
        v = [out(:); out(:, 1) - out(:, 2)]; return
    end
    for c = 1:2
        Gc = G(G.cls == c, :);
        r = Gc.valid_axis & isfinite(Gc.radS);
        if nnz(r) >= prm.minRows, out(8, c) = mean(Gc.radS(r) <= prm.radMax); end
        Gv = Gc(Gc.valid, :); n = height(Gv);
        if n < prm.minRows, continue; end
        d = Gv.dtheta; nl = zeros(K, 1);
        for k = 1:K, nl(k) = median(axial_diff_deg(Gv.thetaF(randperm(n)), Gv.thetaS)); end
        ex = NaN; if K > 0, ex = mean(nl) - median(d); end
        out(1:7, c) = [median(d); mean(d > prm.perp); mean(d < prm.par); ex; alps_stats(Gv, prm, K)];
        out(9, c)  = median(Gv.R, 'omitnan');
        out(10, c) = median(Gv.axis_coh, 'omitnan');
        out(11, c) = median(Gv.enface_surf_vs_int_deg(Gv.valid_surf), 'omitnan');
        a = Gv.anchor_median_dtheta - d;
        if nnz(isfinite(a)) >= prm.minRows, out(12, c) = median(a, 'omitnan'); end
        ps = Gv.valid_surf & isfinite(Gv.dtheta_surf);
        if nnz(ps) >= prm.minRows
            out(13:16, c) = [median(d(ps)); median(Gv.dtheta_surf(ps)); mean(d(ps) > prm.perp); mean(Gv.dtheta_surf(ps) > prm.perp)];
        end
        pg = Gv.valid_geo & isfinite(Gv.dtheta_geo);
        if nnz(pg) >= prm.minRows
            out(17:20, c) = [median(d(pg)); median(Gv.dtheta_geo(pg)); mean(d(pg) > prm.perp); mean(Gv.dtheta_geo(pg) > prm.perp)];
        end
        pl = Gv.valid_local;                       % same segments, same fibers for the three dtheta versions
        if nnz(pl) >= prm.minRows
            fx = Gv.fixedaxis_mean_dtheta(pl); lc = Gv.local_mean_dtheta(pl);
            out(21:27, c) = [median(d(pl)); median(fx); median(lc); mean(d(pl) > prm.perp); ...
                             mean(Gv.local_frac_perp(pl)); median(lc - fx); median(fx - d(pl))];
        end
        out(28, c) = median(Gv.local_coverage, 'omitnan');
    end
    v = [out(:); out(:, 1) - out(:, 2)];
end

function v = stat_slices(T, K, prm, nm)
    % cross-section dtheta, rows as M_SLC per class, then vessel - EPVS. Vessels with >= slMinSlabs valid
    % cross-sections; "vw" metrics weight each cross-section by 1 / (its vessel's number of cross-sections),
    % so every vessel counts once. A vessel = (block, piece_id), so a vessel drawn twice by the block
    % bootstrap counts twice.
    out = nan(nm, 2);
    if ~istable(T) || height(T) == 0 || ~ismember('valid', T.Properties.VariableNames)
        v = [out(:); out(:, 1) - out(:, 2)]; return
    end
    for c = 1:2
        Tc = T(T.valid & T.cls == c, :);
        if height(Tc) == 0, continue; end
        g = findgroups(Tc.block, Tc.piece_id); ns = accumarray(g, 1);
        Tc = Tc(ns(g) >= prm.slMinSlabs, :);
        if height(Tc) == 0, continue; end
        g = findgroups(Tc.block, Tc.piece_id); ns = accumarray(g, 1);
        if numel(ns) < prm.minRows, continue; end
        d = Tc.dtheta; w = 1 ./ ns(g);
        vmed  = accumarray(g, d, [], @median);
        viqr  = accumarray(g, d, [], @(x) diff(prctile(x, [25 75])));
        vperp = accumarray(g, double(d > prm.perp)) ./ ns;
        q = wquantile(d, w, [0.5 0.1 0.25 0.75 0.9]);
        ex = NaN;
        if K > 0
            n = numel(d); nl = zeros(K, 1);
            for k = 1:K, nl(k) = wquantile(axial_diff_deg(Tc.thetaF(randperm(n)), Tc.thetaS), w, 0.5); end
            ex = mean(nl) - q(1);
        end
        out(:, c) = [median(d); q(:); sum(w .* (d > prm.perp)) / sum(w); sum(w .* (d < prm.par)) / sum(w); ...
                     median(vmed); median(viqr); mean(vperp > 0.5); ex; median(ns)];
    end
    v = [out(:); out(:, 1) - out(:, 2)];
end

function v = stat_alpha(T, K, prm, nm)
    % phi / alpha geometry, rows as M_ALPHA per class, then vessel - EPVS. T: rows with a coherent structure axis
    % and a defined fiber alpha (valid_alpha; no inclination limit). Null: fiber alpha shuffled across rows.
    % gamma rows also need a finite dphi; the 3-D perpendicular fraction lies between frac_gamma_min_perp and
    % frac_gamma_max_perp (the fiber's tilt direction is unknown).
    out = nan(nm, 2);
    if ~istable(T) || height(T) == 0 || ~ismember('dalpha', T.Properties.VariableNames)
        v = [out(:); out(:, 1) - out(:, 2)]; return
    end
    for c = 1:2
        Tc = T(T.cls == c & isfinite(T.dalpha), :); n = height(Tc);
        if n < prm.minRows, continue; end
        da = Tc.dalpha; nl = zeros(K, 1);
        for k = 1:K, nl(k) = median(abs(Tc.alphaS - Tc.alphaF(randperm(n)))); end
        ex = NaN; if K > 0, ex = mean(nl) - median(da); end
        rs = corr(Tc.alphaS, Tc.alphaF, 'type', 'Spearman');
        g = isfinite(Tc.gamma_min) & isfinite(Tc.gamma_max); gm = nan(4, 1);
        if nnz(g) >= prm.minRows
            gm = [median(Tc.gamma_min(g)); median(Tc.gamma_max(g)); ...
                  mean(Tc.gamma_min(g) > prm.perp); mean(Tc.gamma_max(g) > prm.perp)];
        end
        out(:, c) = [median(Tc.alphaF); median(Tc.alphaS); median(da); mean(da < prm.par); mean(da > prm.perp); ...
                     ex; rs; gm];
    end
    v = [out(:); out(:, 1) - out(:, 2)];
end

function q = wquantile(x, w, p)
    [x, o] = sort(x(:)); w = w(:); w = w(o); c = cumsum(w) / sum(w);
    q = nan(numel(p), 1);
    for i = 1:numel(p), q(i) = x(find(c >= p(i) - 1e-12, 1)); end
end

function B = nan_boot(n, nBoot)
    B = struct('pt', nan(n, 1), 'reps', nan(n, nBoot), 'lo', nan(n, 1), 'hi', nan(n, 1));
end

function v = stat_piece_depth(P, K, prm, nb)
    % per depth bin x class: [frac radial, median dtheta, perp, par, ALPS, ALPS null, ALPS excess]
    out = nan(nb, 2, 7); b = discretize(P.depth_um, prm.depthEdges);
    for c = 1:2
        for k = 1:nb
            m = P.cls == c & b == k;
            r = m & P.valid_axis & isfinite(P.radS);
            if nnz(r) >= prm.minRows, out(k, c, 1) = mean(P.radS(r) <= prm.radMax); end
            mv = m & P.valid;
            if nnz(mv) >= prm.minRows
                d = P.dtheta(mv);
                out(k, c, 2:7) = [median(d), mean(d > prm.perp), mean(d < prm.par), alps_stats(P(mv, :), prm, K)'];
            end
        end
    end
    v = out(:);
end

function v = stat_tiles(T, prm)
    v = nan(8, 1);
    if isempty(T) || height(T) == 0, return; end
    T = T(~T.inclined, :);
    if height(T) < prm.minRows, return; end
    ok = isfinite(T.cls_tile) & isfinite(T.cls_micro);
    v(1) = mean(T.cls_tile(ok) == T.cls_micro(ok));
    v(2) = corr(T.dtheta_tile(ok), T.micro_median(ok), 'type', 'Spearman');
    v(3) = mean(T.dtheta_tile > prm.perp); v(4) = mean(T.micro_frac_perp, 'omitnan');
    v(5) = mean(T.dtheta_tile < prm.par);  v(6) = mean(T.micro_frac_par, 'omitnan');
    v(7) = median(T.R_tile); v(8) = median(T.pv_total);
end

% ---- bootstrap machinery ----

function B = boot_stat(T, fun, nBoot, Kpt, Kb)
    if isempty(T) || ~istable(T) || height(T) == 0
        B.pt = fun(T, Kpt); B.reps = nan(numel(B.pt), nBoot); B.lo = B.pt * NaN; B.hi = B.lo; return
    end
    B.pt = fun(T, Kpt);
    B.reps = nan(numel(B.pt), nBoot);
    cells = block_cells(T.block);
    for b = 1:nBoot, B.reps(:, b) = fun(resample_blocks(T, cells), Kb); end
    B.lo = prctile(B.reps, 2.5, 2); B.hi = prctile(B.reps, 97.5, 2);
end

function cells = block_cells(block)
    [~, ~, gi] = unique(block);
    cells = accumarray(gi, (1:numel(block))', [], @(v) {v});
end

function T2 = resample_blocks(T, cells)
    nU = numel(cells); pick = cells(randi(nU, nU, 1));
    T2 = T(vertcat(pick{:}), :);
    T2.block = repelem((1:nU)', cellfun(@numel, pick));
end

function p = perm_within(g)
    n = numel(g);
    [~, o1] = sortrows([g(:), (1:n)']);
    [~, o2] = sortrows([g(:), rand(n, 1)]);
    p = zeros(n, 1); p(o1) = o2;
end

function BS = binned_sums(blk, bin, nb, Y)
    ok = isfinite(bin) & bin >= 1 & bin <= nb;
    blk = blk(ok); bin = bin(ok); Y = Y(ok, :);
    [~, ~, bi] = unique(blk); nBlk = numel(unique(blk)); m = size(Y, 2);
    S = zeros(nBlk, nb, m); N = zeros(nBlk, nb, m);
    for j = 1:m
        if nBlk == 0, break; end
        f = isfinite(Y(:, j)); if ~any(f), continue; end
        S(:,:,j) = accumarray([bi(f), bin(f)], Y(f, j), [nBlk nb]);
        N(:,:,j) = accumarray([bi(f), bin(f)], 1, [nBlk nb]);
    end
    BS = struct('S', S, 'N', N, 'nb', nb, 'm', m);
end

function B = boot_binned(BS, fun, nBoot)
    nBlk = size(BS.S, 1); nb = BS.nb; m = BS.m;
    if nBlk == 0
        B.pt = fun(zeros(nb, m), zeros(nb, m)); B.reps = nan(numel(B.pt), nBoot);
        B.lo = nan(size(B.pt)); B.hi = nan(size(B.pt)); return
    end
    S2 = reshape(BS.S, nBlk, nb * m); N2 = reshape(BS.N, nBlk, nb * m);
    B.pt = fun(reshape(sum(S2, 1), nb, m), reshape(sum(N2, 1), nb, m));
    B.reps = nan(numel(B.pt), nBoot);
    for b = 1:nBoot
        c = accumarray(randi(nBlk, nBlk, 1), 1, [nBlk 1])';
        B.reps(:, b) = fun(reshape(c * S2, nb, m), reshape(c * N2, nb, m));
    end
    B.lo = prctile(B.reps, 2.5, 2); B.hi = prctile(B.reps, 97.5, 2);
end

function v = stat_means(S, N, minN)
    M = S ./ N; M(N < minN) = NaN; v = M(:);
end

function B = boot_density(DN, nb, nBoot)
    % pieces per mm^3 of WM, per depth bin x class; pieces and WM volume resampled with the same blocks
    ub = unique([DN.pBlk(:); DN.wBlk(:)]); nU = numel(ub);
    [~, pb] = ismember(DN.pBlk, ub); [~, wb] = ismember(DN.wBlk, ub);
    okp = isfinite(DN.pBin); okw = isfinite(DN.wBin);
    Pc = zeros(nU, nb, 2);
    for c = 1:2
        m = okp & DN.pCls == c;
        if any(m), Pc(:, :, c) = accumarray([pb(m) DN.pBin(m)], 1, [nU nb]); end
    end
    Wc = zeros(nU, nb);
    if any(okw), Wc = accumarray([wb(okw) DN.wBin(okw)], 1, [nU nb]) * DN.scale * DN.voxMm3; end
    f = @(w) reshape(squeeze(sum(Pc .* w, 1)) ./ sum(Wc .* w, 1)', [], 1);
    B.pt = f(ones(nU, 1)); B.reps = nan(numel(B.pt), nBoot);
    for b = 1:nBoot, B.reps(:, b) = f(accumarray(randi(nU, nU, 1), 1, [nU 1])); end
    B.lo = prctile(B.reps, 2.5, 2); B.hi = prctile(B.reps, 97.5, 2);
end

function T = add_replication(T, keys)
    [g, ~] = findgroups(T(:, keys));
    rep = splitapply(@(lo, hi) all(lo > 0) || all(hi < 0), T.lo, T.hi, g);
    T.replicated = rep(g);
end

% ---- layouts and labels ----

function L = layout(varargin)
    % table of labels for an array whose first named dimension varies fastest
    names = varargin(1:2:end); vals = varargin(2:2:end); n = numel(names);
    sz = cellfun(@numel, vals); idx = cell(1, n);
    if n == 1
        idx{1} = (1:sz)';
    else
        rg = arrayfun(@(k) 1:sz(k), 1:n, 'UniformOutput', false);
        [idx{1:n}] = ndgrid(rg{:});
    end
    L = table();
    for k = 1:n
        x = vals{k}(idx{k}(:));
        if iscell(x), L.(names{k}) = string(x(:)); else, L.(names{k}) = x(:); end
    end
end

function s = join_labels(L)
    s = strings(height(L), 1);
    for k = 1:width(L), s = s + string(L.Properties.VariableNames{k}) + "=" + string(L{:, k}) + ";"; end
end

function [pt, lo, hi] = sel(B, L, varargin)
    % B values in rows of L matching every name/value pair, in L order
    m = true(height(L), 1);
    for k = 1:2:numel(varargin)
        if isempty(varargin{k+1}), continue; end
        m = m & string(L.(varargin{k})) == string(varargin{k+1});
    end
    pt = B.pt(m); lo = B.lo(m); hi = B.hi(m);
end

% ---- geometry helpers ----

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

function a = field_angle(Fc, Fs, Fw, wm, s1, s2, s3, minW, needWM)
    sz = size(wm); n3 = size(wm, 3); a = nan(numel(s1), 1);
    in = s1 >= 1 & s1 <= sz(1) & s2 >= 1 & s2 <= sz(2) & s3 >= 1 & s3 <= n3;
    li = sub2ind([sz(1) sz(2) n3], s1(in), s2(in), s3(in));
    ok = Fw(li) >= minW;
    if needWM, ok = ok & wm(li); end
    v = nan(numel(li), 1);
    v(ok) = mod(rad2deg(0.5 * atan2(double(Fs(li(ok))), double(Fc(li(ok))))), 180);
    a(in) = v;
end

function S = orient_variogram(th, elig, rUm, vox, nSamp)
    idx = find(elig); n1 = size(elig, 1); n2 = size(elig, 2); n3 = size(elig, 3);
    if numel(idx) > nSamp, idx = idx(randperm(numel(idx), nSamp)); end
    [s1, s2, s3] = ind2sub([n1 n2 n3], idx); t1 = double(th(idx));
    C = nan(numel(rUm), 1); np = zeros(numel(rUm), 1);
    for k = 1:numel(rUm)
        a = 2 * pi * rand(numel(idx), 1); d = rUm(k) / vox;
        p1 = round(s1 + d * cos(a)); p2 = round(s2 + d * sin(a));
        in = p1 >= 1 & p1 <= n1 & p2 >= 1 & p2 <= n2;
        li = sub2ind([n1 n2 n3], p1(in), p2(in), s3(in));
        ok = elig(li); t0 = t1(in);
        dt = t0(ok) - double(th(li(ok)));
        C(k) = mean(cos(2 * dt)); np(k) = numel(dt);
    end
    Cfar = mean(cos(2 * (t1 - double(th(idx(randperm(numel(idx))))))));
    rho  = (C - Cfar) / (1 - Cfar);
    S = struct('r_um', rUm(:), 'C', C, 'rho', rho, 'n_pairs', np, 'C_far', Cfar, 'corrlen_um', cross_len(rUm(:), rho, exp(-1)));
end

function L = cross_len(r, rho, thr)
    L = NaN; k = find(rho < thr, 1);
    if isempty(k), return; end
    if k == 1, L = r(1); return; end
    L = r(k-1) + (thr - rho(k-1)) * (r(k) - r(k-1)) / (rho(k) - rho(k-1));
end

function m = subsample(m, n)
    if isfinite(n) && nnz(m) > n
        f = find(m); m(:) = false; m(f(randperm(numel(f), n))) = true;
    end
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

function RC = rot_rc(RC, k, sz)
    % [row col] of points after rot90(image of size sz, k)
    for s = 1:abs(k)
        if k > 0, RC = [sz(2) + 1 - RC(:, 2), RC(:, 1)];
        else,     RC = [RC(:, 2), sz(1) + 1 - RC(:, 1)];
        end
        sz = sz([2 1]);
    end
end

function k = rot_k(sub, reg)
    % rot90 k making the dim-3 slices upright (gyrus on top), as in export_orient_rgb_tif.m
    s = lower(strrep(sub, '_', '')); isOcc = contains(lower(reg), 'occ'); k = 0;
    if isOcc && (strcmp(s, 'caa6') || strcmp(s, 'caa22')), k = -1;
    elseif isOcc && strcmp(s, 'caa26'), k = 1; end
end

% ---- figures ----

function [f, tl] = new_fig(nr, nc)
    f  = figure('Color', 'w', 'Position', [40 40 430*nc 380*nr]);
    tl = tiledlayout(f, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
end

function save_fig(f, outDir, name)
    exportgraphics(f, fullfile(outDir, [name '.png']), 'Resolution', 300);
    savefig(f, fullfile(outDir, [name '.fig']));
end

function h = plot_ci(ax, x, pt, lo, hi, col, mk, ls)
    x = x(:); pt = pt(:); lo = lo(:); hi = hi(:);
    ok = isfinite(pt) & isfinite(lo) & isfinite(hi);
    if nnz(ok) >= 2
        fill(ax, [x(ok); flipud(x(ok))], [lo(ok); flipud(hi(ok))], col, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    end
    okp = isfinite(pt);
    h = plot(ax, x(okp), pt(okp), 'Color', col, 'LineStyle', ls, 'Marker', mk, 'MarkerFaceColor', 'w', 'LineWidth', 1.5);
end

function h = plot_pt(ax, x, pt, lo, hi, col, mk)
    h = errorbar(ax, x, pt, pt - lo, hi - pt, 'Marker', mk, 'Color', col, 'MarkerFaceColor', col, ...
        'MarkerEdgeColor', 'k', 'MarkerSize', 7, 'LineWidth', 1.4, 'CapSize', 6, 'LineStyle', 'none');
end

function L = edge_labels(e)
    L = cell(1, numel(e) - 1);
    for k = 1:numel(e) - 1
        if isinf(e(k+1)), L{k} = sprintf('>%g', e(k)); else, L{k} = sprintf('%g–%g', e(k), e(k+1)); end
    end
end