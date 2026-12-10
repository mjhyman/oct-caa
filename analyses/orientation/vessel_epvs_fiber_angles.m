%% vessel_epvs_fiber_angles.m
% Main analysis: orientation of vessels and EPVS, sampled every SAMPLE_UM along their own path, in spherical
% coordinates, and their relation to the as-PSOCT optic axis (fiber orientation). Control subjects (CAA26,
% CAA6), frontal and occipital white matter. Choose the analyses in ANALYSES below.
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
%   radS       3-D angle between the sample axis and the cortical normal (0 = radial)
%   fibN       en-face angle between the optic axis and the cortical normal (90 = tangential fibers)
% In-plane angles become ill-defined as theta -> 0 (the xy projection shrinks): theta < THETA_SHADE_DEG is
% shaded in the maps and left out of the phi violins and dphi statistics (supplementary versions keep all).
% Random 3-D orientations have p(theta) = sin(theta): map theta bins have equal cos(theta) width (equal area
% on the sphere), so random orientations give a flat map; the theta violins overlay the sin(theta) density.
%
% Samples
%   Each piece (watershed branch x class) of vessel_orientation_isosurface.m is parametrised by geodesic
%   distance inside its own mask from one end (double sweep: the farthest voxel from the farthest voxel),
%   so curved vessels are followed. Pieces larger than MAX_BOX_VOX fall back to the straight principal axis.
%   Bins of SAMPLE_UM along that path; a remainder >= MIN_LAST_UM is its own sample, a shorter one joins the
%   last. Pieces shorter than MIN_PIECE_UM give no sample.
%   Sample axis: principal axis of sum(w u u') over its interior voxels (>= INTERIOR_VOX deep; a thinner
%   sample uses its deepest voxels), u = local voxel axis (AXIS_SOURCE = 'voxel'; axis_piece is constant within a
%   piece and gives every sample the piece's axis), w = tube coherence.
%   Axis coherence (per sample) = (l1 - l2) / (l1 + l2); whole-piece coherence is reported only.
%   Optic axis: eligible voxels (WM, outside every vessel / EPVS, retardance >= floor) <= SHELL_MAX_UM from
%   the sample's class mask whose nearest voxel of that class is in the sample (vessels and EPVS each get
%   their own shell). shell_cover = eligible / all non-class voxels of that shell.
% Weights: every sample counts once; maps combined across subjects weight each subject equally.
% Null: phi_oa shuffled across samples of the same volume and class (spatial nulls: ANALYSES.spatial_null).
% CIs: BLOCK_UM blocks resampled within volume. n = 2 subjects: CIs describe these specimens only.
%
% Vessel trees: skeleton of the vessel segmentation -> graph (end points, junctions, edges); short spurs pruned,
% loops broken by a maximum-diameter spanning tree. Per tree the candidate trunk is the end-to-end path with the
% largest sum of length x diameter; other edges are branches, generation = junctions from the trunk. Labels go to
% every vessel voxel (nearest labelled skeleton voxel) and to each sample (fraction of its voxels on the trunk).
% A tree has a trunk only if it is >= TRUNK_MIN_LEN_UM long and its trunk median diameter >= TRUNK_MIN_DIAM
% (applied at the analysis stage, so these two can be changed with RUN_STAGE = 'figures').
% Vessel width: median skeleton diameter per sample, (2 x distance to the wall - 1 voxel); one cut-off for all
% volumes from a two-component mixture on log10 diameter (median if one component fits better).
%
%   RUN_STAGE = 'all'     : compute, save samples.mat + CSVs, run the selected analyses
%   RUN_STAGE = 'figures' : run the selected analyses from SAMPLES_MAT (analyses whose data were not computed
%                           in that run are skipped with a warning)
%   QC_ONLY = true        : sample only QC_PIECES of QC_VOLUME and draw FigQC1 (QC pieces) + FigM1 (methods schematic)
%   TEST_MODE = true      : quick run on a random subset of pieces (TEST_N_PIECES per class and volume) and,
%                           optionally, only TEST_VOLUMES; fewer bootstrap / shuffle repeats; output in TEST_*.
%                           All vessels / EPVS still mask the tissue and claim their shell voxels, so each
%                           selected piece gets exactly the samples and values a full run would give it.

clearvars -except caa*
close all; clc

%% 0. Run selection --------------------------------------------------------
RUN_STAGE   = 'figures';              % 'all' | 'figures'
SAMPLES_MAT = '/projectnb/npbssmic/ns/CAA/figures/orientation/vessel_epvs_fiber_angles/QC_20261209_164019/samples.mat';                 % for 'figures': samples.mat of a previous run
TEST_MODE   = false;

ANALYSES = struct( ...
    'core',           true, ...  %    theta / phi violins (Fig1-3), type 1 / type 2 heatmaps (Fig4-5), summary tables
    'qc_sampling',    true, ...  % 1  sampling QC: example pieces in 3-D, en-face slice with sample and optic axes
    'spatial_null',   true, ...  % 2  dphi vs global, block-shuffled and shifted-field nulls
    'vessel_level',   true, ...  % 3  one value per vessel (median over its samples)
    'sensitivity',    true, ...  % 4  sample length and shell distance (re-sampling: slow), theta / coherence cut-offs
    'alps_config',    true, ...  % 5  ALPS-type configuration: radial structure, tangential fibers, perpendicular
    'by_coherence',   true, ...  % 6  by optic-axis coherence R (single tract vs crossing)
    'by_depth',       true, ...  % 7  by depth below the gray/white boundary
    'by_radius',      true, ...  % 8  by sample radius
    'along_vessel',   true, ...  % 9  dphi correlation along each vessel vs distance-matched pairs across vessels
    'epvs_vs_vessel', true, ...  % 10 each EPVS sample vs the vessel inside it
    'fiber_alpha',    true, ...  % 11 fiber inclination from retardance; bounds on the 3-D structure-fiber angle
    'mri_scale',      true, ...  % 12 1 mm tiles: tile geometry vs the microscopic geometry
    'width_classes',  true, ...  % 13 vessels split into narrow / wide by diameter (EPVS not split): width figure, violins, stats
    'agreement_stack',true, ...  % 14 en-face stacks of per-voxel cos(2 dphi) in the shells (vessels, EPVS): TIFF + montage
    'odf_stack',      true, ...  % 15 en-face stacks of rose glyphs: fibers, all vessels, trunks / branches (wide / narrow if no trees): TIFF + montage
    'trunk_branch',   true, ...  % 16 vessel skeleton graph -> trunks / branches: violins, QC slab, tree tables
    'methods',        true);     % 17 methods figures (no data needed): FigM1 theta / shell optic axis / dphi;
                                 %    FigM2 vessel structure-tensor axis (+ FigSM2 details); FigM3 EPVS axis

%% 1. Config ---------------------------------------------------------------
SUBJECTS    = {'CAA26','CAA6'};
REGIONS     = {'front','occip'};
REG_LABEL   = struct('front', 'Frontal', 'occip', 'Occipital');
REG_COLOR   = struct('front', [0.20 0.45 0.75], 'occip', [0.85 0.45 0.10]);
SUBJ_MARKER = {'o','s'};
SUBJ_LS     = {'-','--'};
CLS_LAB     = {'Vessel','EPVS'};
CLS_COLOR   = [0.80 0.20 0.15; 0.15 0.45 0.80];

VOX_UM  = 20;                     % isotropic
ISO_DIR = '/projectnb/npbssmic/ns/CAA/figures/orientation/vessel_isosurface/20261203_010303/';
ROOT    = '/projectnb/npbssmic/ns/CAA/';
AXIS_SOURCE = 'voxel';            % voxel axis: 'voxel' (local structure tensor, varies along the piece) |
                                  % 'piece' (axis_piece = ONE axis per piece, copied to every voxel: no local axis)

ORIENT_UNITS     = 'deg';
ORIENT_ZERO_AXIS = 'dim2';        % must match vessel_orientation_isosurface.m
ORIENT_CCW       = false;

RET_FLOOR_PCTL = 10;              % optic-axis reliability floor: percentile of pooled control WM retardance, per region
RET_REF_PCTL   = 99;              % fiber alpha reference (in-plane fibers), same pool
RET_SAMPLE     = 2e6;

% sampling along each piece
SAMPLE_UM      = 100;             % sample length along the path
MIN_LAST_UM    = 50;              % remainder >= this is its own sample, else it joins the last sample
MIN_PIECE_UM   = 100;             % shorter pieces give no sample (path length incl. one voxel)
MAX_BOX_VOX    = 2e8;             % larger piece bounding boxes: straight principal-axis coordinate instead
INTERIOR_VOX   = 2;               % axis voxels at least this deep (bwdist units); thinner samples: deepest voxels
COUNT_BRANCHES = true;            % skeleton branch points per piece (QC: pieces should be unbranched)

% validity per sample
MIN_AXIS_VOX    = 3;              % interior voxels with an axis
MIN_AXIS_COH    = 0.5;            % (l1 - l2) / (l1 + l2) of the sample's tensor; 0.5 ~ +-54 deg spread
SHELL_MAX_UM    = 100;            % optic-axis voxels within this distance of the surface
MIN_OA_VOX      = 10;             % eligible optic-axis voxels
MIN_SHELL_COVER = 0.3;            % eligible / all shell voxels
THETA_SHADE_DEG = 45;             % in-plane angles (phi_struct, dphi, phi_norm) shaded / excluded below this

% cortical frame
NORMAL_SIGMA_UM    = 100;
NORMAL_MIN_INPLANE = 0.5;         % en-face fraction of the normal needed for phi_norm and fibN
RADIAL_MAX_DEG     = 30;          % radial structure: 3-D axis within this of the cortical normal
TANG_MIN_DEG       = 60;          % tangential fibers: optic axis >= this from the en-face normal

% figures and statistics
N_THETA_BINS  = 6;                % equal-area theta bins: edges acos(1 - k / N)
PHI_STEP_DEG  = 15;               % phi_struct bins (0-180)
DPHI_STEP_DEG = 10;               % dphi / phi_norm bins (0-90)
VIOLIN_BW_DEG = 2;                % Gaussian kernel SD (reflected at the range ends; wrapped for phi_struct)
N_SHUFFLE     = 100;
MIN_EXP_COUNT = 5;                % obs / expected cells with fewer expected samples are blank
PERP_DEG      = 60;
PAR_DEG       = 30;
MIN_ROWS      = 20;
BLOCK_UM      = 1200;
N_BOOT        = 500;
N_BOOT_SMALL  = 200;              % stratified, sensitivity and per-analysis CIs
FONT          = 11;

% 1 sampling QC
QC_VOLUME     = 'CAA26 Occipital';
QC_Z          = NaN;              % QC slice (full-volume dim-3 index); NaN = slice with the most sampled voxels
QC_N_PER_TYPE = 2;                % example pieces per type (straight, curved, branched) and class
QC_SLAB_UM    = 60;               % samples whose centroid is within +- this of the slice are drawn
QC_MAX_VOX    = 30000;            % voxels drawn per example piece
QC_PIECES     = 10587;            % piece ids (pieces.csv / tensor_voxel.mat of QC_VOLUME) drawn in FigQC1 (one row
                                  % each); [] = automatic examples (straight / curved / branched)
QC_ONLY       = true;            % true: sample only QC_PIECES in QC_VOLUME (every vessel / EPVS still masks tissue and
                                  % claims its shell, so the values equal a full run); draws FigQC1 + FigM1 only
QC_GLYPH_UM   = 60;               % optic-axis glyphs in FigQC1 / FigM1: one per cube of this size (shell voxels averaged)
QC_TILT_DEG   = 30;               % FigQC1 camera: looking down through the section (gyrus at the top, as the stacks),
                                  % tilted by this angle about the horizontal axis so the through-plane course shows
QC_COLOR_UPRIGHT = true;          % as COLOR_UPRIGHT in vessel_orientation_isosurface.m: RGB key in the upright display
                                  % frame (R = vertical, G = horizontal, B = through-plane)
% 2 spatial null
FIELD_SIGMA_UM = 100;             % smoothing of the optic-axis field (doubled-angle components)
FIELD_MIN_W    = 0.2;             % minimum smoothed weight of eligible voxels
SHIFT_UM       = [400 1600];      % rigid in-plane shifts of the field
N_SHIFT        = 10;              % random directions per shift distance
N_NULL_BOOT    = 3;               % shuffles inside each bootstrap replicate
% 3 vessel level
VL_MIN_SAMPLES = 1;               % valid samples per vessel
% 4 sensitivity
SENS_RUNS     = {'sampleUm', 50; 'sampleUm', 200; 'shellMaxUm', 50; 'shellMaxUm', 200};   % re-sampled
SENS_THETA    = [30 60];          % post hoc theta cut-offs
SENS_AXIS_COH = 0.8;              % post hoc axis-coherence cut-off
% 6-8 strata
R_EDGES         = [0 0.3 0.6 0.8 1];
DEPTH_EDGES_UM  = [0 500 1000 2000 Inf];
RADIUS_EDGES_UM = [0 30 50 80 150 Inf];
% 9 along the vessel
AV_MAX_LAG  = 10;                 % lags in samples (x SAMPLE_UM)
AV_N_QUERY  = 3000;               % query samples for distance-matched pairs across vessels
% 10 EPVS vs the vessel inside it
PAIR_MAX_UM   = 40;               % vessel voxel within this of an EPVS voxel = inside / touching it
PAIR_MIN_FRAC = 0.5;              % share of a vessel sample's voxels within PAIR_MAX_UM
% 11 fiber alpha
ALPHA_BIN_EDGES = 0:15:90;
ALPHA_REF_PER_VOLUME = true;     % ret_ref from each volume's own WM (true) or pooled per region across subjects (false):
                                  % per volume removes subject differences in overall retardance (e.g. myelin content)
% 12 MRI scale
TILE_UM          = 1000;
TILE_MIN_WM      = 0.5;           % WM fraction of the tile
TILE_MIN_SAMPLES = 5;             % valid samples per tile and class

% 13 width classes
WIDTH_MIN_DBIC = 10;               % the mixture must beat one component by this much BIC, else the median is the cut
% 14 agreement stack
STACK_N_MONTAGE = 12;              % sections shown in the montage figure (evenly spaced over the WM sections)
% 15 ODF stack
ODF_TILE_UM = 500;                 % glyph tile
ODF_SLAB_UM = 200;                 % slab thickness (one stack page per slab)
ODF_BINS    = 18;                  % azimuth bins over 0-180 deg
ODF_BASE_UM = 40;                  % pixel size of the background section in the glyph pages (20 = native; set at
                                   % sampling: a 'figures' redraw keeps the value of the saved run)
ODF_PAGE_DPI = 250;                % resolution of the rendered stack pages and montage
% 16 trunk / branch (vessel skeleton graph; computed in the sampling stage, thresholds applied at the analysis stage)
TREE_SEG_FIELD   = 'seg';         % skeleton from this vessel-segmentation field of the volume (continuous through
                                  % EPVS); '' or missing = the vessel pieces only. Vessel piece voxels are always added
TREE_SPUR_UM     = 60;            % terminal skeleton branches shorter than max(this, 1.5 x widest other diameter at
                                  % their junction) are pruned (surface roughness)
TREE_QC_SLAB_UM  = 400;           % thickness of the en-face QC slab (Fig24)
TRUNK_MIN_LEN_UM = 500;           % a vessel tree has a trunk only if its skeleton length >= this ...
TRUNK_MIN_DIAM   = 'width_cut';   % ... and its trunk path's median diameter >= this (um); 'width_cut' = analysis 13 cut-off
TB_PURE_FRAC     = 0.75;          % sample = trunk if >= this fraction of its voxels map to the trunk, branch if
                                  % <= 1 - this; in between (straddles a junction): excluded

% 17 methods figures
EPVS_SIGMA_ALPHA = 2;             % FigM3: EPVS axis from the centreline tensor, sigma_I = this x local radius.
                                  % Set to the value used in vessel_orientation_isosurface.m
EPVS_ROUGHNESS   = 0.25;          % FigM3 synthetic EPVS: wall irregularity (SD of the radius, fraction)

% test mode
TEST_N_PIECES  = 300;             % random pieces per class and volume (among pieces spanning >= MIN_PIECE_UM)
TEST_VOLUMES   = {};              % e.g. {'CAA26 Occipital'}; empty = all four volumes
if QC_ONLY
    TEST_MODE = false; TAG = 'QC_';
    fprintf('QC ONLY: pieces %s of %s; FigQC1 and FigM1.\n', mat2str(QC_PIECES), QC_VOLUME);
    assert(~isempty(QC_PIECES), 'QC_ONLY needs QC_PIECES.');
elseif TEST_MODE
    N_BOOT = 100; N_BOOT_SMALL = 50; N_SHUFFLE = 20; N_SHIFT = 4; TAG = 'TEST_';
    fprintf('TEST MODE: %d pieces per class and volume, N_BOOT %d, N_SHUFFLE %d.\n', TEST_N_PIECES, N_BOOT, N_SHUFFLE);
elseif ~QC_ONLY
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
    'normalMinIn', NORMAL_MIN_INPLANE, 'block', BLOCK_UM, 'retFloorPctl', RET_FLOOR_PCTL, 'retRefPctl', RET_REF_PCTL, 'alphaRefPerVolume', ALPHA_REF_PER_VOLUME, ...
    'testMode', TEST_MODE, 'testNPieces', TEST_N_PIECES, ...
    'doField', ANALYSES.spatial_null, 'fieldSigma', FIELD_SIGMA_UM, 'fieldMinW', FIELD_MIN_W, ...
    'shiftUm', SHIFT_UM, 'nShift', N_SHIFT, 'doAlpha', ANALYSES.fiber_alpha, 'doPair', ANALYSES.epvs_vs_vessel, ...
    'pairMaxUm', PAIR_MAX_UM, 'doTiles', ANALYSES.mri_scale, 'tileUm', TILE_UM, 'tileMinWM', TILE_MIN_WM, ...
    'doQC', false, 'qcPieces', QC_PIECES, 'qcOnly', QC_ONLY, 'qcZ', QC_Z, 'qcNPerType', QC_N_PER_TYPE, 'qcMaxVox', QC_MAX_VOX, ...
    'doStack', ANALYSES.agreement_stack, 'stackFile', '', 'nMontage', STACK_N_MONTAGE, ...
    'doODF', ANALYSES.odf_stack, 'odfTileUm', ODF_TILE_UM, 'odfSlabUm', ODF_SLAB_UM, 'odfBins', ODF_BINS, 'odfBaseUm', ODF_BASE_UM, ...
    'odfPageDpi', ODF_PAGE_DPI, 'doTrees', ANALYSES.trunk_branch || ANALYSES.odf_stack, ...
    'treeSegField', TREE_SEG_FIELD, 'treeSpurUm', TREE_SPUR_UM, 'treeQcSlabUm', TREE_QC_SLAB_UM);

VOL = struct('sub', {}, 'reg', {}, 'name', {});
for s = 1:numel(SUBJECTS)
    for r = 1:numel(REGIONS)
        VOL(end+1) = struct('sub', SUBJECTS{s}, 'reg', REGIONS{r}, ...
            'name', sprintf('%s %s', SUBJECTS{s}, REG_LABEL.(REGIONS{r}))); %#ok<SAGROW>
    end
end
nV = numel(VOL);

%% 2. Compute (or load) ------------------------------------------------------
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

    % retardance floor and in-plane reference (pooled control WM outside vessels / EPVS, per region)
    retFloor = struct(); retRef = struct();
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
        retRef.(reg) = prctile(vals, RET_REF_PCTL);
        fprintf('%s retardance: floor p%g = %.4g, alpha reference p%g = %.4g\n', reg, RET_FLOOR_PCTL, ...
            retFloor.(reg), RET_REF_PCTL, retRef.(reg));
    end

    T = table(); PT = table(); TLS = table(); QC = []; SENS_T = table(); STK = cell(1, nV); ODF = cell(1, nV); TREE = cell(1, nV);
    if ANALYSES.agreement_stack && ~exist(fullfile(OUT_DIR, 'stacks'), 'dir'), mkdir(fullfile(OUT_DIR, 'stacks')); end
    for v = 1:nV
        if TEST_MODE && ~isempty(TEST_VOLUMES) && ~any(strcmpi(TEST_VOLUMES, VOL(v).name))
            fprintf('\n%s: skipped (TEST_VOLUMES)\n', VOL(v).name); continue
        end
        if QC_ONLY && ~strcmpi(VOL(v).name, QC_VOLUME), continue; end
        base = sprintf('%s_%s', VOL(v).sub, VOL(v).reg); reg = VOL(v).reg;
        fprintf('\n%s\n', VOL(v).name); tV = tic;
        S_ = load(fullfile(ISO_DIR, base, [base '_tensor_voxel.mat']), 'TV'); TV = S_.TV; clear S_
        Vv = get_vol(caa, VOL(v).sub, reg);
        pv = prm; pv.doQC = (ANALYSES.qc_sampling || ANALYSES.methods || QC_ONLY) && strcmpi(VOL(v).name, QC_VOLUME);
        if QC_ONLY
            pv.doField = false; pv.doAlpha = false; pv.doPair = false; pv.doTiles = false; pv.doStack = false;
            pv.doODF = false; pv.doTrees = false;
        end
        pv.stackFile = fullfile(OUT_DIR, 'stacks', sprintf('agreement_%s_%s_%%s.tif', VOL(v).sub, reg));
        [Sv, Pv, Xv] = sample_volume(Vv, TV, pv, retFloor.(reg), retRef.(reg));
        tag3 = @(Tb) [table(repmat(string(VOL(v).sub), height(Tb), 1), repmat(string(reg), height(Tb), 1), ...
            repmat(v, height(Tb), 1), 'VariableNames', {'subject','region','vol'}), Tb];
        T = [T; tag3(Sv)]; PT = [PT; tag3(Pv)]; %#ok<AGROW>
        if height(Xv.TL) > 0, TLS = [TLS; tag3(Xv.TL)]; end %#ok<AGROW>
        if ~isempty(Xv.QC), QC = Xv.QC; QC.vol = v; end
        STK{v} = Xv.STK; ODF{v} = Xv.ODF; TREE{v} = Xv.TREE;
        fprintf('  [%5.0f s] pieces %d (with samples %d) | samples %d | axis valid %d | dphi valid %d\n', toc(tV), ...
            height(Pv), nnz(Pv.n_samples > 0), height(Sv), nnz(Sv.valid_axis), nnz(Sv.valid_dphi));
        if ANALYSES.sensitivity && ~QC_ONLY
            for q = 1:size(SENS_RUNS, 1)
                ps = prm; ps.doField = false; ps.doAlpha = false; ps.doPair = false; ps.doTiles = false; ps.doQC = false;
                ps.doStack = false; ps.doODF = false; ps.doTrees = false;
                ps.(SENS_RUNS{q, 1}) = SENS_RUNS{q, 2};
                if strcmp(SENS_RUNS{q, 1}, 'sampleUm'), ps.minLastUm = SENS_RUNS{q, 2} / 2; end
                lab = sprintf('%s = %g', SENS_RUNS{q, 1}, SENS_RUNS{q, 2}); tq = tic;
                Sq = sample_volume(Vv, TV, ps, retFloor.(reg), retRef.(reg));
                Sq = sens_cols(Sq);
                SENS_T = [SENS_T; [table(repmat(string(lab), height(Sq), 1), repmat(v, height(Sq), 1), ...
                    'VariableNames', {'variant','vol'}), Sq]]; %#ok<AGROW>
                fprintf('  sensitivity %s: %d samples (%.0f s)\n', lab, height(Sq), toc(tq));
            end
        end
        clear Vv TV Sv Pv Xv
    end
    ANALYSES_RUN = ANALYSES;
    save(fullfile(OUT_DIR, 'samples.mat'), 'T', 'PT', 'TLS', 'QC', 'SENS_T', 'STK', 'ODF', 'TREE', 'retFloor', 'retRef', 'prm', 'VOL', ...
        'ANALYSES_RUN', '-v7.3');
    writetable(removevars(T, 'phi_field_shift'), fullfile(OUT_DIR, 'samples.csv'));
    writetable(PT, fullfile(OUT_DIR, 'pieces.csv'));
else
    R_ = load(SAMPLES_MAT);
    assert(isequal({R_.VOL.name}, {VOL.name}), 'SUBJECTS/REGIONS differ from the saved run.');
    T = R_.T; PT = R_.PT; retFloor = R_.retFloor; prm = R_.prm;
    TLS = getfield_or(R_, 'TLS', table()); QC = getfield_or(R_, 'QC', []); SENS_T = getfield_or(R_, 'SENS_T', table());
    STK = getfield_or(R_, 'STK', {}); ODF = getfield_or(R_, 'ODF', {}); TREE = getfield_or(R_, 'TREE', {});
    clear R_
    fprintf('Loaded %s\n', SAMPLES_MAT);
end

%% 3. Analyses ----------------------------------------------------------------------
G = struct('VOL', VOL, 'subj', {SUBJECTS}, 'regs', {REGIONS}, 'regLab', REG_LABEL, 'regCol', REG_COLOR, ...
    'subjMk', {SUBJ_MARKER}, 'subjLs', {SUBJ_LS}, 'clsLab', {CLS_LAB}, 'clsCol', CLS_COLOR, 'prm', prm, ...
    'outDir', OUT_DIR, 'font', FONT, 'bw', VIOLIN_BW_DEG, 'nShuffle', N_SHUFFLE, 'nBoot', N_BOOT, ...
    'nBootSmall', N_BOOT_SMALL, 'nNullBoot', N_NULL_BOOT, 'minRows', MIN_ROWS, 'minExp', MIN_EXP_COUNT, ...
    'perp', PERP_DEG, 'par', PAR_DEG, 'shade', prm.thetaShade, 'radMax', RADIAL_MAX_DEG, 'tangMin', TANG_MIN_DEG, ...
    'thEdges', acosd(1 - (0:N_THETA_BINS) / N_THETA_BINS), 'phiEdges', 0:PHI_STEP_DEG:180, ...
    'dphiEdges', 0:DPHI_STEP_DEG:90, 'qcSlabUm', QC_SLAB_UM, 'vlMin', VL_MIN_SAMPLES, ...
    'sensTheta', SENS_THETA, 'sensCoh', SENS_AXIS_COH, 'avMaxLag', AV_MAX_LAG, 'avNQuery', AV_N_QUERY, ...
    'pairMinFrac', PAIR_MIN_FRAC, 'alphaEdges', ALPHA_BIN_EDGES, 'tileMinSamples', TILE_MIN_SAMPLES, ...
    'widthMinDBIC', WIDTH_MIN_DBIC, 'trunkMinLen', TRUNK_MIN_LEN_UM, 'trunkMinDiam', TRUNK_MIN_DIAM, ...
    'tbPure', TB_PURE_FRAC, 'qcGlyphUm', QC_GLYPH_UM, 'qcTilt', QC_TILT_DEG, 'qcUpright', QC_COLOR_UPRIGHT, ...
    'qcOnly', QC_ONLY, 'epvsAlpha', EPVS_SIGMA_ALPHA, 'epvsRough', EPVS_ROUGHNESS);
G.sph = ['Spherical coordinates: \theta = angle from the through-plane axis z (0° = straight through the ' ...
    'en-face plane, 90° = in it); \phi = en-face azimuth'];
if ~isfield(prm, 'shiftUm'), G.prm.shiftUm = SHIFT_UM; G.prm.nShift = N_SHIFT; end
G.prm.tileUm = getfield_or(prm, 'tileUm', TILE_UM);
G.prm.odfPageDpi = ODF_PAGE_DPI;                    % rendering only: the current setting also applies to redraws

ran = {};
step = @(name, ok, why, fn) run_step(name, ok, why, fn);
if QC_ONLY      % only the QC example figure and the methods figure
    fn_ = fieldnames(ANALYSES); for i_ = 1:numel(fn_), ANALYSES.(fn_{i_}) = false; end
    ANALYSES.qc_sampling = true; ANALYSES.methods = true;
end
if ANALYSES.core, ran{end+1} = step('core', true, '', @() run_core(T, PT, G)); end
if ANALYSES.qc_sampling
    ran{end+1} = step('qc_sampling', ~isempty(QC), 'no QC data (QC_VOLUME not computed)', @() an_qc(T, PT, QC, G));
end
if ANALYSES.spatial_null
    ran{end+1} = step('spatial_null', has_data(T, 'phi_field0'), 'shifted field not computed', @() an_spatial_null(T, G));
end
if ANALYSES.vessel_level, ran{end+1} = step('vessel_level', true, '', @() an_vessel_level(T, G)); end
if ANALYSES.sensitivity, ran{end+1} = step('sensitivity', true, '', @() an_sensitivity(T, SENS_T, G)); end
if ANALYSES.alps_config
    ran{end+1} = step('alps_config', has_data(T, 'radS'), 'cortical normal missing', @() an_alps_config(T, G));
end
if ANALYSES.by_coherence
    ran{end+1} = step('by_coherence', true, '', @() an_strat(T, G, 'R_oa', R_EDGES, ...
        'Optic-axis coherence R around the sample', 'Fig9_by_coherence'));
end
if ANALYSES.by_depth
    ran{end+1} = step('by_depth', has_data(T, 'depth_um'), 'depth missing (no GM)', @() an_strat(T, G, 'depth_um', ...
        DEPTH_EDGES_UM, 'Depth below the gray/white boundary (\mum)', 'Fig10_by_depth'));
end
if ANALYSES.by_radius
    ran{end+1} = step('by_radius', has_data(T, 'radius_um'), 'radius missing', @() an_strat(T, G, 'radius_um', ...
        RADIUS_EDGES_UM, 'Sample radius (\mum)', 'Fig11_by_radius'));
end
if ANALYSES.along_vessel, ran{end+1} = step('along_vessel', true, '', @() an_along(T, G)); end
if ANALYSES.epvs_vs_vessel
    ran{end+1} = step('epvs_vs_vessel', has_data(T, 'pair_frac'), 'EPVS-vessel pairing not computed', ...
        @() an_epvs_vessel(T, G));
end
if ANALYSES.fiber_alpha
    ran{end+1} = step('fiber_alpha', has_data(T, 'alphaF'), 'fiber alpha not computed', @() an_alpha(T, G));
end
if ANALYSES.mri_scale
    ran{end+1} = step('mri_scale', height(TLS) > 0, '1 mm tiles not computed', @() an_mri(T, TLS, G));
end

if ANALYSES.width_classes
    ran{end+1} = step('width_classes', has_data(T, 'diam_um'), 'diameters not computed', @() an_width(T, G));
end
if ANALYSES.agreement_stack
    ran{end+1} = step('agreement_stack', iscell(STK) && any(~cellfun(@isempty, STK)), 'stacks not computed', ...
        @() an_agreement(STK, G));
end
if ANALYSES.odf_stack
    ran{end+1} = step('odf_stack', iscell(ODF) && any(~cellfun(@isempty, ODF)), 'fiber ODFs not computed', ...
        @() an_odf(T, ODF, G));
end
if ANALYSES.methods
    ran{end+1} = step('methods', true, '', @() an_methods(G));
    ran{end+1} = step('methods_tensor', true, '', @() an_methods_tensor(G));
    ran{end+1} = step('methods_epvs', true, '', @() an_methods_epvs(G));
end
if ANALYSES.trunk_branch
    ran{end+1} = step('trunk_branch', has_data(T, 'trunk_frac'), 'vessel trees not computed', @() an_trunk(T, TREE, G));
end

write_readme(G, ANALYSES, ran, TEST_MODE, TEST_N_PIECES);
fprintf('Done. Output: %s\n', OUT_DIR);

%% ========================= Local functions ==================================

% ---- run control ----

function status = run_step(name, ok, why, fn)
    if ~ok
        warning('%s skipped: %s.', name, why); status = sprintf('%s: skipped (%s)', name, why); return
    end
    fprintf('\n== %s ==\n', name); t0 = tic;
    try
        fn(); status = sprintf('%s: done (%.0f s)', name, toc(t0));
    catch ME
        warning('%s failed: %s (line %d of %s)', name, ME.message, ME.stack(1).line, ME.stack(1).name);
        status = sprintf('%s: FAILED (%s)', name, ME.message);
    end
    close all
end

function tf = has_data(T, col)
    tf = ismember(col, T.Properties.VariableNames) && any(isfinite(double(T.(col)(:))));
end

function v = getfield_or(s, f, d)
    if isstruct(s) && isfield(s, f), v = s.(f); else, v = d; end
end

function S = sens_cols(S)
    S = S(:, {'piece_id','cls','sample','theta','phi_struct','phi_oa','dphi','axis_coh','shell_cover','n_oa_vox', ...
        'valid_axis','valid_dphi','inplane_ok','block'});
end

% ---- per-volume sampling ----

function [S, P, X] = sample_volume(V, TV, prm, floorB, retRef)
    X = struct('TL', table(), 'QC', [], 'STK', [], 'ODF', [], 'TREE', []);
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
    elig = wm & ~comb & isfinite(th) & isfinite(ret) & ret >= floorB;
    alphaVol = [];
    if prm.doAlpha
        % fiber inclination from normal-incidence retardance ~ cos^2(alpha): every WM voxel outside structures
        % with finite retardance (no floor: low retardance is the inclined-fiber signal)
        if prm.alphaRefPerVolume
            rv = ret(wm & ~comb & isfinite(ret));
            if numel(rv) > 2e6, rv = rv(randperm(numel(rv), 2e6)); end
            retRef = prctile(double(rv), prm.retRefPctl); clear rv
            fprintf('  alpha reference (p%g of this volume''s WM): %.4g\n', prm.retRefPctl, retRef);
        end
        q = ret ./ single(retRef); q(q > 1) = 1; q(q < 0) = 0;          % NaN stays NaN
        alphaVol = acosd(sqrt(q)); clear q
        alphaVol(~(wm & ~comb)) = NaN;
    end
    clear ret comb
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
    if prm.doQC && ~isempty(getfield_or(prm, 'qcPieces', []))
        fp = ismember(uP, prm.qcPieces);                        % QC pieces always sampled
        if getfield_or(prm, 'qcOnly', false), selP = fp; else, selP = selP | fp; end
        miss = setdiff(prm.qcPieces(:), uP(fp));
        if ~isempty(miss), warning('QC_PIECES not found in this volume: %s', mat2str(miss')); end
    end
    pieceOfRow = zeros(nSR, 1); pieceOfRow(rowsP) = gP;
    sampOfRow = zeros(nSR, 1); intRow = false(nSR, 1); dvRow = nan(nSR, 1); sRow = nan(nSR, 1); skDiam = nan(nSR, 1);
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
            dIn = bwdist(~M); dv = double(dIn(bl));
            % skeleton: branch points (QC) and local diameter = (2 x distance to the wall - 1) voxels
            sk = bwskel(ML);
            if prm.countBranches, pBranch(i) = nnz(bwmorph3(sk, 'branchpoints')); end
            ks = find(sk); [tfk, lk] = ismember(ks, bl);
            skDiam(rr(lk(tfk))) = (2 * double(dIn(ks(tfk))) - 1) * vox;
            clear dIn sk ks M ML CC
        else
            % very large piece: straight principal axis; all voxels treated as interior (large pieces are thick)
            pStraight(i) = true; pComp(i) = NaN; pMain(i) = NaN;
            Xc = X3 - mean(X3, 1); [~, ~, Vp] = svd(Xc, 'econ');
            s = (Xc * Vp(:, 1)) * vox; s = s - min(s);
            dv = inf(numel(rr), 1);
        end
        intRow(rr) = dv >= min(prm.interiorVox, max(dv));        % piece level (whole-piece coherence)
        dvRow(rr) = dv; sRow(rr) = s;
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
    % diameter: median of the sample's skeleton diameters (no skeleton voxel: 2 x volume / length radius, below)
    sd = skDiam(r_); ks_ = isfinite(sd);
    diam = accumarray(gs(ks_), sd(ks_), [nS 1], @median, NaN); nSk = accumarray(gs(ks_), 1, [nS 1]);

    % ---- vessel trees (skeleton graph): candidate trunk per tree, branch generation, mapped to the samples ----
    trC = nan(nS, 7);       % tree_id, trunk_frac, branch_gen, tree_len_um, tree_trunk_len_um, tree_trunk_diam_um, tree_map_um
    if getfield_or(prm, 'doTrees', false) && nS > 0
        fld = prm.treeSegField;
        if ~isempty(fld) && isfield(V, fld), vm = logical(V.(fld)(r1, r2, r3)) & tis; src = fld;
        else, vm = false(sz); src = 'vessel pieces only'; end
        vm(li(SR.cls == 1)) = true;
        rv = find(SR.cls == 1 & sampOfRow > 0);
        [Qt, TRt, QTt] = vessel_trees(vm, sc(rv, :), prm); clear vm
        if ~isempty(TRt)
            gV = sampOfRow(rv); ok = Qt.tree > 0; gV = gV(ok);
            nTv = accumarray(gV, 1, [nS 1]);
            trC(:, 2) = accumarray(gV, double(Qt.trunk(ok)), [nS 1]) ./ nTv;
            trC(:, 3) = accumarray(gV, Qt.gen(ok), [nS 1], @median, NaN);
            trC(:, 7) = accumarray(gV, Qt.dist(ok), [nS 1], @median, NaN);
            tid = accumarray(gV, Qt.tree(ok), [nS 1], @mode, 0); h = tid > 0;
            trC(h, 1) = tid(h);
            trC(h, 4:6) = [TRt.len_um(tid(h)), TRt.trunk_len_um(tid(h)), TRt.trunk_diam_um(tid(h))];
            trC(nTv == 0, 2) = NaN;
            QTt.off = off; QTt.src = src;
            X.TREE = struct('trees', TRt, 'qc', QTt);
        end
        clear Qt rv gV ok nTv tid h
    end

    % ---- QC: example pieces and one en-face slice (before the class / tissue volumes are cleared) ----
    if prm.doQC && nS > 0
        X.QC = qc_collect(SR, sc, sz, off, sampOfRow, sRow, members, selP, pNs, pCoh, pBranch, pCls, uP, ...
            clsVol, tis, wm, prm);
    end
    qcF = qc_forced();          % QC pieces: every voxel with its axis; shell voxels added in the shell loop
    if prm.doQC && nS > 0 && ~isempty(getfield_or(prm, 'qcPieces', []))
        qcF = qc_forced(SR, members, uP, sampOfRow, prm.qcPieces);
    end

    % ---- optic-axis ODF per tile x slab (fibers; vessel ODFs are built from the samples later) ----
    if prm.doODF
        X.ODF = odf_fibers(elig, th, tis, wm, clsVol, off, sz, szFull, prm);
    end
    if prm.doStack, X.STK = struct('vessel', [], 'epvs', []); end

    % ---- per-sample optic axis (shell around the sample's own class), fiber alpha, EPVS pairing ----
    Cs = zeros(nS, 1); Ss = Cs; Ns = Cs; Nsh = Cs; Aa = Cs; Na = Cs;
    pairRow = zeros(nS, 1); pairFrac = nan(nS, 1); pairDist = nan(nS, 1);
    dMax = prm.shellMaxUm / prm.vox;
    for c = 1:2
        Mc = clsVol == c; if ~any(Mc(:)), continue; end
        [D, I] = bwdist(Mc); clear Mc
        if c == 2 && prm.doPair && nS > 0
            % each vessel voxel -> its nearest EPVS voxel: distance and that voxel's EPVS sample
            rV = find(SR.cls == 1 & sampOfRow > 0);
            if ~isempty(rV)
                dV = double(D(li(rV))) * prm.vox; eS = sampOfRow(rowS(I(li(rV)))); gV = sampOfRow(rV);
                nVv = accumarray(gV, 1, [nS 1]);
                pairFrac = accumarray(gV, double(dV <= prm.pairMaxUm), [nS 1]) ./ max(nVv, 1);
                pairDist = accumarray(gV, dV, [nS 1], @median, NaN);
                okp = dV <= prm.pairMaxUm & eS > 0;
                if any(okp), pairRow = accumarray(gV(okp), eS(okp), [nS 1], @mode, 0); end
                pairFrac(nVv == 0) = NaN;
                clear dV eS gV okp
            end
        end
        L = find(D > 0 & D <= dMax); clear D
        sh = sampOfRow(rowS(I(L))); clear I
        k = sh > 0; L = L(k); sh = sh(k);
        Nsh = Nsh + accumarray(sh, 1, [nS 1]);
        e = elig(L); se = sh(e); t2 = 2 * deg2rad(double(th(L(e))));
        Cs = Cs + accumarray(se, cos(t2), [nS 1]); Ss = Ss + accumarray(se, sin(t2), [nS 1]);
        Ns = Ns + accumarray(se, 1, [nS 1]);
        for q = find([qcF.cls] == c)          % QC pieces: the shell voxels their samples used, with the optic axis
            mq = e & ismember(sh, qcF(q).samples); [qa1, qa2, qa3] = ind2sub(sz, L(mq));
            qcF(q).shell = [qa1 + off(1), qa2 + off(2), qa3 + off(3), double(th(L(mq))), sh(mq)];
        end
        if prm.doStack
            % per-voxel agreement in this class's shells: cos(2 x (optic axis - sample axis)), +1 parallel, -1 perp.
            cv = nan(numel(L), 1); okv = e & isfinite(phiS(sh));
            cv(okv) = cosd(2 * (double(th(L(okv))) - phiS(sh(okv))));
            cn = {'vessel', 'epvs'};
            X.STK.(cn{c}) = write_agreement_stack(sprintf(prm.stackFile, cn{c}), L, cv, theta(sh) < prm.thetaShade, ...
                sz, off, tis, wm, clsVol, c, prm);
            clear cv okv
        end
        if prm.doAlpha
            al = double(alphaVol(L)); ka = isfinite(al);
            Aa = Aa + accumarray(sh(ka), al(ka), [nS 1]); Na = Na + accumarray(sh(ka), 1, [nS 1]);
        end
        clear L sh e se t2 al ka
    end
    if ~isempty(qcF) && ~isempty(X.QC), X.QC.forced = qcF; end
    clear clsVol rowS alphaVol
    phiOA = mod(0.5 * atan2d(Ss, Cs), 180); phiOA(Ns == 0) = NaN;
    Roa = hypot(Cs, Ss) ./ max(Ns, 1); Roa(Ns == 0) = NaN;
    cover = Ns ./ max(Nsh, 1);
    dphi = axial_diff_deg(phiOA, phiS);
    alphaF = Aa ./ max(Na, 1); alphaF(Na < prm.minOAVox) = NaN;

    cc = min(max(round(cen - off), 1), sz); okc = nVox > 0;

    % ---- 1 mm tiles: fiber direction per tile (full-volume grid) ----
    Tv = max(1, round(prm.tileUm / prm.vox)); nTl = ceil(szFull / Tv);
    cb_ = min(max(round(cen), 1), szFull);
    tile = sub2ind(nTl, ceil(cb_(:, 1) / Tv), ceil(cb_(:, 2) / Tv), ceil(cb_(:, 3) / Tv));
    Bv = max(1, round(prm.block / prm.vox)); nBk = ceil(szFull / Bv);
    block = sub2ind(nBk, ceil(cb_(:, 1) / Bv), ceil(cb_(:, 2) / Bv), ceil(cb_(:, 3) / Bv));
    if prm.doTiles
        X.TL = tile_fibers(elig, wm, th, off, sz, szFull, Tv, nTl, nBk, Bv, prm);
    end

    % ---- spatial null: smoothed optic-axis field at the centroid and rigidly shifted ----
    nSh = numel(prm.shiftUm) * prm.nShift;
    field0 = nan(nS, 1); fieldShift = nan(nS, nSh);
    if prm.doField && any(okc)
        sg = prm.fieldSigma / prm.vox;
        tmp = zeros(sz, 'single'); tmp(elig) = cosd(2 * th(elig)); Fc = imgaussfilt3(tmp, sg);
        tmp(:) = 0;                tmp(elig) = sind(2 * th(elig)); Fs = imgaussfilt3(tmp, sg); clear tmp
        Fw = imgaussfilt3(single(elig), sg);
        c0 = cc(okc, :);
        field0(okc) = field_angle(Fc, Fs, Fw, wm, c0(:, 1), c0(:, 2), c0(:, 3), prm.fieldMinW, false);
        for j = 1:numel(prm.shiftUm)
            for k = 1:prm.nShift
                ang = 2 * pi * rand;
                o1 = round(prm.shiftUm(j) / prm.vox * cos(ang)); o2 = round(prm.shiftUm(j) / prm.vox * sin(ang));
                fieldShift(okc, (j - 1) * prm.nShift + k) = field_angle(Fc, Fs, Fw, wm, c0(:, 1) + o1, ...
                    c0(:, 2) + o2, c0(:, 3), prm.fieldMinW, true);
            end
        end
        clear Fc Fs Fw
    end
    clear elig th

    % ---- cortical frame at the sample centroid ----
    phiN = nan(nS, 1); nIn = nan(nS, 1); depth = nan(nS, 1); radS = nan(nS, 1);
    gm = tis & ~wm; clear tis wm
    if any(gm(:)) && any(okc)
        Dg = single(bwdist(gm)) * prm.vox; clear gm
        Dgs = imgaussfilt3(Dg, prm.normalSigma / prm.vox);
        g = grad_at(Dgs, cc(okc, 1), cc(okc, 2), cc(okc, 3)); clear Dgs
        n = g ./ vecnorm(g, 2, 2);
        nIn(okc) = hypot(n(:, 1), n(:, 2));
        phiN(okc) = rad2deg(display_to_conv(atan2(-n(:, 1), n(:, 2)), prm.zeroAxis, prm.ccw));
        radS(okc) = acosd(min(1, abs(sum(e1(okc, :) .* n, 2))));
        depth(okc) = double(Dg(sub2ind(sz, cc(okc, 1), cc(okc, 2), cc(okc, 3)))); clear Dg
    else
        warning('No gray matter in the tissue mask: phi_norm, radS, fibN and depth are NaN.');
    end
    radS(bad) = NaN;
    phiNorm = axial_diff_deg(phiS, phiN); phiNorm(~(nIn >= prm.normalMinIn)) = NaN;
    fibN = axial_diff_deg(phiOA, phiN); fibN(~(nIn >= prm.normalMinIn)) = NaN;

    ip = Pm(:, 7); sLen = Pm(:, 5) - Pm(:, 4);
    radius = sqrt(nVox * prm.vox^3 ./ (pi * max(sLen, prm.vox)));
    noSk = ~isfinite(diam); diam(noSk) = 2 * radius(noSk);
    S = table(Pm(:, 1), cls, Pm(:, 2), Pm(:, 3), pLen(ip), pCoh(ip), Pm(:, 4), Pm(:, 5), Pm(:, 6), (1:nS)', ...
        cen(:, 1), cen(:, 2), cen(:, 3), block, tile, depth, nVox, radius, nAx, coh, e1(:, 1), e1(:, 2), e1(:, 3), ...
        theta, 90 - theta, phiS, Ns, Nsh, cover, phiOA, Roa, dphi, phiN, nIn, phiNorm, radS, fibN, ...
        field0, fieldShift, Na, alphaF, pairRow, pairFrac, pairDist, diam, nSk, ...
        'VariableNames', {'piece_id','cls','sample','n_samples_piece','piece_len_um','piece_axis_coh', ...
        's_lo_um','s_hi_um','n_components','row_in_vol','cen_dim1','cen_dim2','cen_dim3','block','tile','depth_um', ...
        'n_vox','radius_um','n_axis_vox','axis_coh','ax1','ax2','ax3','theta','inclination','phi_struct', ...
        'n_oa_vox','n_shell_vox','shell_cover','phi_oa','R_oa','dphi','phi_normal','normal_inplane','phi_norm', ...
        'radS','fibN','phi_field0','phi_field_shift','n_alpha_vox','alphaF','pair_row','pair_frac','pair_dist_um', ...
        'diam_um','n_skel_vox'});
    S.tree_id = trC(:, 1); S.trunk_frac = trC(:, 2); S.branch_gen = trC(:, 3); S.tree_len_um = trC(:, 4);
    S.tree_trunk_len_um = trC(:, 5); S.tree_trunk_diam_um = trC(:, 6); S.tree_map_um = trC(:, 7);
    S.valid_axis = S.n_axis_vox >= prm.minAxisVox & S.axis_coh >= prm.minAxisCoh & isfinite(S.theta);
    S.valid_oa   = S.n_oa_vox >= prm.minOAVox & S.shell_cover >= prm.minCover & isfinite(S.phi_oa);
    S.valid_dphi = S.valid_axis & S.valid_oa & isfinite(S.dphi);
    S.inplane_ok = S.theta >= prm.thetaShade;
    % fiber alpha vs structure inclination; 3-D angle bounds (fiber tilt sign unknown)
    S.alphaS = S.inclination; S.dalpha = abs(S.alphaS - S.alphaF);
    [S.gamma_min, S.gamma_max] = gamma_bounds(S.dphi, S.alphaS, S.alphaF);
    S.valid_alpha = S.valid_axis & isfinite(S.dalpha);

    P = table(uP, pCls, pNvox, pLen, pCoh, pComp, pMain, pBranch, pStraight, pNs, ...
        'VariableNames', {'piece_id','cls','n_vox','length_um','axis_coh','n_components','frac_main_component', ...
        'n_branchpoints','path_straight','n_samples'});
    P = P(selP, :);                         % test mode: the sampled subset only
end

function Q = qc_collect(SR, sc, sz, off, sampOfRow, sRow, members, selP, pNs, pCoh, pBranch, pCls, uP, ...
        clsVol, tis, wm, prm)
    % example pieces (straight = highest coherence, curved = lowest, branched = most samples among pieces with
    % skeleton branch points), each with >= 3 samples, and one en-face slice
    Q = struct('examples', struct('piece_id', {}, 'cls', {}, 'type', {}, 'sub', {}, 'sample_row', {}, 's_um', {}, ...
        'coh', {}, 'n_branch', {}), 'base', [], 'z', NaN, 'off', off);
    cand0 = find(selP & pNs >= 3);
    TY = {'straight', 'curved', 'branched'};
    for c = 1:2
        cand = cand0(pCls(cand0) == c);
        for t = 1:3
            switch t
                case 1, [~, o] = sort(pCoh(cand), 'descend'); pick = cand(o);
                case 2, [~, o] = sort(pCoh(cand), 'ascend');  pick = cand(o);
                case 3, cb = cand(pBranch(cand) > 0); [~, o] = sort(pNs(cb), 'descend'); pick = cb(o);
            end
            pick = pick(isfinite(pCoh(pick)) | t == 3);
            pick = pick(1:min(prm.qcNPerType, numel(pick)));
            for i = pick(:)'
                rr = members{i}; rr = rr(sampOfRow(rr) > 0);
                if numel(rr) > prm.qcMaxVox, rr = rr(sort(randperm(numel(rr), prm.qcMaxVox))); end
                Q.examples(end+1) = struct('piece_id', uP(i), 'cls', c, 'type', TY{t}, 'sub', SR.sub(rr, :), ...
                    'sample_row', sampOfRow(rr), 's_um', sRow(rr), 'coh', pCoh(i), 'n_branch', pBranch(i));
            end
        end
    end
    % slice: the one with the most sampled structure voxels, unless QC_Z is set
    if isfinite(prm.qcZ)
        zq = min(max(round(prm.qcZ) - off(3), 1), sz(3));
    else
        zc_ = accumarray(sc(sampOfRow > 0, 3), 1, [sz(3) 1]); [~, zq] = max(zc_);
    end
    base = ones(sz(1:2)); t0 = tis(:, :, zq); w0 = wm(:, :, zq);
    base(t0 & ~w0) = 2; base(w0) = 3; cz = clsVol(:, :, zq); base(cz == 1) = 4; base(cz == 2) = 5;
    Q.base = base; Q.z = zq + off(3);
end

function TL = tile_fibers(elig, wm, th, off, sz, szFull, Tv, nTl, nBk, Bv, prm)
    % optic-axis circular mean, coherence and WM fraction per 1 mm tile (full-volume grid)
    nT = prod(nTl); cF = zeros(nT, 1); sF = cF; nF = cF; nW = cF;
    for z = 1:sz(3)
        kz = ceil((z + off(3)) / Tv);
        e = find(elig(:, :, z));
        if ~isempty(e)
            [i1, i2] = ind2sub(sz(1:2), e);
            t = sub2ind(nTl, ceil((i1 + off(1)) / Tv), ceil((i2 + off(2)) / Tv), kz * ones(numel(e), 1));
            a = th(:, :, z); t2 = 2 * deg2rad(double(a(e)));
            cF = cF + accumarray(t, cos(t2), [nT 1]); sF = sF + accumarray(t, sin(t2), [nT 1]);
            nF = nF + accumarray(t, 1, [nT 1]);
        end
        w = find(wm(:, :, z));
        if ~isempty(w)
            [i1, i2] = ind2sub(sz(1:2), w);
            t = sub2ind(nTl, ceil((i1 + off(1)) / Tv), ceil((i2 + off(2)) / Tv), kz * ones(numel(w), 1));
            nW = nW + accumarray(t, 1, [nT 1]);
        end
    end
    keep = find(nW >= prm.tileMinWM * Tv^3 & nF > 0);
    [ti, tj, tk] = ind2sub(nTl, keep);
    ctr = min(max(round(([ti tj tk] - 0.5) * Tv), 1), szFull);
    TL = table(keep, ti, tj, tk, sub2ind(nBk, ceil(ctr(:, 1) / Bv), ceil(ctr(:, 2) / Bv), ceil(ctr(:, 3) / Bv)), ...
        nW(keep) / Tv^3, nF(keep), mod(0.5 * atan2d(sF(keep), cF(keep)), 180), hypot(cF(keep), sF(keep)) ./ nF(keep), ...
        'VariableNames', {'tile','ti','tj','tk','block','wm_fraction','n_fiber_vox','thetaF_tile','R_tile'});
end

function [gmin, gmax] = gamma_bounds(dphi, aS, aF)
    % 3-D angle (deg, axial, [0, 90]) between a structure axis (inclination aS) and a fiber axis (inclination
    % aF, tilt sign unknown) whose en-face projections differ by dphi:
    %   |cos gamma| = c + s or |c - s|,  c = cos aS cos aF cos dphi,  s = sin aS sin aF
    c = cosd(aS) .* cosd(aF) .* cosd(dphi); s = sind(aS) .* sind(aF);
    hi = c + s; hi(hi > 1) = 1; lo = abs(c - s); lo(lo > 1) = 1;     % NaN stays NaN
    gmin = acosd(hi); gmax = acosd(lo);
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

function SR = sr_subset(SR, m)
    f = fieldnames(SR);
    for k = 1:numel(f), SR.(f{k}) = SR.(f{k})(m, :); end
end

function SR = struct_rows(TV)
    F = {'vessel','epvs'};
    SR = struct('sub', zeros(0, 3), 'cls', zeros(0, 1), 'axP', zeros(0, 3), 'cohP', zeros(0, 1), ...
        'axV', zeros(0, 3), 'cohV', zeros(0, 1), 'piece', zeros(0, 1), 'valid', false(0, 1));
    for c = 1:2
        if ~isfield(TV, F{c}), continue; end
        E = TV.(F{c}); n = numel(E.idx);
        SR.sub = [SR.sub; double(E.sub)]; SR.cls = [SR.cls; c * ones(n, 1)];
        SR.axP = [SR.axP; double(E.axis_piece)]; SR.cohP = [SR.cohP; double(E.tube_coh_piece)];
        SR.axV = [SR.axV; double(E.axis)];       SR.cohV = [SR.cohV; double(E.tube_coh)];
        SR.piece = [SR.piece; double(E.piece_id)];
        if isfield(E, 'valid'), vl = logical(E.valid(:)); else, vl = double(E.tube_coh(:)) >= 0.5; end
        SR.valid = [SR.valid; vl];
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

% ---- core: violins, heatmaps, summary ----

function run_core(T, PT, G)
    VOL = G.VOL; nV = numel(VOL); shade = G.shade; CLS_LAB = G.clsLab;
    vopt = struct('VOL', VOL, 'clsCol', G.clsCol, 'clsLab', {CLS_LAB}, 'bw', G.bw, 'nShuffle', G.nShuffle, ...
        'font', G.font, 'sph', G.sph, 'outDir', G.outDir);
    VEDGE90 = 0:0.25:90; VEDGE180 = 0:0.5:180;

    o = vopt; o.var = 'theta'; o.base = T.valid_axis; o.keep = o.base; o.edges = VEDGE90; o.mode = 'reflect';
    o.ref = 'sin'; o.ylab = '\theta (deg)'; o.ylim = [0 97]; o.ytick = 0:15:90; o.shade = shade;
    o.title = sprintf('\\theta per sample (dashed: random 3-D orientation, p(\\theta) = sin\\theta; shaded: \\theta < %g°)', shade);
    o.file = 'Fig1_theta_violins';
    V1 = violin_figure(T, o);

    o = vopt; o.var = 'phi_struct'; o.base = T.valid_axis; o.keep = o.base & T.inplane_ok; o.edges = VEDGE180;
    o.mode = 'wrap'; o.ref = 'uniform'; o.ylab = '\phi_{struct}, en-face azimuth (deg, image frame)'; o.ylim = [0 190];
    o.ytick = 0:30:180; o.shade = [];
    o.title = sprintf('\\phi_{struct} per sample, \\theta \\geq %g° (dashed: uniform)', shade);
    o.file = 'Fig2_phi_struct_violins';
    V2 = violin_figure(T, o);
    o.keep = o.base; o.title = '\phi_{struct} per sample, all \theta (supplementary)'; o.file = 'FigS2_phi_struct_violins_all';
    V2s = violin_figure(T, o);

    o = vopt; o.var = 'dphi'; o.base = T.valid_dphi; o.keep = o.base & T.inplane_ok; o.edges = VEDGE90;
    o.mode = 'reflect'; o.ref = 'null'; o.ylab = '\Delta\phi = \phi_{struct} vs optic axis (deg)'; o.ylim = [0 97];
    o.ytick = 0:15:90; o.shade = [];
    o.title = sprintf('\\Delta\\phi per sample, \\theta \\geq %g° (dashed: optic axis shuffled across samples)', shade);
    o.file = 'Fig3_dphi_violins';
    % frontal vs occipital: three mixed-effects models (per subject, pooled), annotated on the figure
    LM = region_lme(T, G);
    writetable(LM, fullfile(G.outDir, 'lme_region_dphi.csv')); disp(LM(:, {'response','model','group','class', ...
        'n_samples','n_vessels','n_blocks','est','lo','hi','df','p'}));
    o.pool = true; o.annot = LM(LM.model ~= "pooled_interaction", :); o.perp = G.perp;
    o.ylim = [0 137]; o.labelY = 93.5; o.annotY = [99 118]; o.annotStep = 6;
    o.annotNote = sprintf(['Brackets (occipital vs frontal, [95%% CI]; per class, bottom to top): \\Delta\\phi difference ' ...
        '(LMM); cos 2\\Delta\\phi difference (LMM; +1 parallel, -1 perpendicular); odds ratio of \\Delta\\phi > %g° ' ...
        '(binomial GLMM).'], G.perp);
    o.annotNote2 = ['Random intercepts: vessel and 1.2 mm block (+ subject when pooled); df: Satterthwaite (LMM), ' ...
        'residual (GLMM)'];
    V3 = violin_figure(T, o);
    o.pool = true; o.annot = []; o.ylim = [0 97]; o.labelY = []; o = rmfield(o, {'annotNote', 'annotNote2'});
    o.keep = o.base; o.title = '\Delta\phi per sample, all \theta (supplementary)'; o.file = 'FigS3_dphi_violins_all';
    V3s = violin_figure(T, o);
    writetable([V1; V2; V2s; V3; V3s], fullfile(G.outDir, 'violins.csv'));

    HM = table();
    for c = 1:2, HM = [HM; heat_type1(T, c, G); heat_type2(T, c, G)]; end %#ok<AGROW>
    writetable(HM, fullfile(G.outDir, 'heatmaps.csv'));

    % summary per volume x class with block-bootstrap CIs
    M_SUM = {'median_theta','frac_theta_lt30','frac_theta_gt60','median_phi_norm','frac_phi_norm_gt60', ...
             'median_dphi','frac_dphi_gt_perp'};
    REF = [60; 1 - cosd(30); cosd(60); 45; 1/3; 45; (90 - G.perp) / 90];     % random 3-D orientation
    fSum = @(X) sum_metrics(X, G.perp, G.minRows);
    cols = {'theta','phi_norm','dphi','phi_struct','phi_oa','valid_axis','valid_dphi','inplane_ok','block'};
    SUM = table(); REPS = cell(nV, 2);
    for v = 1:nV
        for c = 1:2
            X = T(T.vol == v & T.cls == c, cols);
            [pt, lo, hi, REPS{v, c}] = boot_metrics(X, fSum, G.nBoot);
            d = X.valid_dphi & X.inplane_ok; nl = nan(2, 1);
            if nnz(d) >= G.minRows
                ps = X.phi_struct(d); po = X.phi_oa(d); n = numel(ps); a = zeros(G.nShuffle, 2);
                for k = 1:G.nShuffle
                    dn = axial_diff_deg(po(randperm(n)), ps); a(k, :) = [median(dn), mean(dn > G.perp)];
                end
                nl = mean(a, 1)';
            end
            SUM = [SUM; table(repmat(string(VOL(v).sub), 7, 1), repmat(string(VOL(v).reg), 7, 1), ...
                repmat(string(CLS_LAB{c}), 7, 1), string(M_SUM(:)), pt, lo, hi, REF, [nan(5, 1); nl], ...
                'VariableNames', {'subject','region','class','metric','pt','lo','hi','random_orientation','shuffled_null'})]; %#ok<AGROW>
        end
    end
    writetable(SUM, fullfile(G.outDir, 'summary.csv'));
    CON = region_contrast(SUM, REPS, G, M_SUM);
    writetable(CON, fullfile(G.outDir, 'region_contrast.csv'));

    % exclusions per volume and class (sequential: axis count, axis coherence, optic-axis count, coverage)
    EXC = table(); prm = G.prm;
    for v = 1:nV
        for c = 1:2
            P = PT(PT.vol == v & PT.cls == c, :); X = T(T.vol == v & T.cls == c, :);
            aN = X.n_axis_vox >= prm.minAxisVox; aC = aN & X.axis_coh >= prm.minAxisCoh;
            oN = aC & X.n_oa_vox >= prm.minOAVox; oC = oN & X.shell_cover >= prm.minCover;
            EXC = [EXC; table(string(VOL(v).sub), string(VOL(v).reg), string(CLS_LAB{c}), height(P), ...
                nnz(P.n_samples == 0), nnz(P.path_straight), nnz(P.n_branchpoints > 0), nnz(P.n_components > 1), ...
                height(X), nnz(~aN), nnz(aN & ~aC), nnz(aC & ~oN), nnz(oN & ~oC), nnz(oC), ...
                nnz(X.valid_axis & ~X.inplane_ok), nnz(X.n_components > 1), ...
                median(X.axis_coh, 'omitnan'), median(X.shell_cover(aC), 'omitnan'), ...
                'VariableNames', {'subject','region','class','n_pieces','pieces_too_short','pieces_straight_fallback', ...
                'pieces_branched','pieces_disconnected','n_samples','excl_axis_vox','excl_axis_coh','excl_oa_vox', ...
                'excl_shell_cover','valid_dphi','axis_valid_theta_lt_shade','samples_multi_component', ...
                'median_axis_coh','median_shell_cover'})]; %#ok<AGROW>
        end
    end
    writetable(EXC, fullfile(G.outDir, 'exclusions.csv'));
    disp(EXC); disp(SUM);
end

function CON = region_contrast(SUM, REPS, G, M)
    % frontal - occipital within subject (volumes resampled independently); replicated = both subjects agree
    CON = table(); VOL = G.VOL; nm = numel(M);
    for s = 1:numel(G.subj)
        vf = find(strcmp({VOL.sub}, G.subj{s}) & strcmp({VOL.reg}, 'front'));
        vo = find(strcmp({VOL.sub}, G.subj{s}) & strcmp({VOL.reg}, 'occip'));
        if isempty(vf) || isempty(vo), continue; end
        for c = 1:2
            pf = SUM.pt(SUM.subject == G.subj{s} & SUM.region == "front" & SUM.class == G.clsLab{c});
            po = SUM.pt(SUM.subject == G.subj{s} & SUM.region == "occip" & SUM.class == G.clsLab{c});
            if numel(pf) ~= nm || numel(po) ~= nm || isempty(REPS{vf, c}) || isempty(REPS{vo, c}), continue; end
            dd = REPS{vf, c} - REPS{vo, c};
            CON = [CON; table(repmat(string(G.subj{s}), nm, 1), repmat(string(G.clsLab{c}), nm, 1), string(M(:)), ...
                pf, po, pf - po, prctile(dd, 2.5, 2), prctile(dd, 97.5, 2), ...
                'VariableNames', {'subject','class','metric','front','occip','diff','diff_lo','diff_hi'})]; %#ok<AGROW>
        end
    end
    if height(CON) > 0
        [g, ~] = findgroups(CON(:, {'class','metric'}));
        rep = splitapply(@(lo, hi) numel(lo) > 1 && (all(lo > 0) || all(hi < 0)), CON.diff_lo, CON.diff_hi, g);
        CON.replicated = rep(g);
    end
end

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
    % point estimate and 95% CI with BLOCK_UM blocks resampled (X.block)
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
    % one axes: volumes (subject x region) on x, vessel (left) and EPVS (right) side by side, never pooled across
    % class. Options: o.pool = true adds a 'both subjects' group per region (the two subjects weighted equally);
    % o.annot = table of region-model results (group, class, est, lo, hi, p) drawn as frontal-occipital brackets
    % at heights o.annotY (vessel, EPVS); o.labelY = height of the sample counts.
    VOL = o.VOL; subj = unique({VOL.sub}, 'stable'); nSub = numel(subj); REGK = {'front', 'occip'};
    pool = isfield(o, 'pool') && o.pool; nG = nSub + pool;
    xr = @(s, r) (s - 1) * 2.6 + r; DX = [-0.21 0.21]; HW = 0.19;
    ctr = (o.edges(1:end-1) + o.edges(2:end)) / 2;
    D = {}; Wt = {}; R = {}; xs = []; cols = []; nEx = []; nAll = []; gLab = {}; rLab = {}; cLab = {};
    for s = 1:nG
        for r = 1:2
            if s <= nSub, vv = find(strcmp({VOL.sub}, subj{s}) & strcmp({VOL.reg}, REGK{r}));
            else, vv = find(strcmp({VOL.reg}, REGK{r})); end
            if isempty(vv), continue; end
            for c = 1:2
                Dv = {}; Nv = {}; n0 = 0; nx = 0;
                for v = vv(:)'
                    m0 = T.vol == v & T.cls == c & o.base; m = find(m0 & o.keep);
                    n0 = n0 + nnz(m0); nx = nx + nnz(m0) - numel(m);
                    dv = T.(o.var)(m); ok = isfinite(dv); if ~any(ok), continue; end
                    Dv{end+1} = dv(ok); %#ok<AGROW>
                    if strcmp(o.ref, 'null')
                        ps = T.phi_struct(m(ok)); po = T.phi_oa(m(ok)); n = numel(ps); dn = zeros(n, o.nShuffle);
                        for k = 1:o.nShuffle, dn(:, k) = axial_diff_deg(po(randperm(n)), ps); end
                        Nv{end+1} = dn(:); %#ok<AGROW>
                    end
                end
                % each volume (subject) gets equal total weight
                d = vertcat(Dv{:}); w = cell2mat(cellfun(@(x) ones(numel(x), 1) / numel(x) / numel(Dv), Dv(:), ...
                    'UniformOutput', false));
                switch o.ref
                    case 'sin',     ref = sind(ctr) * pi / 180;
                    case 'uniform', ref = ones(size(ctr)) / (o.edges(end) - o.edges(1));
                    case 'null'
                        ref = [];
                        if ~isempty(Nv)
                            wn = cell2mat(cellfun(@(x) ones(numel(x), 1) / numel(x) / numel(Nv), Nv(:), 'UniformOutput', false));
                            [~, ref] = kde1(vertcat(Nv{:}), o.edges, o.bw, o.mode, wn);
                        end
                    otherwise, ref = [];
                end
                D{end+1} = d; Wt{end+1} = w; R{end+1} = ref; xs(end+1) = xr(s, r) + DX(c); %#ok<AGROW>
                cols(end+1, :) = o.clsCol(c, :); nEx(end+1) = nx; nAll(end+1) = n0; %#ok<AGROW>
                if s <= nSub, gLab{end+1} = subj{s}; else, gLab{end+1} = 'both'; end %#ok<AGROW>
                rLab{end+1} = REGK{r}; cLab{end+1} = o.clsLab{c}; %#ok<AGROW>
            end
        end
    end
    xEnd = xr(nG, 2) + 0.7;
    f = figure('Color', 'w', 'Position', [60 60 1150 + 300 * pool 520 + 200 * (isfield(o, 'annot') && ~isempty(o.annot))]);
    ax = axes(f); hold(ax, 'on'); box(ax, 'off');
    if ~isempty(o.shade)
        patch(ax, [0.3 xEnd xEnd 0.3], [0 0 o.shade o.shade], [0.85 0.85 0.85], 'FaceAlpha', 0.5, 'EdgeColor', 'none');
    end
    if pool, xline(ax, xr(nSub, 2) + 0.8, ':', 'Color', [0.6 0.6 0.6]); end
    if isfield(o, 'labelY') && ~isempty(o.labelY), yTop = o.labelY; else, yTop = o.ylim(2) - 0.035 * diff(o.ylim); end
    sfx = cell(1, numel(xs));
    for i = 1:numel(xs), if nEx(i) > 0, sfx{i} = sprintf(' (-%s)', compact_n(nEx(i))); else, sfx{i} = ''; end, end
    st = violin_panel(ax, D, R, xs, cols, o.edges, o.bw, o.mode, HW, yTop, sfx, Wt);
    if isfield(o, 'annot') && ~isempty(o.annot), draw_region_brackets(ax, o, subj, pool, xr, DX); end
    xt = []; xl = {};
    for s = 1:nG
        for r = 1:2
            if s <= nSub, g = subj{s}; else, g = 'Both subjects'; end
            xt(end+1) = xr(s, r); xl{end+1} = sprintf('%s\\newline%s', g, regname(REGK{r})); %#ok<AGROW>
        end
    end
    set(ax, 'XTick', xt, 'XTickLabel', xl, 'YTick', o.ytick); ylim(ax, o.ylim); xlim(ax, [0.3 xEnd]);
    ylabel(ax, o.ylab);
    hl = gobjects(3, 1);
    hl(1) = patch(ax, nan, nan, o.clsCol(1, :), 'FaceAlpha', 0.55); hl(2) = patch(ax, nan, nan, o.clsCol(2, :), 'FaceAlpha', 0.55);
    hl(3) = plot(ax, nan, nan, '--', 'Color', [0.35 0.35 0.35]);
    legend(ax, hl, {o.clsLab{1}, o.clsLab{2}, 'Reference'}, 'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off');
    if isfield(o, 'unit'), un = o.unit; else, un = 'samples'; end
    sph = strsplit(o.sph, '; ');
    ttl = {o.title, sprintf('{\\fontsize{%d}%s;}', o.font - 2, sph{1}), sprintf('{\\fontsize{%d}%s. Numbers: %s (in brackets: excluded by \\theta)}', ...
        o.font - 2, strjoin(sph(2:end), '; '), un)};
    if pool, ttl{end+1} = sprintf('{\\fontsize{%d}Both subjects: the two subjects weighted equally}', o.font - 2); end
    if isfield(o, 'annotNote'), ttl{end+1} = sprintf('{\\fontsize{%d}%s}', o.font - 2, o.annotNote); end
    if isfield(o, 'annotNote2'), ttl{end+1} = sprintf('{\\fontsize{%d}%s}', o.font - 2, o.annotNote2); end
    title(ax, ttl);
    save_fig(f, o.outDir, o.file);
    F = table(repmat(string(o.file), numel(xs), 1), string(gLab(:)), string(rLab(:)), string(cLab(:)), ...
        repmat(string(o.var), numel(xs), 1), st(:, 1), nEx(:), st(:, 2), st(:, 3), st(:, 4), ...
        'VariableNames', {'figure','subject','region','class','variable','n','n_excluded','q25','median','q75'});
end

function draw_region_brackets(ax, o, subj, pool, xr, DX)
    % per group and class, one bracket per model (stacked: dphi LMM, cos 2dphi LMM, dphi > perp GLMM), each from
    % frontal to occipital, labelled occipital - frontal (odds ratio for the GLMM) [95% CI], p.
    % Heights: o.annotY(c) = lowest bracket of class c, o.annotStep between models.
    A = o.annot; groups = subj; if pool, groups{end+1} = 'both'; end
    resp = {'dphi', 'cos2dphi', 'perp'};
    for s = 1:numel(groups)
        for c = 1:2
            x1 = xr(s, 1) + DX(c); x2 = xr(s, 2) + DX(c); col = 0.75 * o.clsCol(c, :);
            for j = 1:numel(resp)
                k = find(A.group == groups{s} & A.class == o.clsLab{c} & A.response == resp{j}, 1);
                if isempty(k), continue; end
                y = o.annotY(c) + (j - 1) * o.annotStep;
                switch resp{j}
                    case 'dphi',     t = sprintf('\\Delta\\phi %+.1f° [%.1f, %.1f]', A.est(k), A.lo(k), A.hi(k));
                    case 'cos2dphi', t = sprintf('cos2\\Delta\\phi %+.2f [%.2f, %.2f]', A.est(k), A.lo(k), A.hi(k));
                    case 'perp',     t = sprintf('OR(\\Delta\\phi>%g°) %.2f [%.2f, %.2f]', o.perp, A.est(k), A.lo(k), A.hi(k));
                end
                if ~isfinite(A.est(k)), t = [strtok(t, ' '), ' fit failed']; end
                plot(ax, [x1 x1 x2 x2], y + [-1.2 0 0 -1.2], '-', 'Color', col, 'LineWidth', 0.9);
                text(ax, (x1 + x2) / 2, y + 0.5, [t, ', ', p_str(A.p(k))], 'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'bottom', 'FontSize', 6.5, 'Color', col);
            end
        end
    end
end

function s = p_str(p)
    if ~isfinite(p), s = 'p n/a'; elseif p < 1e-4, s = 'p < 0.0001'; else, s = sprintf('p = %.2g', p); end
end

function st = violin_panel(ax, D, R, xs, cols, edges, bw, mode, hw, yLab, sfx, Wt)
    % mode 'wrap' (axial angles, period = edges range): quartiles of the deviations from the doubled-angle
    % circular mean, so the median / IQR do not split across 0 = 180; the IQR bar wraps at the range ends.
    % Wt (optional): per-value weights (density, quartiles and circular mean are weighted).
    if nargin < 11 || isempty(sfx), sfx = repmat({''}, 1, numel(D)); end
    if nargin < 12 || isempty(Wt), Wt = cellfun(@(x) ones(numel(x), 1), D, 'UniformOutput', false); end
    n = numel(D); dens = cell(n, 1); mx = 0; ctr = (edges(1:end-1) + edges(2:end)) / 2;
    for i = 1:n
        [ctr, dens{i}] = kde1(D{i}, edges, bw, mode, Wt{i});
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
        ok = isfinite(D{i}); d = D{i}(ok); wt = Wt{i}(ok);
        st(i, 1) = numel(d);
        if numel(d) < 2, continue; end
        w = hw / mx * dens{i}; keep = w > 1e-3 * max(w); a = find(keep, 1); b = find(keep, 1, 'last');
        y = ctr(a:b); w = w(a:b);
        fill(ax, [xs(i) - w, fliplr(xs(i) + w)], [y, fliplr(y)], cols(i, :), 'FaceAlpha', 0.55, ...
            'EdgeColor', 0.6 * cols(i, :), 'LineWidth', 0.8);
        if strcmp(mode, 'wrap')
            Pp = edges(end) - edges(1); a2 = 2 * pi * (d - edges(1)) / Pp;
            mu = edges(1) + mod(atan2(sum(wt .* sin(a2)), sum(wt .* cos(a2))), 2 * pi) * Pp / (2 * pi);
            dev = mod(d - mu + Pp / 2, Pp) - Pp / 2;
            qu = mu + wquantile(dev, wt, [0.25 0.5 0.75])';
            for seg = wrap_segments(qu(1), qu(3), edges(1), edges(end))'
                plot(ax, [xs(i) xs(i)], seg', 'k-', 'LineWidth', 3);
            end
            q = mod(qu - edges(1), Pp) + edges(1);
        else
            q = wquantile(d, wt, [0.25 0.5 0.75])';
            plot(ax, [xs(i) xs(i)], q([1 3]), 'k-', 'LineWidth', 3);
        end
        plot(ax, xs(i), q(2), 'o', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'MarkerSize', 5);
        if ~isempty(yLab)
            text(ax, xs(i), yLab, [compact_n(numel(d)) sfx{i}], 'HorizontalAlignment', 'center', 'FontSize', 7, ...
                'Color', [0.3 0.3 0.3]);
        end
        st(i, 2:4) = q;
    end
end

function q = wquantile(x, w, p)
    % weighted quantiles (equal weights: the usual empirical quantiles up to interpolation)
    [x, o] = sort(x(:)); w = w(:); w = w(o); c = cumsum(w) / sum(w);
    q = nan(numel(p), 1);
    for i = 1:numel(p), q(i) = x(find(c >= p(i) - 1e-12, 1)); end
end

function S = wrap_segments(lo, hi, e0, e1)
    % [lo hi] on a circle of range [e0, e1] as one or two in-range segments (rows)
    Pp = e1 - e0;
    if lo < e0,      S = [e0 hi; lo + Pp e1];
    elseif hi > e1,  S = [lo e1; e0 hi - Pp];
    else,            S = [lo hi]; end
end

function [ctr, dens] = kde1(x, edges, bw, mode, w)
    % Gaussian kernel density (per unit) on bin centres, optionally weighted; reflected at the ends or wrapped
    ctr = (edges(1:end-1) + edges(2:end)) / 2; dx = edges(2) - edges(1); nb = numel(ctr);
    if nargin < 5 || isempty(w), w = ones(size(x)); end
    ok = isfinite(x) & isfinite(w); x = x(ok); w = w(ok); dens = zeros(1, nb);
    if isempty(x), return; end
    if strcmp(mode, 'wrap'), x = mod(x - edges(1), edges(end) - edges(1)) + edges(1); end
    k = discretize(min(max(x, edges(1)), edges(end)), edges);
    p = accumarray(k(:), w(:), [nb 1])'; p = p / sum(p);
    sg = bw / dx; K = min(ceil(4 * sg), nb - 1); ker = exp(-0.5 * ((-K:K) / sg) .^ 2); ker = ker / sum(ker);
    if strcmp(mode, 'wrap'), pr = [p(end-K+1:end), p, p(1:K)];
    else, pr = [fliplr(p(1:K)), p, fliplr(p(end-K+1:end))]; end
    sm = conv(pr, ker, 'same'); dens = sm(K+1:K+nb) / dx;
end

% ---- frontal vs occipital: mixed-effects models ----

function R = lme_responses(G)
    % the three region models (Fig3 brackets, lme_region_dphi.csv), in bracket order bottom to top
    R = struct('name', {'dphi', 'cos2dphi', 'perp'}, ...
        'dist', {'normal', 'normal', 'binomial'}, ...
        'label', {'\Delta\phi (LMM)', 'cos 2\Delta\phi (LMM)', sprintf('P(\\Delta\\phi > %g°) (GLMM)', G.perp)}, ...
        'effect', {'occip - front (deg)', 'occip - front (cos 2dphi, +1 parallel, -1 perpendicular)', ...
                   sprintf('odds ratio occip / front of dphi > %g deg', G.perp)});
end

function LM = region_lme(T, G)
    % Fig3 samples (valid dphi, theta >= cut-off), per class. Region = occipital vs frontal (reference).
    % Three responses:
    %   dphi      linear mixed model; estimate = occipital - frontal in degrees
    %   cos2dphi  linear mixed model on cos(2 dphi) (axial agreement: +1 parallel, 0 at 45 deg, -1 perpendicular);
    %             better behaved than the bounded, skewed dphi
    %   perp      binomial GLMM (logit, Laplace) on dphi > PERP_DEG; estimate = odds ratio occipital / frontal
    % Random intercepts for each vessel (samples along one vessel are correlated) and each BLOCK_UM spatial block
    % (neighbouring vessels share the local tract); + subject when pooled.
    %   per subject : y ~ region + (1|vessel) + (1|block)
    %   pooled      : y ~ region + (1|subject) + (1|vessel) + (1|block)
    %   consistency : y ~ region*subject + (1|vessel) + (1|block)   (does the region effect differ by subject?)
    % Linear models: Satterthwaite df; GLMM: residual df.
    % Region is constant within a volume (one frontal and one occipital volume per subject), so the region effect
    % cannot be separated from a volume effect; the random effects only stop the many samples inflating precision.
    LM = table(); RS = lme_responses(G);
    X0 = T(T.valid_dphi & T.inplane_ok, {'subject','region','cls','piece_id','block','dphi'});
    for c = 1:2
        X = X0(X0.cls == c, :); if height(X) < G.minRows, continue; end
        X.vessel = categorical(string(X.subject) + "_" + string(X.region) + "_" + string(X.piece_id));
        X.blk = categorical(string(X.subject) + "_" + string(X.region) + "_" + string(X.block));
        X.region = categorical(cellstr(X.region), {'front', 'occip'}); X.subject = categorical(cellstr(X.subject));
        for q = 1:numel(RS)
            switch RS(q).name
                case 'dphi',     X.y = X.dphi;
                case 'cos2dphi', X.y = cosd(2 * X.dphi);
                case 'perp',     X.y = double(X.dphi > G.perp);
            end
            for s = 1:numel(G.subj)
                Xs = X(X.subject == G.subj{s}, :);
                if numel(unique(Xs.region)) < 2 || height(Xs) < G.minRows, continue; end
                LM = [LM; lme_row(Xs, 'y ~ region + (1|vessel) + (1|blk)', RS(q), 'per_subject', G.subj{s}, G.clsLab{c})]; %#ok<AGROW>
            end
            if numel(unique(X.subject)) > 1 && numel(unique(X.region)) > 1
                LM = [LM; lme_row(X, 'y ~ region + (1|subject) + (1|vessel) + (1|blk)', RS(q), 'pooled', 'both', G.clsLab{c}); ...
                      lme_row(X, 'y ~ region*subject + (1|vessel) + (1|blk)', RS(q), 'pooled_interaction', 'both', G.clsLab{c})]; %#ok<AGROW>
            end
        end
    end
end

function r = lme_row(X, formula, RS, model, group, clsLab)
    est = NaN; lo = NaN; hi = NaN; df = NaN; p = NaN; sdTxt = ""; note = "";
    isBin = strcmp(RS.dist, 'binomial');
    try
        if isBin
            mdl = fitglme(X, formula, 'Distribution', 'binomial', 'Link', 'logit', 'FitMethod', 'Laplace');
            [~, ~, st] = fixedEffects(mdl);
            av = @() anova(mdl);
        else
            mdl = fitlme(X, formula, 'FitMethod', 'REML');
            [~, ~, st] = fixedEffects(mdl, 'DFMethod', 'satterthwaite');
            av = @() anova(mdl, 'DFMethod', 'satterthwaite');
        end
        nm = cellstr(st.Name);
        if strcmp(model, 'pooled_interaction')
            k = find(contains(nm, 'region_occip') & contains(nm, 'subject_'), 1);      % change of the region effect
            A = av(); tn = cellstr(A.Term);
            ka = find(contains(tn, 'region') & contains(tn, 'subject'), 1);
            if ~isempty(ka), p = double(A.pValue(ka)); end
            note = "estimate: change of the region effect in the second subject; p: interaction F test";
        else
            k = find(strcmp(nm, 'region_occip'), 1);
            if ~isempty(k), p = double(st.pValue(k)); end
        end
        if ~isempty(k)
            est = double(st.Estimate(k)); lo = double(st.Lower(k)); hi = double(st.Upper(k)); df = double(st.DF(k));
            if isBin, est = exp(est); lo = exp(lo); hi = exp(hi); end                % odds ratio
        end
        [~, ~, cs] = covarianceParameters(mdl);
        parts = strings(0);
        for i = 1:numel(cs)
            g = cs{i}; parts(end+1) = sprintf('%s %.3g', string(g.Group(1)), double(g.Estimate(1))); %#ok<AGROW>
        end
        sdTxt = strjoin(parts, '; ');
    catch ME
        note = "fit failed: " + string(regexprep(ME.message, '\s+', ' '));
        fprintf(2, 'Model %s %s %s %s failed: %s\n', RS.name, model, group, clsLab, ME.message);
    end
    r = table(string(RS.name), string(RS.dist), string(RS.effect), string(model), string(group), string(clsLab), ...
        string(formula), height(X), numel(unique(X.vessel)), numel(unique(X.blk)), est, lo, hi, df, p, sdTxt, note, ...
        'VariableNames', {'response','distribution','effect','model','group','class','formula', ...
        'n_samples','n_vessels','n_blocks','est','lo','hi','df','p','random_sd','note'});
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
            if ~isempty(Ms{j})
                mx = max(mx, max(Ms{j}(:)));
                H = [H; heat_rows(Ms{j}, [], [], o.thEdges, XE{q}, colLab{j}, o.clsLab{c}, ...
                    sprintf('type1_theta_x_%s', VAR{q}), nn)]; %#ok<AGROW>
            end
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

% ---- 1. sampling QC ----

function an_qc(T, PT, QC, G) %#ok<INUSL>
    v = QC.vol; Y = T(T.vol == v, :); vox = G.prm.vox; SU = G.prm.sampleUm;
    E = QC.examples; nE = numel(E);
    if isfield(QC, 'forced') && ~isempty(QC.forced)
        qc_pieces_figure(Y, QC, G); nE = 0;                       % QC_PIECES replace the automatic examples
    end
    if nE > 0
        nCol = max(1, max(arrayfun(@(c) nnz([E.cls] == c), 1:2)));
        f = figure('Color', 'w', 'Position', [40 40 360 * nCol 760]);
        tl = tiledlayout(f, 2, nCol, 'TileSpacing', 'compact', 'Padding', 'compact');
        for c = 1:2
            ii = find([E.cls] == c);
            for j = 1:numel(ii)
                e = E(ii(j)); ax = nexttile(tl, (c - 1) * nCol + j); hold(ax, 'on');
                P3 = e.sub * vox; par = mod(e.sample_row, 2) == 1;
                c1 = G.clsCol(c, :); c2 = 1 - 0.55 * (1 - c1);
                scatter3(ax, P3(par, 2), P3(par, 1), P3(par, 3), 3, c1, 'filled', 'MarkerFaceAlpha', 0.35);
                scatter3(ax, P3(~par, 2), P3(~par, 1), P3(~par, 3), 3, c2, 'filled', 'MarkerFaceAlpha', 0.35);
                Ys = Y(ismember(Y.row_in_vol, unique(e.sample_row)), :);
                for k = 1:height(Ys)
                    c0 = [Ys.cen_dim1(k) Ys.cen_dim2(k) Ys.cen_dim3(k)] * vox; a = [Ys.ax1(k) Ys.ax2(k) Ys.ax3(k)];
                    if ~all(isfinite(a)), continue; end
                    L = 0.5 * SU * [-1 1];
                    if Ys.valid_axis(k), st = {'k-', 'LineWidth', 1.6}; else, st = {'k:', 'LineWidth', 1}; end
                    plot3(ax, c0(2) + L * a(2), c0(1) + L * a(1), c0(3) + L * a(3), st{:});
                end
                axis(ax, 'equal'); view(ax, 3); grid(ax, 'on');
                xlabel(ax, 'dim 2 (\mum)'); ylabel(ax, 'dim 1 (\mum)'); zlabel(ax, 'dim 3, z (\mum)');
                title(ax, {sprintf('%s %d: %s', G.clsLab{c}, e.piece_id, e.type), ...
                    sprintf('coh %.2f, %d samples, %g branch pts', e.coh, numel(unique(e.sample_row)), e.n_branch)}, ...
                    'FontSize', G.font - 1);
            end
        end
        title(tl, {sprintf('%s: example pieces, voxels alternately shaded by %g \\mum sample; black: sample axis (dotted: invalid)', ...
            G.VOL(v).name, SU), 'Straight = highest whole-piece coherence, curved = lowest, branched = skeleton branch points'});
        save_fig(f, G.outDir, 'FigQC1_example_pieces');
    end

    if getfield_or(G, 'qcOnly', false), return; end               % QC_ONLY: only the QC pieces are sampled
    % en-face slice with sample axes and optic-axis directions
    B = QC.base; cmap = [1 1 1; 0.70 0.70 0.70; 0.92 0.92 0.92; 0.95 0.70 0.65; 0.70 0.80 0.95];
    f = figure('Color', 'w', 'Position', [60 60 1100 900]); ax = axes(f);
    image(ax, B); colormap(ax, cmap); axis(ax, 'image'); hold(ax, 'on');
    nr = abs(Y.cen_dim3 - QC.z) * vox <= G.qcSlabUm & Y.valid_axis;
    Yn = Y(nr, :); r0 = Yn.cen_dim1 - QC.off(1); c0 = Yn.cen_dim2 - QC.off(2);
    Ls = 0.5 * SU / vox;                                   % half length, px; drawn length shrinks with en-face fraction
    hs = gobjects(3, 1);
    for c = 1:2
        m = Yn.cls == c; if ~any(m), continue; end
        [xx, yy] = seg_xy(c0(m), r0(m), Ls * Yn.ax2(m), Ls * Yn.ax1(m));
        hs(c) = plot(ax, xx, yy, '-', 'Color', 0.7 * G.clsCol(c, :), 'LineWidth', 1.4);
    end
    m = Yn.valid_oa;
    if any(m)
        thD = conv_to_display(deg2rad(Yn.phi_oa(m)), G.prm.zeroAxis, G.prm.ccw); Lo = 0.35 * SU / vox;
        [xx, yy] = seg_xy(c0(m), r0(m), Lo * cos(thD), -Lo * sin(thD));
        hs(3) = plot(ax, xx, yy, '-', 'Color', [0.10 0.65 0.30], 'LineWidth', 1.1);
    end
    [rr, cc] = find(B > 1);
    if ~isempty(rr)
        xlim(ax, [min(cc) - 5, max(cc) + 5]); ylim(ax, [min(rr) - 5, max(rr) + 5]);
        x0 = min(cc) + 5; y0 = max(rr) - 5;
        plot(ax, x0 + [0 1000 / vox], y0 * [1 1], 'k-', 'LineWidth', 3);
        text(ax, x0 + 500 / vox, y0 - 3, '1 mm', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end
    ok = isgraphics(hs);
    lab = {'Vessel sample axis (en-face projection)', 'EPVS sample axis (en-face projection)', 'Optic axis around the sample'};
    legend(ax, hs(ok), lab(ok), 'Location', 'southoutside', 'Box', 'off');
    title(ax, {sprintf('%s, section %d: samples within \\pm%g \\mum (axis length \\propto en-face fraction, sin\\theta)', ...
        G.VOL(v).name, QC.z, G.qcSlabUm), 'Gray: GM, light: WM, pink: vessel, light blue: EPVS; image not rotated'});
    save_fig(f, G.outDir, 'FigQC2_enface_samples');
end

function [xx, yy] = seg_xy(x0, y0, dx, dy)
    % NaN-separated line segments centred on (x0, y0) with half extents (dx, dy)
    n = numel(x0); xx = [x0 - dx, x0 + dx, nan(n, 1)]'; yy = [y0 - dy, y0 + dy, nan(n, 1)]';
    xx = xx(:); yy = yy(:);
end

% ---- 2. spatial nulls ----

function an_spatial_null(T, G)
    nV = numel(G.VOL); nD = numel(G.prm.shiftUm); K = G.prm.nShift; nm = 2 + nD;
    labs = [{'Global shuffle', 'Block shuffle'}, arrayfun(@(x) sprintf('Field shift %g \\mum', x), G.prm.shiftUm, ...
        'UniformOutput', false)];
    cols = {'phi_struct', 'phi_oa', 'block', 'phi_field0', 'phi_field_shift'};
    R = table(); PTS = nan(nV, 2, nm, 3);
    for v = 1:nV
        for c = 1:2
            X = T(T.vol == v & T.cls == c & T.valid_dphi & T.inplane_ok, cols);
            if height(X) < G.minRows, continue; end
            pt = null_excess(X, G.nShuffle, K, nD, G.minRows);
            [~, lo, hi] = boot_metrics(X, @(Y) null_excess(Y, G.nNullBoot, K, nD, G.minRows), G.nBootSmall);
            PTS(v, c, :, :) = [pt lo hi];
            R = [R; table(repmat(string(G.VOL(v).sub), nm, 1), repmat(string(G.VOL(v).reg), nm, 1), ...
                repmat(string(G.clsLab{c}), nm, 1), string(strrep(labs(:), '\mu', 'u')), repmat(height(X), nm, 1), pt, lo, hi, ...
                'VariableNames', {'subject','region','class','null','n_samples','excess_deg','lo','hi'})]; %#ok<AGROW>
        end
    end
    writetable(R, fullfile(G.outDir, 'spatial_null.csv'));
    f = figure('Color', 'w', 'Position', [60 60 1250 470]);
    tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact'); off4 = linspace(-0.24, 0.24, nV);
    for c = 1:2
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off'); h = gobjects(nV, 1);
        for v = 1:nV
            [col, mk] = vstyle(G, v);
            h(v) = plot_pt(ax, (1:nm)' + off4(v), squeeze(PTS(v, c, :, 1)), squeeze(PTS(v, c, :, 2)), ...
                squeeze(PTS(v, c, :, 3)), col, mk);
        end
        yline(ax, 0, 'k:'); set(ax, 'XTick', 1:nm, 'XTickLabel', labs); xlim(ax, [0.5 nm + 0.5]); xtickangle(ax, 15);
        ylabel(ax, 'Excess = median(null) - median(observed) \Delta\phi (deg)'); title(ax, G.clsLab{c});
        if c == 1, legend(ax, h(isgraphics(h)), {G.VOL(isgraphics(h)).name}, 'Location', 'best', 'Box', 'off'); end
    end
    title(tl, {sprintf(['\\Delta\\phi against global, block (%g \\mum) and spatially shifted nulls, \\theta \\geq %g° ' ...
        '(> 0: more parallel than null, < 0: more perpendicular)'], G.prm.block, G.shade), ...
        'Shift: smoothed optic-axis field at the sample centroid vs the same field shifted rigidly in-plane'});
    save_fig(f, G.outDir, 'Fig6_spatial_null');
end

function e = null_excess(Y, K, nShift, nD, minRows)
    % [global; block; shift 1..nD]: median(null dphi) - median(observed dphi)
    e = nan(2 + nD, 1); n = height(Y); if n < minRows, return; end
    ps = Y.phi_struct; po = Y.phi_oa; obs = median(axial_diff_deg(po, ps));
    if K > 0
        [~, ~, bi] = unique(Y.block); g = zeros(K, 1); b = g;
        for k = 1:K
            g(k) = median(axial_diff_deg(po(randperm(n)), ps));
            b(k) = median(axial_diff_deg(po(perm_within(bi)), ps));
        end
        e(1:2) = [mean(g); mean(b)] - obs;
    end
    F = Y.phi_field_shift; d0 = axial_diff_deg(Y.phi_field0, ps);
    for j = 1:nD
        ee = nan(nShift, 1);
        for k = 1:nShift
            x = axial_diff_deg(F(:, (j - 1) * nShift + k), ps); ok = isfinite(x) & isfinite(d0);
            if nnz(ok) >= minRows, ee(k) = median(x(ok)) - median(d0(ok)); end
        end
        e(2 + j) = mean(ee, 'omitnan');
    end
end

% ---- 3. vessel level ----

function an_vessel_level(T, G)
    nV = numel(G.VOL);
    [g, vol, cls, pid] = findgroups(T.vol, T.cls, T.piece_id);
    dOk = T.valid_dphi & T.inplane_ok;
    thMed = splitapply(@(x, ok) med_ok(x, ok), T.theta, T.valid_axis, g);
    dMed  = splitapply(@(x, ok) med_ok(x, ok), T.dphi, dOk, g);
    nTh = splitapply(@nnz, T.valid_axis, g); nDp = splitapply(@nnz, dOk, g);
    blk = splitapply(@mode, T.block, g); nS = splitapply(@numel, T.theta, g);
    VT = table(vol, cls, pid, blk, nS, nTh, nDp, thMed, dMed, 'VariableNames', ...
        {'vol','cls','piece_id','block','n_samples','n_theta','n_dphi','theta','dphi'});
    VT.valid_axis = VT.n_theta >= G.vlMin & isfinite(VT.theta);
    VT.valid_dphi = VT.n_dphi >= G.vlMin & isfinite(VT.dphi);
    writetable(VT, fullfile(G.outDir, 'vessels.csv'));

    o = struct('VOL', G.VOL, 'clsCol', G.clsCol, 'clsLab', {G.clsLab}, 'bw', G.bw, 'nShuffle', G.nShuffle, ...
        'font', G.font, 'sph', G.sph, 'outDir', G.outDir);
    o.var = 'theta'; o.base = VT.valid_axis; o.keep = o.base; o.edges = 0:0.25:90; o.mode = 'reflect'; o.ref = 'none';
    o.ylab = 'Per-vessel median \theta (deg)'; o.ylim = [0 97]; o.ytick = 0:15:90; o.shade = G.shade;
    o.unit = 'vessels';
    o.title = sprintf('Vessel level: median \\theta per vessel (vessels with \\geq %d valid samples)', G.vlMin);
    o.file = 'Fig7a_vessel_level_theta';
    V1 = violin_figure(VT, o);
    o.var = 'dphi'; o.base = VT.valid_dphi; o.keep = o.base; o.ylab = 'Per-vessel median \Delta\phi (deg)'; o.shade = [];
    o.title = sprintf('Vessel level: median \\Delta\\phi per vessel (samples with \\theta \\geq %g°)', G.shade);
    o.file = 'Fig7b_vessel_level_dphi';
    V2 = violin_figure(VT, o);
    writetable([V1; V2], fullfile(G.outDir, 'violins_vessel_level.csv'));

    % summary: medians over vessels, CI from blocks of vessels; null: optic axis shuffled across samples
    M = {'median_theta','median_dphi','frac_dphi_gt_perp','n_vessels_dphi'};
    R = table(); K = min(G.nShuffle, 50);
    for v = 1:nV
        for c = 1:2
            X = VT(VT.vol == v & VT.cls == c, :);
            f = @(Z) [med_ok(Z.theta, Z.valid_axis); med_ok(Z.dphi, Z.valid_dphi); ...
                      mean(Z.dphi(Z.valid_dphi) > G.perp); nnz(Z.valid_dphi)];
            [pt, lo, hi] = boot_metrics(X, f, G.nBootSmall);
            Ts = T(T.vol == v & T.cls == c & dOk, :); nl = nan(4, 1);
            if height(Ts) >= G.minRows
                [gg, ~] = findgroups(Ts.piece_id); cnt = accumarray(gg, 1); a = nan(K, 2);
                for k = 1:K
                    dn = axial_diff_deg(Ts.phi_oa(randperm(height(Ts))), Ts.phi_struct);
                    vm = accumarray(gg, dn, [], @median); vm = vm(cnt >= G.vlMin);
                    a(k, :) = [median(vm), mean(vm > G.perp)];
                end
                nl(2:3) = mean(a, 1)';
            end
            R = [R; table(repmat(string(G.VOL(v).sub), 4, 1), repmat(string(G.VOL(v).reg), 4, 1), ...
                repmat(string(G.clsLab{c}), 4, 1), string(M(:)), pt, lo, hi, nl, ...
                'VariableNames', {'subject','region','class','metric','pt','lo','hi','shuffled_null'})]; %#ok<AGROW>
        end
    end
    writetable(R, fullfile(G.outDir, 'vessel_level.csv'));
end

function m = med_ok(x, ok)
    x = x(ok & isfinite(x)); if isempty(x), m = NaN; else, m = median(x); end
end

% ---- 4. sensitivity ----

function an_sensitivity(T, SENS_T, G)
    nV = numel(G.VOL);
    V0 = T(:, [{'vol'}, sens_vars()]);
    VAR = struct('label', {}, 'tab', {});
    VAR(end+1) = struct('label', sprintf('Baseline (%g um, shell %g um, theta >= %g, coh >= %g)', ...
        G.prm.sampleUm, G.prm.shellMaxUm, G.shade, G.prm.minAxisCoh), 'tab', V0);
    if height(SENS_T) > 0
        u = unique(SENS_T.variant, 'stable');
        for i = 1:numel(u)
            VAR(end+1) = struct('label', char(u(i)), 'tab', SENS_T(SENS_T.variant == u(i), [{'vol'}, sens_vars()])); %#ok<AGROW>
        end
    else
        warning('sensitivity: no re-sampled variants in this run (sample length / shell distance skipped).');
    end
    for t = G.sensTheta
        Y = V0; Y.inplane_ok = Y.theta >= t; VAR(end+1) = struct('label', sprintf('theta >= %g', t), 'tab', Y); %#ok<AGROW>
    end
    for ch = G.sensCoh
        Y = V0; k = Y.axis_coh >= ch; Y.valid_axis = Y.valid_axis & k; Y.valid_dphi = Y.valid_dphi & k;
        VAR(end+1) = struct('label', sprintf('axis coherence >= %g', ch), 'tab', Y); %#ok<AGROW>
    end
    M = {'median_theta','median_dphi','frac_dphi_gt_perp'}; nq = numel(VAR);
    PTS = nan(nq, nV, 2, 3, 3); NUL = nan(nq, nV, 2); R = table();
    f = @(Z) strat_metrics(Z, G.perp, G.minRows);
    for q = 1:nq
        for v = 1:nV
            for c = 1:2
                X = VAR(q).tab(VAR(q).tab.vol == v & VAR(q).tab.cls == c, :);
                if height(X) == 0, continue; end
                [pt, lo, hi] = boot_metrics(X, f, G.nBootSmall);
                PTS(q, v, c, :, :) = [pt lo hi];
                NUL(q, v, c) = shuffle_frac(X, G);
                R = [R; table(repmat(string(VAR(q).label), 3, 1), repmat(string(G.VOL(v).sub), 3, 1), ...
                    repmat(string(G.VOL(v).reg), 3, 1), repmat(string(G.clsLab{c}), 3, 1), string(M(:)), pt, lo, hi, ...
                    [NaN; NaN; NUL(q, v, c)], 'VariableNames', ...
                    {'variant','subject','region','class','metric','pt','lo','hi','shuffled_null'})]; %#ok<AGROW>
            end
        end
    end
    writetable(R, fullfile(G.outDir, 'sensitivity.csv'));
    f = figure('Color', 'w', 'Position', [40 40 1500 140 + 55 * nq * 2]);
    tl = tiledlayout(f, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact'); offy = linspace(-0.25, 0.25, nV);
    XL = {'Median \theta (deg)', sprintf('Median \\Delta\\phi (deg)'), sprintf('Fraction \\Delta\\phi > %g° (| null)', G.perp)};
    for c = 1:2
        for m = 1:3
            ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off'); h = gobjects(nV, 1);
            for v = 1:nV
                [col, mk] = vstyle(G, v); y = (nq:-1:1)' + offy(v);
                pt = PTS(:, v, c, m, 1); lo = PTS(:, v, c, m, 2); hi = PTS(:, v, c, m, 3);
                h(v) = errorbar(ax, pt, y, pt - lo, hi - pt, 'horizontal', 'LineStyle', 'none', 'Marker', mk, ...
                    'Color', col, 'MarkerFaceColor', col, 'MarkerEdgeColor', 'k', 'MarkerSize', 6, 'CapSize', 4);
                if m == 3, plot(ax, NUL(:, v, c), y, '|', 'Color', col, 'MarkerSize', 10, 'LineWidth', 1.5); end
            end
            set(ax, 'YTick', 1:nq, 'YTickLabel', flip({VAR.label})); ylim(ax, [0.4 nq + 0.6]);
            if m > 1, set(ax, 'YTickLabel', []); end
            xlabel(ax, XL{m}); title(ax, G.clsLab{c});
            if c == 2 && m == 3 && any(isgraphics(h))
                lg = legend(ax, h(isgraphics(h)), {G.VOL(isgraphics(h)).name}, 'Box', 'off', 'Orientation', 'horizontal');
                lg.Layout.Tile = 'south';
            end
        end
    end
    title(tl, 'Sensitivity of the main results to sampling and validity settings (bars: block-bootstrap 95% CI; |: shuffled null)');
    save_fig(f, G.outDir, 'Fig8_sensitivity');
end

function c = sens_vars()
    c = {'cls','theta','phi_struct','phi_oa','dphi','axis_coh','shell_cover','n_oa_vox','valid_axis','valid_dphi', ...
         'inplane_ok','block'};
end

function m = strat_metrics(X, perp, minRows)
    % [median theta (valid axis); median dphi (valid, theta >= cut-off); fraction dphi > perp]
    m = nan(3, 1);
    if nnz(X.valid_axis) >= minRows, m(1) = median(X.theta(X.valid_axis)); end
    d = X.valid_dphi & X.inplane_ok;
    if nnz(d) >= minRows, m(2) = median(X.dphi(d)); m(3) = mean(X.dphi(d) > perp); end
end

function p = shuffle_frac(X, G)
    % fraction dphi > perp with the optic axis shuffled across the rows of X (valid, theta >= cut-off)
    p = NaN; d = X.valid_dphi & X.inplane_ok; n = nnz(d);
    if n < G.minRows, return; end
    ps = X.phi_struct(d); po = X.phi_oa(d); K = min(G.nShuffle, 50); a = zeros(K, 1);
    for k = 1:K, a(k) = mean(axial_diff_deg(po(randperm(n)), ps) > G.perp); end
    p = mean(a);
end

% ---- 5. ALPS configuration ----

function an_alps_config(T, G)
    nV = numel(G.VOL); CFG = nan(nV, 2, 4); NUL = nan(nV, 2, 2); CI = nan(nV, 2, 2, 2); R = table();
    for v = 1:nV
        for c = 1:2
            U = T(T.vol == v & T.cls == c & T.valid_dphi & T.inplane_ok & isfinite(T.radS) & isfinite(T.fibN), :);
            if height(U) < G.minRows, continue; end
            [a1, a2, pp] = config_flags(U.radS, U.fibN, U.dphi, G);
            CFG(v, c, :) = [mean(a1), mean(a2), mean(pp & ~a1 & ~a2), mean(~pp)];
            [~, lo, hi] = boot_metrics(U, @(Z) cfg_shares(Z, G), G.nBootSmall);
            CI(v, c, :, :) = [lo hi];
            n = height(U); K = G.nShuffle; nl = zeros(K, 2);
            for k = 1:K
                po = U.phi_oa(randperm(n));
                [b1, b2] = config_flags(U.radS, axial_diff_deg(po, U.phi_normal), axial_diff_deg(po, U.phi_struct), G);
                nl(k, :) = [mean(b1), mean(b2)];
            end
            NUL(v, c, :) = mean(nl, 1);
            R = [R; table(string(G.VOL(v).sub), string(G.VOL(v).reg), string(G.clsLab{c}), n, ...
                CFG(v, c, 1), lo(1), hi(1), NUL(v, c, 1), CFG(v, c, 2), lo(2), hi(2), NUL(v, c, 2), CFG(v, c, 3), CFG(v, c, 4), ...
                'VariableNames', {'subject','region','class','n_samples','alps_type','alps_lo','alps_hi','alps_null', ...
                'reverse','reverse_lo','reverse_hi','reverse_null','other_perp','not_perp'})]; %#ok<AGROW>
        end
    end
    writetable(R, fullfile(G.outDir, 'alps_configuration.csv'));
    CFG_COLOR = [0.75 0.10 0.10; 0.15 0.35 0.75; 0.70 0.70 0.70; 0.95 0.95 0.95];
    CFG_LABEL = {'ALPS-type: radial structure \perp tangential fibers', 'Reverse: tangential structure \perp radial fibers', ...
                 'Other perpendicular', 'Not perpendicular'};
    f = figure('Color', 'w', 'Position', [60 60 1150 500]);
    tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    xl = arrayfun(@(v) sprintf('%s\\newline%s', G.VOL(v).sub, regname(G.VOL(v).reg)), 1:nV, 'UniformOutput', false);
    for c = 1:2
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
        hb = bar(ax, 1:nV, 100 * squeeze(CFG(:, c, :)), 0.65, 'stacked', 'EdgeColor', [0.4 0.4 0.4]);
        for q = 1:4, hb(q).FaceColor = CFG_COLOR(q, :); end
        for v = 1:nV
            plot(ax, v + [-0.33 0.33], 100 * NUL(v, c, 1) * [1 1], 'k-', 'LineWidth', 2);
            plot(ax, v + [-0.33 0.33], 100 * (CFG(v, c, 1) + NUL(v, c, 2)) * [1 1], 'k--', 'LineWidth', 1.5);
            errorbar(ax, v + 0.2, 100 * CFG(v, c, 1), 100 * (CFG(v, c, 1) - CI(v, c, 1, 1)), ...
                100 * (CI(v, c, 1, 2) - CFG(v, c, 1)), 'k', 'LineStyle', 'none', 'CapSize', 4);
        end
        set(ax, 'XTick', 1:nV, 'XTickLabel', xl); ylim(ax, [0 100]); xlim(ax, [0.4 nV + 0.6]);
        ylabel(ax, '% of samples'); title(ax, G.clsLab{c});
    end
    lgd = legend(ax, [hb, plot(ax, nan, nan, 'k-', 'LineWidth', 2), plot(ax, nan, nan, 'k--', 'LineWidth', 1.5)], ...
        [CFG_LABEL, {'Shuffled null of the ALPS-type share', 'Shuffled null of the reverse share (stacked)'}], 'Box', 'off');
    lgd.Layout.Tile = 'south'; lgd.NumColumns = 3;
    title(tl, {sprintf('Configuration per sample (\\theta \\geq %g°, cortical normal mostly en-face)', G.shade), ...
        sprintf(['Radial = 3-D axis within %g° of the cortical normal; tangential fibers = optic axis \\geq %g° ' ...
        'from it; perpendicular = \\Delta\\phi > %g°'], G.radMax, G.tangMin, G.perp)});
    save_fig(f, G.outDir, 'Fig12_alps_configuration');
end

function [alps, rev, isPerp] = config_flags(radS, fibN, dphi, G)
    isPerp = dphi > G.perp;
    alps = radS <= G.radMax & fibN >= G.tangMin & isPerp;                 % radial structure, tangential fibers
    rev  = radS >= 90 - G.radMax & fibN <= 90 - G.tangMin & isPerp;       % tangential structure, radial fibers
end

function m = cfg_shares(U, G)
    [a1, a2] = config_flags(U.radS, U.fibN, U.dphi, G); m = [mean(a1); mean(a2)];
end

% ---- 6-8. stratified ----

function an_strat(T, G, var, edges, xlab, file)
    nV = numel(G.VOL); nb = numel(edges) - 1; lab = edge_labels(edges);
    M = {'median_theta','median_dphi','frac_dphi_gt_perp'};
    PTS = nan(nV, 2, nb, 3, 3); NUL = nan(nV, 2, nb); R = table();
    cols = unique([{var}, {'theta','dphi','phi_struct','phi_oa','valid_axis','valid_dphi','inplane_ok','block'}], 'stable');
    f = @(Z) strat_metrics(Z, G.perp, G.minRows);
    for v = 1:nV
        for c = 1:2
            Y = T(T.vol == v & T.cls == c, cols); b = discretize(Y.(var), edges);
            for k = 1:nb
                X = Y(b == k, :); if height(X) == 0, continue; end
                [pt, lo, hi] = boot_metrics(X, f, G.nBootSmall);
                PTS(v, c, k, :, :) = [pt lo hi]; NUL(v, c, k) = shuffle_frac(X, G);
                R = [R; table(repmat(string(G.VOL(v).sub), 3, 1), repmat(string(G.VOL(v).reg), 3, 1), ...
                    repmat(string(G.clsLab{c}), 3, 1), repmat(string(lab{k}), 3, 1), repmat(height(X), 3, 1), ...
                    repmat(nnz(X.valid_dphi & X.inplane_ok), 3, 1), string(M(:)), pt, lo, hi, [NaN; NaN; NUL(v, c, k)], ...
                    'VariableNames', {'subject','region','class','bin','n_samples','n_dphi','metric','pt','lo','hi', ...
                    'shuffled_null'})]; %#ok<AGROW>
            end
        end
    end
    writetable(R, fullfile(G.outDir, [file '.csv']));
    f = figure('Color', 'w', 'Position', [40 40 1400 700]);
    tl = tiledlayout(f, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    YL = {'Median \theta (deg)', 'Median \Delta\phi (deg)', sprintf('Fraction \\Delta\\phi > %g° (dotted: null)', G.perp)};
    REFL = [60 45 (90 - G.perp) / 90];
    for c = 1:2
        for m = 1:3
            ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off'); h = gobjects(nV, 1);
            for v = 1:nV
                [col, mk, ls] = vstyle(G, v);
                h(v) = plot_ci(ax, (1:nb)', squeeze(PTS(v, c, :, m, 1)), squeeze(PTS(v, c, :, m, 2)), ...
                    squeeze(PTS(v, c, :, m, 3)), col, mk, ls);
                if m == 3, plot(ax, (1:nb)', squeeze(NUL(v, c, :)), ':', 'Color', col, 'LineWidth', 1.2); end
            end
            yline(ax, REFL(m), 'k:');
            set(ax, 'XTick', 1:nb, 'XTickLabel', lab); xlim(ax, [0.6 nb + 0.4]); xtickangle(ax, 25);
            if m < 3, ylim(ax, [0 90]); else, ylim(ax, [0 1]); end
            xlabel(ax, xlab); ylabel(ax, YL{m}); title(ax, G.clsLab{c});
            if c == 1 && m == 1, legend(ax, h(isgraphics(h)), {G.VOL(isgraphics(h)).name}, 'Location', 'best', 'Box', 'off'); end
        end
    end
    title(tl, sprintf(['By %s (\\Delta\\phi: \\theta \\geq %g°; horizontal dotted: random 3-D orientation; bands: ' ...
        'block-bootstrap 95%% CI)'], strrep(xlab, '\mu', 'u'), G.shade));
    save_fig(f, G.outDir, file);
end

% ---- 9. along the vessel ----

function an_along(T, G)
    nV = numel(G.VOL); SU = G.prm.sampleUm; lags = 1:G.avMaxLag; nL = numel(lags);
    RW = nan(nV, 2, nL); RB = RW; AW = RW; NW = zeros(nV, 2, nL); NB = NW; R = table();
    for v = 1:nV
        for c = 1:2
            Y = T(T.vol == v & T.cls == c, :);
            if height(Y) < G.minRows, continue; end
            ok = Y.valid_dphi & Y.inplane_ok; okA = Y.valid_axis; ax = [Y.ax1 Y.ax2 Y.ax3];
            key = [Y.piece_id, Y.sample];
            for L = 1:nL
                [tf, loc] = ismember([Y.piece_id, Y.sample + lags(L)], key, 'rows');
                a = find(tf); b = loc(tf);
                p = ok(a) & ok(b); NW(v, c, L) = nnz(p);
                if nnz(p) >= G.minRows, RW(v, c, L) = corr(Y.dphi(a(p)), Y.dphi(b(p))); end
                q = okA(a) & okA(b);
                if nnz(q) >= G.minRows
                    AW(v, c, L) = median(acosd(min(1, abs(sum(ax(a(q), :) .* ax(b(q), :), 2)))));
                end
            end
            % distance-matched pairs of samples on different vessels (centroid distance, nearest lag)
            io = find(ok);
            if numel(io) >= G.minRows
                P3 = [Y.cen_dim1 Y.cen_dim2 Y.cen_dim3] * G.prm.vox;
                qi = io(randperm(numel(io), min(numel(io), G.avNQuery)));
                [nbr, dst] = rangesearch(P3(io, :), P3(qi, :), (lags(end) + 0.5) * SU);
                A_ = cell(numel(qi), 1); B_ = A_; L_ = A_;
                for j = 1:numel(qi)
                    cand = io(nbr{j}(:)); d = dst{j}(:);
                    lb = round(d / SU); m = Y.piece_id(cand) ~= Y.piece_id(qi(j)) & lb >= 1 & lb <= lags(end);
                    A_{j} = repmat(qi(j), nnz(m), 1); B_{j} = cand(m); L_{j} = lb(m);
                end
                A_ = vertcat(A_{:}); B_ = vertcat(B_{:}); L_ = vertcat(L_{:});
                for L = 1:nL
                    m = L_ == lags(L); NB(v, c, L) = nnz(m);
                    if nnz(m) >= G.minRows, RB(v, c, L) = corr(Y.dphi(A_(m)), Y.dphi(B_(m))); end
                end
            end
            cl = cross_len(lags' * SU, squeeze(RW(v, c, :)), exp(-1));
            R = [R; table(repmat(string(G.VOL(v).sub), nL, 1), repmat(string(G.VOL(v).reg), nL, 1), ...
                repmat(string(G.clsLab{c}), nL, 1), lags' * SU, squeeze(NW(v, c, :)), squeeze(RW(v, c, :)), ...
                squeeze(NB(v, c, :)), squeeze(RB(v, c, :)), squeeze(AW(v, c, :)), repmat(cl, nL, 1), ...
                'VariableNames', {'subject','region','class','distance_um','n_pairs_within','r_within', ...
                'n_pairs_between','r_between','median_axis_change_deg','within_corr_length_um'})]; %#ok<AGROW>
        end
    end
    writetable(R, fullfile(G.outDir, 'along_vessel.csv'));
    f = figure('Color', 'w', 'Position', [60 60 1100 760]);
    tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact'); x = lags * SU;
    for c = 1:2
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off'); h = gobjects(nV, 1);
        for v = 1:nV
            [col, mk] = vstyle(G, v);
            h(v) = plot(ax, x, squeeze(RW(v, c, :)), '-', 'Color', col, 'Marker', mk, 'MarkerFaceColor', col, 'LineWidth', 1.5);
            plot(ax, x, squeeze(RB(v, c, :)), '--', 'Color', col, 'Marker', mk, 'MarkerFaceColor', 'w', 'LineWidth', 1.2);
        end
        yline(ax, exp(-1), 'k:'); yline(ax, 0, 'k-'); ylim(ax, [-0.2 1]);
        xlabel(ax, 'Distance (\mum): along the vessel (solid) / between vessels (dashed)');
        ylabel(ax, 'Correlation of \Delta\phi'); title(ax, sprintf('%s: \\Delta\\phi between two samples', G.clsLab{c}));
        if c == 1, legend(ax, h(isgraphics(h)), {G.VOL(isgraphics(h)).name}, 'Location', 'northeast', 'Box', 'off'); end
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
        for v = 1:nV
            [col, mk] = vstyle(G, v);
            plot(ax, x, squeeze(AW(v, c, :)), '-', 'Color', col, 'Marker', mk, 'MarkerFaceColor', col, 'LineWidth', 1.5);
        end
        ylim(ax, [0 90]); xlabel(ax, 'Distance along the vessel (\mum)');
        ylabel(ax, 'Median 3-D angle between sample axes (deg)'); title(ax, sprintf('%s: change of the vessel axis', G.clsLab{c}));
    end
    title(tl, {sprintf('Along-vessel consistency (\\theta \\geq %g°)', G.shade), ...
        'Dotted: 1/e; where the solid curve crosses it, samples of one vessel are roughly independent'});
    save_fig(f, G.outDir, 'Fig13_along_vessel');
end

function L = cross_len(r, rho, thr)
    L = NaN; k = find(rho < thr, 1);
    if isempty(k), return; end
    if k == 1, L = r(1); return; end
    L = r(k-1) + (thr - rho(k-1)) * (r(k) - r(k-1)) / (rho(k) - rho(k-1));
end

% ---- 10. EPVS vs the vessel inside it ----

function an_epvs_vessel(T, G)
    nV = numel(G.VOL); R = table(); PR = cell(nV, 1);
    M = {'median_axis_angle_3d','median_dtheta_epvs_minus_vessel','median_ddphi_epvs_minus_vessel', ...
         'frac_epvs_more_aligned'};
    for v = 1:nV
        Y = T(T.vol == v, :); [~, o] = sort(Y.row_in_vol); Y = Y(o, :);
        if height(Y) == 0 || ~isequal(Y.row_in_vol, (1:height(Y))'), continue; end
        iv = find(Y.cls == 1 & Y.pair_row > 0 & Y.pair_frac >= G.pairMinFrac & Y.valid_axis);
        ie = Y.pair_row(iv); k = ie >= 1 & ie <= height(Y); iv = iv(k); ie = ie(k);
        k = Y.cls(ie) == 2 & Y.valid_axis(ie); iv = iv(k); ie = ie(k);
        if numel(iv) < G.minRows, continue; end
        av = [Y.ax1(iv) Y.ax2(iv) Y.ax3(iv)]; ae = [Y.ax1(ie) Y.ax2(ie) Y.ax3(ie)];
        ang3 = acosd(min(1, abs(sum(av .* ae, 2))));
        okd = Y.valid_dphi(iv) & Y.valid_dphi(ie) & Y.inplane_ok(iv) & Y.inplane_ok(ie);
        dd = Y.dphi(ie) - Y.dphi(iv); dd(~okd) = NaN;
        P = table(Y.block(iv), Y.piece_id(iv), Y.sample(iv), Y.piece_id(ie), Y.sample(ie), ang3, Y.theta(iv), Y.theta(ie), ...
            Y.theta(ie) - Y.theta(iv), Y.dphi(iv), Y.dphi(ie), dd, ...
            'VariableNames', {'block','vessel_piece','vessel_sample','epvs_piece','epvs_sample','axis_angle_3d', ...
            'theta_vessel','theta_epvs','dtheta','dphi_vessel','dphi_epvs','ddphi'});
        PR{v} = P;
        fM = @(Z) [median(Z.axis_angle_3d); median(Z.dtheta); med_ok(Z.ddphi, true(height(Z), 1)); ...
                   mean(Z.ddphi(isfinite(Z.ddphi)) < 0)];
        [pt, lo, hi] = boot_metrics(P, fM, G.nBootSmall);
        R = [R; table(repmat(string(G.VOL(v).sub), 4, 1), repmat(string(G.VOL(v).reg), 4, 1), ...
            repmat(height(P), 4, 1), repmat(nnz(isfinite(P.ddphi)), 4, 1), string(M(:)), pt, lo, hi, ...
            'VariableNames', {'subject','region','n_pairs','n_pairs_dphi','metric','pt','lo','hi'})]; %#ok<AGROW>
        writetable(P, fullfile(G.outDir, sprintf('epvs_vessel_pairs_%s_%s.csv', G.VOL(v).sub, G.VOL(v).reg)));
    end
    writetable(R, fullfile(G.outDir, 'epvs_vs_vessel.csv'));
    if all(cellfun(@isempty, PR)), warning('epvs_vs_vessel: no vessel samples paired with an EPVS.'); return; end

    % A: dphi of the vessel vs dphi of its EPVS
    f = figure('Color', 'w', 'Position', [40 40 380 * nV 420]);
    tl = tiledlayout(f, 1, nV, 'TileSpacing', 'compact', 'Padding', 'compact'); E9 = 0:10:90;
    for v = 1:nV
        ax = nexttile(tl); P = PR{v};
        if isempty(P), axis(ax, 'off'); continue; end
        m = isfinite(P.ddphi);
        H = histcounts2(P.dphi_vessel(m), P.dphi_epvs(m), E9, E9); H = 100 * H / max(1, sum(H(:)));
        imagesc(ax, E9(1:end-1) + 5, E9(1:end-1) + 5, H'); axis(ax, 'xy'); axis(ax, 'square'); hold(ax, 'on');
        plot(ax, [0 90], [0 90], 'w--', 'LineWidth', 1.2); colormap(ax, parula); cb = colorbar(ax); cb.Label.String = '% of pairs';
        xlabel(ax, '\Delta\phi vessel (deg)'); ylabel(ax, '\Delta\phi its EPVS (deg)');
        title(ax, sprintf('%s (n = %d)', G.VOL(v).name, nnz(m)));
    end
    title(tl, {sprintf('Each vessel sample and the EPVS sample around it (\\geq %g%% of vessel voxels within reach)', ...
        100 * G.pairMinFrac), 'Below the diagonal: the EPVS is closer to the fibers than its vessel'});
    save_fig(f, G.outDir, 'Fig14a_epvs_vs_vessel_dphi');

    % B: distributions per volume
    f = figure('Color', 'w', 'Position', [40 40 1400 460]);
    tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    VARS = {'axis_angle_3d', 'dtheta', 'ddphi'}; ED = {0:0.25:90, -90:0.5:90, -90:0.5:90};
    YL = {'3-D angle between vessel and EPVS axes (deg)', '\theta_{EPVS} - \theta_{vessel} (deg)', ...
          '\Delta\phi_{EPVS} - \Delta\phi_{vessel} (deg; < 0: EPVS closer to the fibers)'};
    for q = 1:3
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off'); D = cell(1, nV); cols = zeros(nV, 3);
        for v = 1:nV
            if ~isempty(PR{v}), D{v} = PR{v}.(VARS{q}); end
            cols(v, :) = G.regCol.(G.VOL(v).reg);
        end
        violin_panel(ax, D, cell(1, nV), 1:nV, cols, ED{q}, G.bw, 'reflect', 0.4, ED{q}(end) - 3);
        if q > 1, yline(ax, 0, 'k:'); end
        set(ax, 'XTick', 1:nV, 'XTickLabel', arrayfun(@(v) sprintf('%s\\newline%s', G.VOL(v).sub, regname(G.VOL(v).reg)), ...
            1:nV, 'UniformOutput', false)); xlim(ax, [0.4 nV + 0.6]); ylim(ax, ED{q}([1 end]));
        ylabel(ax, YL{q});
    end
    title(tl, 'EPVS vs the vessel inside it (dot: median, bar: IQR; numbers: pairs)');
    save_fig(f, G.outDir, 'Fig14b_epvs_vs_vessel_distributions');
end

% ---- 11. fiber alpha ----

function an_alpha(T, G)
    nV = numel(G.VOL);
    M = {'median_alpha_fiber','median_alpha_struct','median_dalpha','excess_dalpha','spearman_alphaS_alphaF', ...
         'frac_perp_enface','frac_perp_3d_lower','frac_perp_3d_upper'};
    cols = {'alphaF','alphaS','dalpha','gamma_min','gamma_max','dphi','valid_alpha','valid_dphi','inplane_ok','block'};
    PTS = nan(nV, 2, numel(M), 3); R = table();
    for v = 1:nV
        for c = 1:2
            X = T(T.vol == v & T.cls == c, cols);
            if nnz(X.valid_alpha) < G.minRows, continue; end
            pt = alpha_metrics(X, G.nShuffle, G);
            [~, lo, hi] = boot_metrics(X, @(Z) alpha_metrics(Z, G.nNullBoot, G), G.nBootSmall);
            PTS(v, c, :, :) = [pt lo hi];
            R = [R; table(repmat(string(G.VOL(v).sub), numel(M), 1), repmat(string(G.VOL(v).reg), numel(M), 1), ...
                repmat(string(G.clsLab{c}), numel(M), 1), repmat(nnz(X.valid_alpha), numel(M), 1), string(M(:)), pt, lo, hi, ...
                'VariableNames', {'subject','region','class','n_samples','metric','pt','lo','hi'})]; %#ok<AGROW>
        end
    end
    writetable(R, fullfile(G.outDir, 'fiber_alpha.csv'));
    f = figure('Color', 'w', 'Position', [40 40 1450 760]);
    tl = tiledlayout(f, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact'); off4 = linspace(-0.24, 0.24, nV);
    HE = 0:5:90; hc = (HE(1:end-1) + HE(2:end)) / 2; AE = G.alphaEdges; ac = (AE(1:end-1) + AE(2:end)) / 2;
    for c = 1:2
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off'); h = gobjects(nV, 1);
        for v = 1:nV
            [col, ~, ls] = vstyle(G, v); m = T.vol == v & T.cls == c & T.valid_alpha;
            if nnz(m) < G.minRows, continue; end
            h(v) = plot(ax, hc, histcounts(T.dalpha(m), HE, 'Normalization', 'pdf'), 'Color', col, 'LineStyle', ls, 'LineWidth', 1.5);
        end
        xlim(ax, [0 90]); xlabel(ax, '\Delta\alpha = |\alpha_{structure} - \alpha_{fiber}| (deg)'); ylabel(ax, 'Density');
        title(ax, sprintf('%s: \\Delta\\alpha', G.clsLab{c}));
        if c == 1, legend(ax, h(isgraphics(h)), {G.VOL(isgraphics(h)).name}, 'Location', 'best', 'Box', 'off'); end
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
        for v = 1:nV
            [col, mk, ls] = vstyle(G, v); m = T.vol == v & T.cls == c & T.valid_alpha;
            b = discretize(T.alphaS(m), AE); y = T.alphaF(m); md = nan(numel(ac), 1);
            for k = 1:numel(ac), if nnz(b == k) >= G.minRows, md(k) = median(y(b == k)); end, end
            plot(ax, ac, md, 'Color', col, 'LineStyle', ls, 'Marker', mk, 'MarkerFaceColor', 'w', 'LineWidth', 1.5);
        end
        plot(ax, [0 90], [0 90], 'k:'); axis(ax, 'square'); xlim(ax, [0 90]); ylim(ax, [0 90]);
        xlabel(ax, '\alpha structure = 90° - \theta (deg)'); ylabel(ax, 'Median \alpha fiber (deg)');
        title(ax, sprintf('%s: do fibers tilt with the structure?', G.clsLab{c}));
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off'); mi = [6 7 8];
        for v = 1:nV
            [col, mk] = vstyle(G, v);
            plot(ax, [2 3] + off4(v), squeeze(PTS(v, c, mi(2:3), 1)), '-', 'Color', col, 'LineWidth', 0.8);
            plot_pt(ax, (1:3)' + off4(v), squeeze(PTS(v, c, mi, 1)), squeeze(PTS(v, c, mi, 2)), squeeze(PTS(v, c, mi, 3)), col, mk);
        end
        yline(ax, (90 - G.perp) / 90, 'k:'); ylim(ax, [0 1]); xlim(ax, [0.5 3.5]);
        set(ax, 'XTick', 1:3, 'XTickLabel', {'En-face \Delta\phi', '3-D, lower bound', '3-D, upper bound'});
        ylabel(ax, sprintf('Fraction of samples > %g°', G.perp)); title(ax, sprintf('%s: perpendicular, 2-D vs 3-D', G.clsLab{c}));
    end
    title(tl, {'Fiber inclination \alpha from retardance (\alpha = acos\surd(ret / ret_{ref})) vs the structure inclination', ...
        'Fiber tilt direction unknown: the 3-D angle lies between the two bounds. Retardance also falls with myelin loss, dispersion and depth.'});
    save_fig(f, G.outDir, 'Fig15_fiber_alpha');
end

function m = alpha_metrics(X, K, G)
    m = nan(8, 1); a = X.valid_alpha; n = nnz(a);
    if n >= G.minRows
        aS = X.alphaS(a); aF = X.alphaF(a); da = X.dalpha(a);
        m(1:3) = [median(aF); median(aS); median(da)];
        if K > 0
            nl = zeros(K, 1); for k = 1:K, nl(k) = median(abs(aS - aF(randperm(n)))); end
            m(4) = mean(nl) - m(3);
        end
        m(5) = corr(aS, aF, 'type', 'Spearman');
    end
    d = X.valid_dphi & X.inplane_ok; if nnz(d) >= G.minRows, m(6) = mean(X.dphi(d) > G.perp); end
    g = a & X.valid_dphi & isfinite(X.gamma_min);
    if nnz(g) >= G.minRows, m(7:8) = [mean(X.gamma_min(g) > G.perp); mean(X.gamma_max(g) > G.perp)]; end
end

% ---- 12. MRI scale ----

function an_mri(T, TLS, G)
    nV = numel(G.VOL); Tv = max(1, round(G.prm.tileUm / G.prm.vox)); MT = table(); R = table();
    M = {'agreement','chance_agreement','spearman_tile_vs_micro','frac_tile_perp','frac_micro_perp','median_R_tile', ...
         'median_partial_volume'};
    for v = 1:nV
        TL = TLS(TLS.vol == v, :); if height(TL) == 0, continue; end
        for c = 1:2
            Y = T(T.vol == v & T.cls == c, :); if height(Y) == 0, continue; end
            [ut, ~, gt] = unique(Y.tile); nU = numel(ut);
            u = [Y.ax1 Y.ax2 Y.ax3];
            [e1, cohT, nAx] = weighted_axis(gt, u, Y.n_vox, Y.valid_axis, nU, G.tileMinSamples);
            thT = acosd(min(1, abs(e1(:, 3)))); thT(any(~isfinite(e1), 2)) = NaN;
            phT = rad2deg(display_to_conv(atan2(-e1(:, 1), e1(:, 2)), G.prm.zeroAxis, G.prm.ccw));
            m = Y.valid_dphi & Y.inplane_ok;
            md = accumarray(gt(m), Y.dphi(m), [nU 1], @median, NaN); nm = accumarray(gt(m), 1, [nU 1]);
            pvx = accumarray(gt, Y.n_vox, [nU 1]);
            [tf, loc] = ismember(ut, TL.tile);
            k = find(tf & nAx >= G.tileMinSamples & nm >= G.tileMinSamples & thT >= G.shade);
            if numel(k) < 3, continue; end
            L = loc(k); dT = axial_diff_deg(TL.thetaF_tile(L), phT(k));
            X = table(repmat(v, numel(k), 1), repmat(c, numel(k), 1), ut(k), TL.block(L), TL.ti(L), TL.tj(L), TL.tk(L), ...
                TL.wm_fraction(L), TL.R_tile(L), thT(k), phT(k), cohT(k), TL.thetaF_tile(L), dT, md(k), nm(k), ...
                pvx(k) ./ (TL.wm_fraction(L) * Tv^3), ...
                'VariableNames', {'vol','cls','tile','block','ti','tj','tk','wm_fraction','R_tile','theta_tile', ...
                'phi_tile','axis_coh_tile','phiF_tile','dphi_tile','micro_median_dphi','n_micro','partial_volume'});
            X.cls_tile = geom_class(X.dphi_tile, G); X.cls_micro = geom_class(X.micro_median_dphi, G);
            MT = [MT; X]; %#ok<AGROW>
            if height(X) < G.minRows, continue; end
            [pt, lo, hi] = boot_metrics(X, @(Z) mri_metrics(Z, G), G.nBootSmall);
            R = [R; table(repmat(string(G.VOL(v).sub), numel(M), 1), repmat(string(G.VOL(v).reg), numel(M), 1), ...
                repmat(string(G.clsLab{c}), numel(M), 1), repmat(height(X), numel(M), 1), string(M(:)), pt, lo, hi, ...
                'VariableNames', {'subject','region','class','n_tiles','metric','pt','lo','hi'})]; %#ok<AGROW>
        end
    end
    writetable(MT, fullfile(G.outDir, 'mri_tiles.csv')); writetable(R, fullfile(G.outDir, 'mri_scale.csv'));
    if height(MT) == 0, warning('mri_scale: no tile passed the criteria.'); return; end
    f = figure('Color', 'w', 'Position', [40 40 1400 760]);
    tl = tiledlayout(f, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact'); off4 = linspace(-0.24, 0.24, nV);
    for c = 1:2
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off'); h = gobjects(nV, 1);
        for v = 1:nV
            [col, mk] = vstyle(G, v); X = MT(MT.vol == v & MT.cls == c, :); if height(X) == 0, continue; end
            h(v) = scatter(ax, X.micro_median_dphi, X.dphi_tile, 14, col, mk, 'filled', 'MarkerFaceAlpha', 0.45);
        end
        plot(ax, [0 90], [0 90], 'k:'); axis(ax, 'square'); xlim(ax, [0 90]); ylim(ax, [0 90]);
        xlabel(ax, 'Median microscopic \Delta\phi of the tile''s samples (deg)');
        ylabel(ax, sprintf('%g mm tile \\Delta\\phi (deg)', G.prm.tileUm / 1000)); title(ax, G.clsLab{c});
        if c == 1, legend(ax, h(isgraphics(h)), {G.VOL(isgraphics(h)).name}, 'Location', 'best', 'Box', 'off'); end
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
        for v = 1:nV
            [col, mk] = vstyle(G, v);
            r = R(R.subject == G.VOL(v).sub & R.region == G.VOL(v).reg & R.class == G.clsLab{c}, :);
            if height(r) == 0, continue; end
            a = r(r.metric == "agreement", :); ch = r.pt(r.metric == "chance_agreement");
            plot_pt(ax, v, 100 * a.pt, 100 * a.lo, 100 * a.hi, col, mk);
            plot(ax, v + [-0.2 0.2], 100 * ch * [1 1], 'k-', 'LineWidth', 2);
        end
        set(ax, 'XTick', 1:nV, 'XTickLabel', arrayfun(@(v) sprintf('%s\\newline%s', G.VOL(v).sub, regname(G.VOL(v).reg)), ...
            1:nV, 'UniformOutput', false)); xlim(ax, [0.5 nV + 0.5]); ylim(ax, [0 100]);
        ylabel(ax, '% of tiles: tile class = microscopic class'); title(ax, sprintf('%s: agreement (dash: chance)', G.clsLab{c}));
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
        for v = 1:nV
            [col, ~, ls] = vstyle(G, v); X = MT(MT.vol == v & MT.cls == c, :); if height(X) == 0, continue; end
            rr = sort(X.R_tile); plot(ax, rr, (1:numel(rr)) / numel(rr), 'Color', col, 'LineStyle', ls, 'LineWidth', 1.5);
        end
        xlim(ax, [0 1]); xlabel(ax, 'Tile optic-axis coherence R (1 = one direction)'); ylabel(ax, 'Cumulative fraction of tiles');
        title(ax, sprintf('%s: fiber dispersion within 1 mm', G.clsLab{c}));
    end
    title(tl, {sprintf(['MRI scale: %g mm tiles. Structure axis = tensor of the tile''s sample axes (weight: voxels); ' ...
        'fiber direction = circular mean of all its optic-axis voxels'], G.prm.tileUm / 1000), ...
        sprintf('Classes: > %g° perpendicular, < %g° parallel; tiles with structure \\theta \\geq %g°', G.perp, G.par, G.shade)});
    save_fig(f, G.outDir, 'Fig16_mri_scale');
end

function m = mri_metrics(X, G)
    m = nan(7, 1); ok = isfinite(X.cls_tile) & isfinite(X.cls_micro); if nnz(ok) < 3, return; end
    m(1) = mean(X.cls_tile(ok) == X.cls_micro(ok));
    pt = histcounts(X.cls_tile(ok), 0.5:1:3.5, 'Normalization', 'probability');
    pm = histcounts(X.cls_micro(ok), 0.5:1:3.5, 'Normalization', 'probability'); m(2) = sum(pt .* pm);
    m(3) = corr(X.dphi_tile(ok), X.micro_median_dphi(ok), 'type', 'Spearman');
    m(4) = mean(X.dphi_tile(ok) > G.perp); m(5) = mean(X.micro_median_dphi(ok) > G.perp);
    m(6) = median(X.R_tile); m(7) = median(X.partial_volume);
end

function c = geom_class(d, G)
    % 1 = perpendicular, 2 = oblique, 3 = parallel
    c = 2 * ones(size(d)); c(d > G.perp) = 1; c(d < G.par) = 3; c(~isfinite(d)) = NaN;
end

% ---- compute-side: agreement stacks and fiber ODFs ----

function info = write_agreement_stack(file, L, cval, steep, sz, off, tis, wm, clsVol, c, prm)
    % multipage indexed TIFF, one page per WM section (cropped grid, not rotated). Codes: 0 outside, 1 GM, 2 WM,
    % 3 this class, 4 the other class, 5 shell of a steep sample (theta < cut-off), 6-255 cos(2 dphi) from -1 to +1
    info = struct('file', file, 'z', [], 'montZ', [], 'mont', {{}}, 'prof', table());
    zw = find(squeeze(any(any(wm, 1), 2)))'; if isempty(zw), return; end
    cmap = agreement_cmap();
    n12 = sz(1) * sz(2); zL = floor((L - 1) / n12) + 1; pL = L - (zL - 1) * n12;
    code = zeros(numel(L), 1, 'uint8');
    ok = isfinite(cval) & ~steep; code(ok) = uint8(6 + round((cval(ok) + 1) / 2 * 249));
    code(isfinite(cval) & steep) = 5;
    [zS, o] = sort(zL); pS = pL(o); cS = code(o); vS = cval(o); okS = ok(o); clear zL pL code
    cnt = accumarray(zS, 1, [sz(3) 1]); st = cumsum([1; cnt(1:end-1)]);
    if isfile(file), delete(file); end
    montZ = zw(unique(round(linspace(1, numel(zw), min(prm.nMontage, numel(zw))))));
    prof = nan(numel(zw), 2); mont = {};
    for i = 1:numel(zw)
        z = zw(i);
        img = zeros(sz(1), sz(2), 'uint8'); t0 = tis(:, :, z); w0 = wm(:, :, z); cz = clsVol(:, :, z);
        img(t0 & ~w0) = 1; img(w0) = 2; img(cz > 0 & cz ~= c) = 4; img(cz == c) = 3;
        if cnt(z) > 0
            k = st(z):st(z) + cnt(z) - 1; m = cS(k) > 0;
            img(pS(k(m))) = cS(k(m));
            vv = vS(k(okS(k))); prof(i, :) = [mean(vv), numel(vv)];
        end
        if i == 1
            imwrite(img, cmap, file, 'Compression', 'deflate');
        else
            imwrite(img, cmap, file, 'WriteMode', 'append', 'Compression', 'deflate');
        end
        if ismember(z, montZ), mont{end+1} = img; end %#ok<AGROW>
    end
    info.z = zw(:) + off(3); info.montZ = montZ(:) + off(3); info.mont = mont;
    info.prof = table(info.z, prof(:, 1), prof(:, 2), 'VariableNames', {'z','mean_cos2dphi','n_vox'});
    writetable(table((1:numel(zw))', info.z, 'VariableNames', {'page','z'}), strrep(file, '.tif', '_pages.csv'));
end

function cm = agreement_cmap()
    % rows 1-6: outside, GM, WM, this class, other class, steep-sample shell; rows 7-256: cos(2 dphi) -1 (red,
    % perpendicular) ... +1 (blue, parallel)
    d = flipud(div_map(501)); d = d(round(linspace(1, size(d, 1), 250)), :);
    cm = [1 1 1; 0.78 0.78 0.78; 0.93 0.93 0.93; 0.10 0.10 0.10; 0.45 0.45 0.45; 0.65 0.65 0.65; d];
end

function O = odf_fibers(elig, th, tis, wm, clsVol, off, sz, szFull, prm)
    % optic-axis azimuth histogram per tile (odfTileUm) x slab (odfSlabUm) on the full-volume grid, and one
    % background section per slab (middle section, odfBaseUm pixels; 0 outside, 1 GM, 2 WM, 3 vessel, 4 EPVS)
    Tu = max(1, round(prm.odfTileUm / prm.vox)); Su = max(1, round(prm.odfSlabUm / prm.vox)); nb = prm.odfBins;
    dims = [ceil(szFull(1:2) / Tu), ceil(szFull(3) / Su)]; nT = dims(1) * dims(2);
    ds = max(1, round(prm.odfBaseUm / prm.vox));
    H = zeros(nT * dims(3), nb, 'single'); base = cell(dims(3), 1);
    slab = ceil(((1:sz(3)) + off(3)) / Su);
    for s = unique(slab)
        zz = find(slab == s); tt = cell(numel(zz), 1); bb = tt;
        for j = 1:numel(zz)
            z = zz(j); e = find(elig(:, :, z)); if isempty(e), continue; end
            [i1, i2] = ind2sub(sz(1:2), e); a = th(:, :, z);
            tt{j} = sub2ind(dims(1:2), ceil((i1 + off(1)) / Tu), ceil((i2 + off(2)) / Tu));
            bb{j} = min(nb, floor(mod(double(a(e)), 180) / (180 / nb)) + 1);
        end
        tt = vertcat(tt{:}); bb = vertcat(bb{:});
        if ~isempty(tt), H((s - 1) * nT + (1:nT), :) = accumarray([tt bb], 1, [nT nb]); end
        zm = zz(ceil(numel(zz) / 2));
        if any(any(wm(:, :, zm)))
            B = zeros(sz(1), sz(2), 'uint8'); B(tis(:, :, zm) & ~wm(:, :, zm)) = 1; B(wm(:, :, zm)) = 2;
            cz = clsVol(:, :, zm); B(cz == 1) = 3; B(cz == 2) = 4;
            base{s} = B(1:ds:end, 1:ds:end);
        end
    end
    O = struct('Tu', Tu, 'Su', Su, 'nb', nb, 'dims', dims, 'H', H, 'base', {base}, 'ds', ds, 'off', off, 'vox', prm.vox);
end

% ---- 13. width classes ----

% ---- vessel trees: skeleton graph, trunk path, branch generation ----

function [Q, TR, QT] = vessel_trees(vm, qSub, prm)
    % Skeleton graph of the vessel mask vm (cropped volume). Per connected tree: candidate trunk = the path between
    % two end points with the largest sum of length x diameter (loops broken first by a maximum-diameter spanning
    % tree); every other edge is a branch with generation = number of junctions from the trunk. Whether a tree
    % really has a trunk (length / diameter thresholds) is decided at the analysis stage (tb_class).
    % Q: per query voxel (rows of qSub, cropped subscripts): tree id, on the candidate trunk, generation, distance
    % (um) to the skeleton voxel it took its label from. TR: one row per tree. QT: en-face QC slab.
    vox = prm.vox; sz = size(vm); if numel(sz) < 3, sz(3) = 1; end
    nq = size(qSub, 1); tS = tic;
    Q = struct('tree', zeros(nq, 1), 'trunk', false(nq, 1), 'gen', nan(nq, 1), 'dist', nan(nq, 1));
    TR = table(); QT = [];
    ks = find(bwskel(vm)); nK = numel(ks);
    if nK == 0 || nq == 0, return; end
    Dw = bwdist(~vm); kd = max((2 * double(Dw(ks)) - 1) * vox, vox); clear Dw      % local diameter (um)
    [k1, k2, k3] = ind2sub(sz, ks);

    % 26-neighbour pairs of skeleton voxels (13 half-offsets: each pair once)
    id = zeros(sz, 'uint32'); id(ks) = 1:nK;
    [o1, o2, o3] = ndgrid(-1:1, -1:1, -1:1); O = [o1(:) o2(:) o3(:)]; O = O(15:27, :);
    P = cell(13, 1);
    for j = 1:13
        n1 = k1 + O(j, 1); n2 = k2 + O(j, 2); n3 = k3 + O(j, 3);
        in = find(n1 >= 1 & n1 <= sz(1) & n2 >= 1 & n2 <= sz(2) & n3 >= 1 & n3 <= sz(3));
        nb = double(id(sub2ind(sz, n1(in), n2(in), n3(in))));
        h = nb > 0; P{j} = [in(h), nb(h)];
    end
    clear id
    E = vertcat(P{:}); clear P
    deg = accumarray([E(:, 1); E(:, 2)], 1, [nK 1]);

    % nodes = clusters of voxels with != 2 neighbours (end points, junctions); edges = runs of 2-neighbour voxels
    isN = deg ~= 2;
    nodeOf = comp_ids(E, isN, nK); edgeOf = comp_ids(E, ~isN, nK);
    nN = max([nodeOf; 0]); nE = max([edgeOf; 0]);
    A = E(xor(isN(E(:, 1)), isN(E(:, 2))), :); sw = isN(A(:, 1)); A(sw, :) = A(sw, [2 1]);   % [edge voxel, node voxel]
    EN = unique([edgeOf(A(:, 1)), nodeOf(A(:, 2))], 'rows'); clear A E
    a = accumarray(EN(:, 1), EN(:, 2), [nE 1], @min, 0); b = accumarray(EN(:, 1), EN(:, 2), [nE 1], @max, 0);
    % a = b > 0: self-loop; a = b = 0: closed ring without nodes
    ev = vox_lists(edgeOf, nE); nv = vox_lists(nodeOf, nN);
    alive = true(nE, 1); nAlive = true(nN, 1);

    % merge pass-through nodes, prune short terminal spurs (surface roughness), merge again
    [a, b, ev, alive, nAlive] = contract_deg2(a, b, ev, alive, nAlive, nv);
    len = cellfun(@numel, ev) * vox + vox; dia = cellfun(@(v) median(kd(v)), ev);
    [alive, nAlive, nPr] = prune_spurs(a, b, alive, nAlive, len, dia, prm.treeSpurUm);
    [a, b, ev, alive, nAlive] = contract_deg2(a, b, ev, alive, nAlive, nv);
    % isolated nodes (a blob with a one-voxel skeleton): their own single-edge tree
    dN = node_deg(a, b, alive, nN); iso = find(nAlive & dN == 0);
    ev = [ev; nv(iso)]; a = [a; zeros(numel(iso), 1)]; b = [b; zeros(numel(iso), 1)]; alive = [alive; true(numel(iso), 1)];
    nAlive(iso) = false; nE = numel(ev);
    len = cellfun(@numel, ev) * vox + vox; dia = cellfun(@(v) median(kd(v)), ev);

    % maximum-diameter spanning forest (one edge per node pair: the widest; other parallel edges and self-loops
    % stay as branches)
    k = find(alive & a > 0 & a ~= b);
    s = min(a(k), b(k)); t = max(a(k), b(k));
    [~, o] = sort(dia(k), 'descend'); k = k(o); s = s(o); t = t(o);
    [~, iu] = unique([s t], 'rows', 'stable'); kt = k(iu); s = s(iu); t = t(iu);
    Gn = graph(s, t, 1 ./ dia(kt), nN);
    Tf = minspantree(Gn, 'Type', 'forest');
    treeE = kt(findedge(Gn, Tf.Edges.EndNodes(:, 1), Tf.Edges.EndNodes(:, 2)));
    comp = conncomp(Tf)';
    Tw = graph(a(treeE), b(treeE), (1:numel(treeE))', nN);          % weight = index into treeE
    wE = len(treeE) .* dia(treeE);

    trunk = false(nE, 1); gen = nan(nE, 1); nodeDn = nan(nN, 1);
    if ~isempty(treeE)
        cT = comp(a(treeE)); byC = accumarray(cT, (1:numel(treeE))', [max(comp) 1], @(v) {v});
        for c = unique(cT)'
            ix = byC{c};
            if numel(ix) == 1
                e = treeE(ix); trunk(e) = true; gen(e) = 0; nodeDn([a(e) b(e)]) = 0; continue
            end
            u = tree_sweep(Tw, a(treeE(ix(1))), wE);                     % double sweep: farthest from any node,
            [v, nodes, loc, eix] = tree_sweep(Tw, u, wE);               % then farthest from that end
            onT = false(numel(nodes), 1); onT(1) = true;
            i = find(nodes == v, 1);
            while i > 1, onT(i) = true; trunk(treeE(eix(i - 1))) = true; i = loc(i - 1); end
            dn = zeros(numel(nodes), 1);
            for i = 1:numel(eix)
                ch = i + 1;
                if onT(ch), dn(ch) = 0; else, dn(ch) = dn(loc(i)) + 1; end
                gen(treeE(eix(i))) = dn(ch) * ~trunk(treeE(eix(i)));
            end
            nodeDn(nodes) = dn;
        end
    end
    % non-tree edges: parallel edges and self-loops (branches), rings and isolated nodes (own trees)
    nt = alive & isnan(gen) & a > 0;
    gen(nt) = max(1, max(nodeDn(a(nt)), nodeDn(b(nt))) + (a(nt) == b(nt))); gen(nt & isnan(gen)) = 1;
    own = alive & a == 0; trunk(own) = true; gen(own) = 0;
    tree = zeros(nE, 1); tree(alive & a > 0) = comp(a(alive & a > 0));
    tree(own) = max([comp; 0]) + (1:nnz(own))';
    [ut, ~, tc] = unique(tree(alive)); tree(alive) = tc; nT = numel(ut);   % compact ids 1..nT

    % seed labels on the skeleton: edge voxels -> their edge; node voxels -> the incident edge of lowest generation
    seedE = zeros(nK, 1);
    for e = find(alive)', seedE(ev{e}) = e; end
    ka = find(alive & a > 0);
    NE = sortrows([a(ka) ka gen(ka); b(ka) ka gen(ka)], [1 3]);
    [~, first] = unique(NE(:, 1), 'first'); NE = NE(first, :);
    for r = 1:size(NE, 1)
        if nAlive(NE(r, 1)), seedE(nv{NE(r, 1)}) = NE(r, 2); end
    end

    % trees
    eA = find(alive);
    tL = accumarray(tree(eA), len(eA), [nT 1]); tTL = accumarray(tree(eA), len(eA) .* trunk(eA), [nT 1]);
    nEd = accumarray(tree(eA), 1, [nT 1]); mxG = accumarray(tree(eA), gen(eA), [nT 1], @max, 0);
    sv = find(seedE > 0); if isempty(sv), TR = table(); return; end
    sE = seedE(sv); tv = trunk(sE);
    tD = accumarray(tree(sE(tv)), kd(sv(tv)), [nT 1], @median, NaN);
    dN = node_deg(a, b, alive, nN); nl = find(nAlive & dN > 0); nt_ = zeros(nN, 1);
    for e = ka', nt_([a(e) b(e)]) = tree(e); end
    nJ = accumarray(nt_(nl(dN(nl) >= 3)), 1, [nT 1]); nEnd = accumarray(nt_(nl(dN(nl) == 1)), 1, [nT 1]);
    TR = table((1:nT)', nEd, nJ, nEnd, tL, tTL, tD, mxG, 'VariableNames', {'tree_id','n_edges','n_junctions', ...
        'n_endpoints','len_um','trunk_len_um','trunk_diam_um','max_generation'});

    % query voxels -> nearest labelled skeleton voxel
    [ix, dq] = knnsearch([k1(sv) k2(sv) k3(sv)], double(qSub));
    eq = sE(ix);
    Q.tree = tree(eq); Q.trunk = trunk(eq); Q.gen = gen(eq); Q.dist = dq * vox;

    % QC: en-face slab with the most skeleton
    nz = max(1, round(prm.treeQcSlabUm / vox));
    cz = movsum(accumarray(k3(sv), 1, [sz(3) 1]), nz); [~, zc] = max(cz);
    zr = max(1, zc - floor(nz / 2)):min(sz(3), zc - floor(nz / 2) + nz - 1);
    inZ = k3(sv) >= zr(1) & k3(sv) <= zr(end);
    QT = struct('seg', any(vm(:, :, zr), 3), 'z', zr, ...
        'sk', [k1(sv(inZ)) k2(sv(inZ)) tree(sE(inZ)) trunk(sE(inZ)) gen(sE(inZ))]);
    fprintf('  vessel trees: %d skeleton voxels, %d trees, %d edges, %d spurs pruned, median map distance %.0f um (%.0f s)\n', ...
        nK, nT, numel(eA), nPr, median(Q.dist), toc(tS));
end

function out = comp_ids(E, sel, nK)
    % connected components (26-neighbour pairs E) among the selected skeleton voxels, ids 1..n (0 elsewhere)
    m = sel(E(:, 1)) & sel(E(:, 2));
    bins = conncomp(graph(E(m, 1), E(m, 2), ones(nnz(m), 1), nK))';
    out = zeros(nK, 1);
    if any(sel), [~, ~, out(sel)] = unique(bins(sel)); end
end

function L = vox_lists(lab, n)
    k = find(lab > 0);
    if n == 0, L = cell(0, 1); return; end
    L = accumarray(lab(k), k, [n 1], @(v) {v});
end

function d = node_deg(a, b, alive, nN)
    k = alive & a > 0;
    d = accumarray([a(k); b(k)], 1, [nN 1]);
end

function inc = node_inc(a, b, alive, nN)
    k = find(alive & a > 0);
    if isempty(k), inc = cell(nN, 1); return; end
    inc = accumarray([a(k); b(k)], [k; k], [nN 1], @(v) {v});
end

function [a, b, ev, alive, nAlive] = contract_deg2(a, b, ev, alive, nAlive, nv)
    % a node with exactly two incident edges is a pass-through (e.g. a voxel corner on a skeleton line): merge
    % the two edges (and the node's voxels) into one. One pass suffices: a merge does not change other degrees.
    nN = numel(nAlive); inc = node_inc(a, b, alive, nN);
    for n = 1:nN
        if ~nAlive(n) || isempty(inc{n}), continue; end
        es = inc{n}; es = es(alive(es));
        if numel(es) ~= 2 || es(1) == es(2), continue; end
        e1 = es(1); e2 = es(2);
        u = a(e1) + b(e1) - n; w = a(e2) + b(e2) - n;
        ev{e1} = [ev{e1}; nv{n}; ev{e2}]; a(e1) = u; b(e1) = w; alive(e2) = false; nAlive(n) = false;
        iw = inc{w}; iw(iw == e2) = e1; inc{w} = iw;
    end
end

function [alive, nAlive, nPr] = prune_spurs(a, b, alive, nAlive, len, dia, spurUm)
    % terminal edge (end point - junction) shorter than max(spurUm, 1.5 x the widest other edge at the junction):
    % removed, shortest first, keeping >= 2 edges at the junction. Single pass (real branches are not eroded).
    nN = numel(nAlive); d = node_deg(a, b, alive, nN); inc = node_inc(a, b, alive, nN); nPr = 0;
    ok = alive & a > 0 & a ~= b;
    term = ok & xor(d(max(a, 1)) == 1, d(max(b, 1)) == 1);
    jn = a; e1 = term & d(max(a, 1)) == 1; jn(e1) = b(e1);
    cand = find(term & d(max(jn, 1)) >= 3);
    if isempty(cand), return; end
    byJ = accumarray(jn(cand), cand, [nN 1], @(v) {v});
    for J = unique(jn(cand))'
        cs = byJ{J}; es = inc{J}; es = unique(es(alive(es)));
        [~, o] = sort(len(cs)); cs = cs(o); dJ = d(J);
        for e = cs'
            if dJ <= 2, break; end
            other = setdiff(es(alive(es)), e); thr = max(spurUm, 1.5 * max([dia(other); 0]));
            if len(e) < thr
                alive(e) = false; nAlive(a(e) + b(e) - J) = false; dJ = dJ - 1; nPr = nPr + 1;
            end
        end
    end
end

function [far, nodes, loc, eix] = tree_sweep(Tw, s, wE)
    % weighted distances from s within its tree (BFS order); far = farthest node; nodes(1) = s, the parent of
    % nodes(i + 1) is nodes(loc(i)) through tree edge eix(i)
    ed = bfsearch(Tw, s, 'edgetonew');
    if isempty(ed), far = s; nodes = s; loc = zeros(0, 1); eix = zeros(0, 1); return; end
    eix = Tw.Edges.Weight(findedge(Tw, ed(:, 1), ed(:, 2)));
    nodes = [s; ed(:, 2)]; [~, loc] = ismember(ed(:, 1), nodes);
    dl = zeros(numel(nodes), 1);
    for i = 1:size(ed, 1), dl(i + 1) = dl(loc(i)) + wE(eix(i)); end
    [~, m] = max(dl); far = nodes(m);
end

function [tb, thrD, elig] = tb_class(T, W, G)
    % trunk (1) / branch (2) per vessel sample; 0 = excluded (sample straddles a trunk-branch junction, or no
    % tree label). A tree has a trunk only if its skeleton length >= trunkMinLen and its trunk path's median
    % diameter >= trunkMinDiam ('width_cut' = the width cut-off); otherwise all its samples are branches.
    thrD = G.trunkMinDiam;
    if ischar(thrD) || isstring(thrD), thrD = W.thr; end
    if ~isfinite(thrD), thrD = 0; warning('tb_class: no width cut-off; trunk diameter not required.'); end
    elig = T.tree_len_um >= G.trunkMinLen & T.tree_trunk_diam_um >= thrD;
    v = T.cls == 1 & isfinite(T.trunk_frac);
    tb = zeros(height(T), 1);
    tb(v & elig & T.trunk_frac >= G.tbPure) = 1;
    tb(v & (~elig | T.trunk_frac <= 1 - G.tbPure)) = 2;
end

function an_trunk(T, TREE, G)
    nV = numel(G.VOL); W = width_cut(T, G); [tb, thrD, elig] = tb_class(T, W, G);
    defn = sprintf(['Trunk = longest wide path of each vessel tree (skeleton graph), in trees \\geq %.0f \\mum long whose ' ...
        'trunk median diameter \\geq %.0f \\mum; samples \\geq %.0f%% on it. Branch: \\leq %.0f%% on it, or any sample ' ...
        'of a smaller tree'], G.trunkMinLen, thrD, 100 * G.tbPure, 100 * (1 - G.tbPure));

    % summary per volume
    S = table();
    for v = 1:nV
        m = T.vol == v & T.cls == 1 & T.valid_axis;
        tr = T.tree_id(m & isfinite(T.tree_id)); te = elig(m & isfinite(T.tree_id));
        S = [S; table(string(G.VOL(v).name), numel(unique(tr)), numel(unique(tr(te))), nnz(m & tb == 1), ...
            nnz(m & tb == 2), nnz(m & tb == 0), median(T.diam_um(m & tb == 1), 'omitnan'), ...
            median(T.diam_um(m & tb == 2), 'omitnan'), median(T.branch_gen(m & tb == 2), 'omitnan'), ...
            median(T.tree_map_um(m), 'omitnan'), 'VariableNames', {'volume','n_trees','n_trees_with_trunk', ...
            'n_trunk_samples','n_branch_samples','n_excluded_junction','median_diam_trunk_um', ...
            'median_diam_branch_um','median_branch_generation','median_map_distance_um'})]; %#ok<AGROW>
    end
    writetable(S, fullfile(G.outDir, 'trunk_branch_summary.csv')); disp(S);

    % violins: trunk vs branch (pooled panel: both subjects, equal weight)
    X = T(tb > 0, :); X.cls = tb(tb > 0);
    o = struct('VOL', G.VOL, 'bw', G.bw, 'nShuffle', G.nShuffle, 'font', G.font, 'sph', [G.sph, '; ', defn], ...
        'outDir', G.outDir, 'clsCol', [0.55 0.08 0.06; 0.95 0.62 0.55], 'clsLab', {{'Trunk', 'Branch'}}, 'pool', true);
    VIO = table();
    o1 = o; o1.var = 'theta'; o1.base = X.valid_axis; o1.keep = o1.base; o1.edges = 0:0.25:90; o1.mode = 'reflect';
    o1.ref = 'sin'; o1.ylab = '\theta (deg)'; o1.ylim = [0 97]; o1.ytick = 0:15:90; o1.shade = G.shade;
    o1.title = 'Vessel trunks vs branches: \theta per sample (dashed: random 3-D orientation)';
    o1.file = 'Fig21_trunk_branch_theta'; VIO = [VIO; violin_figure(X, o1)];
    o2 = o; o2.var = 'phi_struct'; o2.base = X.valid_axis; o2.keep = o2.base & X.inplane_ok; o2.edges = 0:0.5:180;
    o2.mode = 'wrap'; o2.ref = 'uniform'; o2.ylab = '\phi_{struct} (deg, image frame)'; o2.ylim = [0 190]; o2.ytick = 0:30:180;
    o2.shade = []; o2.title = sprintf('Vessel trunks vs branches: \\phi_{struct}, \\theta \\geq %g° (dashed: uniform)', G.shade);
    o2.file = 'Fig22_trunk_branch_phi_struct'; VIO = [VIO; violin_figure(X, o2)];
    o3 = o; o3.var = 'dphi'; o3.base = X.valid_dphi; o3.keep = o3.base & X.inplane_ok; o3.edges = 0:0.25:90;
    o3.mode = 'reflect'; o3.ref = 'null'; o3.ylab = '\Delta\phi to the optic axis (deg)'; o3.ylim = [0 97]; o3.ytick = 0:15:90;
    o3.shade = []; o3.title = sprintf('Vessel trunks vs branches: \\Delta\\phi, \\theta \\geq %g° (dashed: shuffled)', G.shade);
    o3.file = 'Fig23_trunk_branch_dphi'; VIO = [VIO; violin_figure(X, o3)];
    writetable(VIO, fullfile(G.outDir, 'violins_trunk_branch.csv'));

    % QC per volume: en-face slab of the skeleton labels; diameters; branch generations
    for v = 1:min(nV, numel(TREE))
        R = TREE{v}; if isempty(R) || isempty(R.qc), continue; end
        Qc = R.qc; TRv = R.trees; vx = G.prm.vox;
        okT = TRv.len_um >= G.trunkMinLen & TRv.trunk_diam_um >= thrD;
        sk = Qc.sk; isT = sk(:, 4) == 1 & okT(sk(:, 3)); g = sk(:, 5); g(isT) = 0; g(~isT & g == 0) = 1;
        f = figure('Color', 'w', 'Position', [40 40 1500 620]);
        tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
        ax = nexttile(tl, [1 2]);
        x0 = (Qc.off(2) + 0.5) * vx; y0 = (Qc.off(1) + 0.5) * vx;
        image(ax, 'XData', x0 + [0, size(Qc.seg, 2) - 1] * vx, 'YData', y0 + [0, size(Qc.seg, 1) - 1] * vx, ...
            'CData', repmat(1 - 0.18 * double(Qc.seg), 1, 1, 3));
        axis(ax, 'image'); set(ax, 'YDir', 'reverse'); hold(ax, 'on');
        gc = [0.80 0.10 0.05; 0.10 0.35 0.85; 0.20 0.65 0.95; 0.45 0.80 0.30; 0.60 0.60 0.60];
        gl = {'Trunk', 'Branch, generation 1', 'Generation 2', 'Generation 3', 'Generation \geq 4'};
        hh = gobjects(5, 1);
        for q = 5:-1:1
            if q == 5, mq = g >= 4; else, mq = g == q - 1; end
            hh(q) = plot(ax, (Qc.off(2) + sk(mq, 2) - 0.5) * vx, (Qc.off(1) + sk(mq, 1) - 0.5) * vx, '.', ...
                'Color', gc(q, :), 'MarkerSize', 3 + 2 * (q == 1));
        end
        lg = legend(ax, hh, gl, 'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off');
        lg.ItemTokenSize = [10 10];
        xlabel(ax, 'dim 2 (\mum)'); ylabel(ax, 'dim 1 (\mum)');
        title(ax, sprintf('%s: skeleton labels, slab z = %d-%d (%.0f \\mum; grey: vessel segmentation, %s)', ...
            G.VOL(v).name, Qc.off(3) + Qc.z(1), Qc.off(3) + Qc.z(end), numel(Qc.z) * vx, strrep(Qc.src, '_', '\_')), ...
            'FontSize', G.font - 1);
        ax2 = nexttile(tl); hold(ax2, 'on'); box(ax2, 'off');
        m = T.vol == v & T.cls == 1 & T.valid_axis & isfinite(T.diam_um);
        e = log10(10):0.05:log10(max([T.diam_um(m); 40]) * 1.1);
        for q = 1:2
            plot(ax2, (e(1:end-1) + e(2:end)) / 2, histcounts(log10(T.diam_um(m & tb == q)), e, 'Normalization', 'pdf'), ...
                'Color', o.clsCol(q, :), 'LineWidth', 1.6);
        end
        if isfinite(thrD) && thrD > 0, xline(ax2, log10(thrD), 'k--'); end
        tk = [10 20 40 80 160 320 640]; tk = tk(log10(tk) <= e(end));
        set(ax2, 'XTick', log10(tk), 'XTickLabel', arrayfun(@num2str, tk, 'UniformOutput', false));
        xlabel(ax2, 'Sample diameter (\mum, log)'); ylabel(ax2, 'Density');
        gb = T.branch_gen(m & tb == 2); gb = gb(isfinite(gb));
        legend(ax2, {sprintf('Trunk (n = %d)', nnz(m & tb == 1)), sprintf('Branch (n = %d; generation 1: %.0f%%, 2: %.0f%%, \\geq3: %.0f%%)', ...
            nnz(m & tb == 2), 100 * mean(gb <= 1), 100 * mean(gb == 2), 100 * mean(gb >= 3))}, 'Location', 'southoutside', 'Box', 'off');
        title(ax2, {'Diameters (dashed: trunk diameter threshold)', sprintf('%d trees, %d with a trunk', height(TRv), nnz(okT))}, ...
            'FontSize', G.font - 1);
        save_fig(f, G.outDir, sprintf('Fig24_trees_%s_%s', G.VOL(v).sub, G.VOL(v).reg)); close(f);
        writetable(TRv, fullfile(G.outDir, sprintf('trees_%s_%s.csv', G.VOL(v).sub, G.VOL(v).reg)));
    end
end

% ---- QC pieces (FigQC1) and methods figure (FigM1) ----

function F = qc_forced(SR, members, uP, sampOfRow, ids)
    % every voxel of the requested pieces: full-volume subscripts, voxel axis and validity, sample row
    F = struct('piece_id', {}, 'cls', {}, 'sub', {}, 'axis', {}, 'valid', {}, 'sample_row', {}, 'samples', {}, ...
        'shell', {});
    if nargin == 0, return; end
    for id = ids(:)'
        i = find(uP == id, 1); if isempty(i), continue; end
        rr = members{i};
        F(end+1) = struct('piece_id', id, 'cls', max(SR.cls(rr)), 'sub', SR.sub(rr, :), 'axis', SR.axV(rr, :), ...
            'valid', SR.valid(rr), 'sample_row', sampOfRow(rr), 'samples', unique(sampOfRow(rr(sampOfRow(rr) > 0))), ...
            'shell', zeros(0, 5)); %#ok<AGROW>
    end
end

function k = rot_k_disp(sub, reg)
    % in-plane display turn (rot90 k) of vessel_orientation_isosurface.m / export_orient_rgb_tif.m (upright = gyrus up)
    s = lower(strrep(sub, '_', '')); isOcc = contains(lower(reg), 'occ'); k = 0;
    if isOcc && (strcmp(s, 'caa6') || strcmp(s, 'caa22')), k = -1;
    elseif isOcc && strcmp(s, 'caa26'), k = 1; end
end

function D = to_disp(A, k)
    % [dim1 dim2 dim3] (points or directions) -> upright display [X Y Z]: in-plane rot90(k) as the TIFs and
    % renders, X = image column (right), Y = -image row (up), Z = dim3. Same picture as the isosurface renders.
    r = A(:, 1); c = A(:, 2);
    for s = 1:mod(k, 4), [r, c] = deal(-c, r); end
    D = [c, -r, A(:, 3)];
end

function d = oa_dir_native(thDeg, prm)
    % optic-axis angle (orient convention, deg) -> unit en-face direction [dim1 dim2 0]
    tD = conv_to_display(deg2rad(thDeg(:)), prm.zeroAxis, prm.ccw);
    d = [-sin(tD), cos(tD), zeros(numel(tD), 1)];
end

function map = hue_map_common(k, zeroAxis, ccw)
    % as common_hue_map in vessel_orientation_isosurface.m: hue = mod(map(1) * theta / 180 + map(2), 1) gives
    % the shared upright wheel (colorwheel_common.png: vertical = red, horizontal = cyan)
    th0 = 0; if strcmp(zeroAxis, 'dim1'), th0 = -pi/2; end
    sgn = 1; if ~ccw, sgn = -1; end
    map = [sgn, mod(th0 / pi + k / 2 + 0.5, 1)];
end

function C = rgb_dir(ax, ok, k, upright)
    % as dir_rgb in vessel_orientation_isosurface.m: |axis| (dim1, dim2, dim3); invalid -> grey; COLOR_UPRIGHT:
    % R/G swapped for volumes turned 90 deg so that R = vertical, G = horizontal on the upright display
    C = abs(ax) ./ max(vecnorm(ax, 2, 2), eps);
    bad = ~ok(:) | any(~isfinite(ax), 2); C(bad, :) = repmat([0.55 0.55 0.55], nnz(bad), 1);
    if upright && mod(k, 2) == 1, C = C(:, [2 1 3]); end
end

function M = piece_mesh(sub, vox, k)
    % isosurface of the piece (Gaussian sigma 1 voxel, level 0.5, as the isosurface script); vertices in display
    % um; vrow = row of the piece voxel nearest to each vertex
    lo = min(sub, [], 1) - 3; B = sub - lo; bs = max(B, [], 1) + 3;
    li = sub2ind(bs, B(:, 1), B(:, 2), B(:, 3));
    Mk = false(bs); Mk(li) = true; [~, nI] = bwdist(Mk);
    [Fc, Q] = isosurface(imgaussfilt3(single(Mk), 1), 0.5);      % Q = [dim2 dim1 dim3]
    Pv = Q(:, [2 1 3]); Fc = Fc(:, [1 3 2]);
    s = min(max(round(Pv), 1), bs);
    [~, vrow] = ismember(double(nI(sub2ind(bs, s(:, 1), s(:, 2), s(:, 3)))), li);
    M = struct('F', Fc, 'V', to_disp((Pv + lo) * vox, k), 'vrow', max(vrow, 1));
end

function GL = shell_glyphs(shell, Ys, k, cellUm, G)
    % one glyph per cellUm cube of the shell: centroid, doubled-angle mean optic axis, mean cos 2 dphi to each
    % voxel's own sample; 'steep' = most of the cube's voxels belong to samples with theta < shade or no axis
    vox = G.prm.vox;
    GL = struct('P', zeros(0, 3), 'D', zeros(0, 3), 'th', zeros(0, 1), 'agree', zeros(0, 1), 'steep', false(0, 1));
    if isempty(shell), return; end
    [ok, j] = ismember(shell(:, 5), Ys.row_in_vol); shell = shell(ok, :); j = j(ok);
    if isempty(shell), return; end
    phiS = Ys.phi_struct(j); stp = ~(Ys.valid_axis(j) & Ys.theta(j) >= G.shade);
    [~, ~, cid] = unique(floor((shell(:, 1:3) - 1) * vox / cellUm), 'rows');
    n = max(cid);
    cen = [accumarray(cid, shell(:, 1)), accumarray(cid, shell(:, 2)), accumarray(cid, shell(:, 3))] ...
        ./ accumarray(cid, 1);
    t2 = 2 * deg2rad(shell(:, 4));
    thm = mod(rad2deg(atan2(accumarray(cid, sin(t2)), accumarray(cid, cos(t2)))) / 2, 180);
    ag = cosd(2 * (shell(:, 4) - phiS)); ag(~isfinite(ag)) = NaN;
    GL.agree = accumarray(cid, ag, [n 1], @(x) mean(x, 'omitnan'));
    GL.steep = accumarray(cid, double(stp), [n 1]) ./ accumarray(cid, 1) > 0.5;
    GL.P = to_disp(cen * vox, k); GL.D = to_disp(oa_dir_native(thm, G.prm), k); GL.th = thm;
end

function draw_glyphs3(ax, GL, C, halfLen, lw)
    % flat line glyphs (en-face) grouped by colour (C: n x 3)
    if isempty(GL.P), return; end
    [uc, ~, g] = unique(round(C * 50) / 50, 'rows');
    for i = 1:size(uc, 1)
        m = find(g == i); P = GL.P(m, :); D = GL.D(m, :) * halfLen;
        X = [P - D, P + D, nan(numel(m), 3)]';
        plot3(ax, X([1 4 7], :), X([2 5 8], :), X([3 6 9], :), '-', 'Color', uc(i, :), 'LineWidth', lw);
    end
end

function C = glyph_wheel_rgb(th, k, prm)
    hm = hue_map_common(k, prm.zeroAxis, prm.ccw);
    C = hsv2rgb([mod(hm(1) * th(:) / 180 + hm(2), 1), ones(numel(th), 2)]);
end

function C = glyph_agree_rgb(GL)
    cm = agreement_cmap(); d = cm(7:end, :);                     % -1 red (perpendicular) ... +1 blue (parallel)
    a = GL.agree; i = round((min(max(a, -1), 1) + 1) / 2 * (size(d, 1) - 1)) + 1; i(~isfinite(i)) = 1;
    C = d(i, :); C(GL.steep | ~isfinite(a), :) = repmat([0.62 0.62 0.62], nnz(GL.steep | ~isfinite(a)), 1);
end

function draw_sample_axes(ax, Ys, k, vox, SU, lwValid)
    for i = 1:height(Ys)
        a = [Ys.ax1(i) Ys.ax2(i) Ys.ax3(i)]; if ~all(isfinite(a)), continue; end
        c0 = to_disp([Ys.cen_dim1(i) Ys.cen_dim2(i) Ys.cen_dim3(i)] * vox, k); u = to_disp(a, k);
        X = c0 + 0.5 * SU * [-1; 1] * u;
        if Ys.valid_axis(i), st = {'-', 'LineWidth', lwValid}; else, st = {':', 'LineWidth', 1}; end
        plot3(ax, X(:, 1), X(:, 2), X(:, 3), st{:}, 'Color', 'k');
    end
end

function P = arc3(c, a, b, r, n)
    % arc of radius r around c from unit vector a to unit vector b (slerp)
    a = a(:)' / norm(a); b = b(:)' / norm(b); w = acos(max(-1, min(1, dot(a, b))));
    t = linspace(0, 1, n)';
    if w < 1e-6, P = c + r * repmat(a, n, 1); return; end
    P = c + r * (sin((1 - t) * w) * a + sin(t * w) * b) / sin(w);
end

function cyl(ax, p0, u, len, rad, col, alpha)
    % translucent cylinder of length len along unit u centred at p0
    u = u(:)' / norm(u); n1 = null(u); [tt, zz] = meshgrid(linspace(0, 2 * pi, 40), linspace(-len / 2, len / 2, 2));
    X = p0(1) + zz * u(1) + rad * (cos(tt) * n1(1, 1) + sin(tt) * n1(1, 2));
    Y = p0(2) + zz * u(2) + rad * (cos(tt) * n1(2, 1) + sin(tt) * n1(2, 2));
    Z = p0(3) + zz * u(3) + rad * (cos(tt) * n1(3, 1) + sin(tt) * n1(3, 2));
    surf(ax, X, Y, Z, 'FaceColor', col, 'EdgeColor', 'none', 'FaceAlpha', alpha);
end

function d = cam_dir_tilt(tilt)
    % unit vector from the target toward the camera: down through the section (+z side), tilted by 'tilt' deg
    % about the horizontal (x) axis toward -y, so with up = +y the gyrus stays at the top of the screen
    d = [0, -sind(tilt), cosd(tilt)];
end

function [rt, up] = cam_basis(d, upHint)
    % screen right / up unit vectors for a camera at direction d (target -> camera) with the up hint
    d = d(:)' / norm(d); up = upHint(:)' - dot(upHint, d) * d; up = up / norm(up); rt = cross(up, d);
end

function set_cam(ax, d, upHint, V)
    % orthographic camera on the data V (n x 3) from direction d with screen-up along upHint
    lo = min(V, [], 1); hi = max(V, [], 1); c = (lo + hi) / 2; R = max(norm(hi - lo), eps);
    set(ax, 'Projection', 'orthographic', 'CameraTarget', c, 'CameraPosition', c + 20 * R * d(:)' / norm(d), ...
        'CameraUpVector', upHint(:)');
end

function L = silhouette3(V, d, upHint, alphaR)
    % dashed-outline polylines: boundary of the mesh vertices projected on the screen plane of camera d (alpha
    % shape, holes filled), as 3-D vertex chains (they fall exactly on the outline from this camera only)
    L = {};
    [rt, up] = cam_basis(d, upHint); P = [V * rt', V * up'];
    if size(P, 1) < 4, return; end
    shp = alphaShape(P(:, 1), P(:, 2), alphaR, 'HoleThreshold', 1e15);
    bf = boundaryFacets(shp); if isempty(bf), return; end
    iv = knnsearch(P, shp.Points);                               % alpha-shape points -> mesh vertices
    g = graph(bf(:, 1), bf(:, 2)); cc = conncomp(g);
    for c = unique(cc(unique(bf(:))))
        nd = find(cc == c); if numel(nd) < 3, continue; end
        o = dfsearch(g, nd(1)); o = [o(:); o(1)];
        L{end+1} = V(iv(o), :); %#ok<AGROW>
    end
end

function finish3(ax, d, Vall, barUm, xyLab)
    % equal axes, no box; camera d with the gyrus (+y) up; scale bar along x; x / y / z arrows in a corner
    if nargin < 5, xyLab = {'x', 'y (gyrus)', 'z'}; end
    axis(ax, 'equal'); axis(ax, 'off'); hold(ax, 'on');
    lo = min(Vall, [], 1); hi = max(Vall, [], 1); pad = 0.06 * max(hi - lo);
    xlim(ax, [lo(1) hi(1)] + pad * [-1 1]); ylim(ax, [lo(2) hi(2)] + pad * [-1 1]); zlim(ax, [lo(3) hi(3)] + pad * [-1 1]);
    set_cam(ax, d, [0 1 0], [lo - pad; hi + pad]);
    L = 0.14 * max(hi(1:2) - lo(1:2)); p0 = [lo(1) - pad * 0.5, lo(2) - pad * 0.5, hi(3)];
    E = eye(3); col = [0.35 0.35 0.35];
    for i = 1:3
        q = p0 + L * E(i, :);
        plot3(ax, [p0(1) q(1)], [p0(2) q(2)], [p0(3) q(3)], '-', 'Color', col, 'LineWidth', 1.4);
        text(ax, q(1) + 0.12 * L * E(i, 1), q(2) + 0.12 * L * E(i, 2), q(3) + 0.12 * L * E(i, 3), xyLab{i}, ...
            'FontSize', 8, 'Color', col);
    end
    if barUm > 0
        plot3(ax, p0(1) + L * 1.6 + [0 barUm], p0(2) * [1 1], p0(3) * [1 1], 'k-', 'LineWidth', 3);
        text(ax, p0(1) + L * 1.6 + barUm / 2, p0(2), p0(3), sprintf('%g \\mum', barUm), 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'top', 'FontSize', 8);
    end
end

function qc_pieces_figure(Y, QC, G)
    % FigQC1: one row per QC piece, camera down through the section (gyrus at the top) tilted QC_TILT_DEG.
    % Left: isosurface coloured by the voxel structure-tensor direction (RGB, upright frame). Middle: sample axes
    % (black), dashed outline, optic-axis glyphs on the colour wheel. Right: translucent 100 um sample sleeves,
    % sample axes, glyphs coloured by cos 2 dphi to their sample.
    FQ = QC.forced; nF = numel(FQ); vox = G.prm.vox; SU = G.prm.sampleUm; VOLq = G.VOL(QC.vol);
    k = rot_k_disp(VOLq.sub, VOLq.reg); cellUm = G.qcGlyphUm; bar = 200; d = cam_dir_tilt(G.qcTilt);
    if mod(k, 2) == 1, dl = {'dim 1', 'dim 2'}; else, dl = {'dim 2', 'dim 1'}; end
    lab = {sprintf('x (%s)', dl{1}), sprintf('y (%s, gyrus)', dl{2}), 'z (dim 3)'};
    f = figure('Color', 'w', 'Position', [30 30 1750 560 * nF + 230]);
    tl = tiledlayout(f, 4 * nF + 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    tile = @(r, c) (r - 1) * 3 + c;
    for q = 1:nF
        P = FQ(q); c = P.cls; nm = sprintf('%s %d', G.clsLab{c}, P.piece_id);
        M = piece_mesh(P.sub, vox, k);
        Ys = Y(ismember(Y.row_in_vol, P.samples), :); Ys = sortrows(Ys, 'sample');
        GL = shell_glyphs(P.shell, Ys, k, cellUm, G); hl = 0.42 * cellUm;
        Vall = [M.V; GL.P];

        % left: structure-tensor direction
        ax = nexttile(tl, tile(4 * (q - 1) + 1, 1), [4 1]); hold(ax, 'on');
        patch(ax, 'Faces', M.F, 'Vertices', M.V, 'FaceVertexCData', rgb_dir(P.axis(M.vrow, :), P.valid(M.vrow), k, G.qcUpright), ...
            'FaceColor', 'interp', 'EdgeColor', 'none', 'FaceLighting', 'gouraud', 'AmbientStrength', 0.5, ...
            'DiffuseStrength', 0.6, 'SpecularStrength', 0.1);
        finish3(ax, d, Vall, bar, lab); camlight(ax, 'headlight');
        title(ax, {sprintf('%s: structure-tensor direction', nm), sprintf('%d voxels, %d samples', size(P.sub, 1), ...
            height(Ys))}, 'FontSize', G.font);

        % middle: sample axes, dashed outline, optic axis on the colour wheel
        ax = nexttile(tl, tile(4 * (q - 1) + 1, 2), [4 1]); hold(ax, 'on');
        draw_glyphs3(ax, GL, glyph_wheel_rgb(GL.th, k, G.prm), hl, 1.3);
        draw_sample_axes(ax, Ys, k, vox, SU, 2.2);
        finish3(ax, d, Vall, bar, lab);
        SL = silhouette3(M.V, d, [0 1 0], 2 * vox);
        for i = 1:numel(SL), plot3(ax, SL{i}(:, 1), SL{i}(:, 2), SL{i}(:, 3), '--', 'Color', 'k', 'LineWidth', 1); end
        title(ax, {sprintf('%s: sample axes, outline (dashed)', nm), sprintf('optic axis in the shell (one glyph per %g \\mum cube)', ...
            cellUm)}, 'FontSize', G.font);

        % right: glass sleeves, axes, agreement
        ax = nexttile(tl, tile(4 * (q - 1) + 1, 3), [4 1]); hold(ax, 'on');
        c1 = G.clsCol(c, :); c2 = 1 - 0.45 * (1 - c1);
        sr = P.sample_row(M.vrow); [~, j] = ismember(sr, Ys.row_in_vol);
        Cv = repmat([0.85 0.85 0.85], numel(sr), 1); par = j > 0 & mod(Ys.sample(max(j, 1)), 2) == 1;
        Cv(j > 0 & par, :) = repmat(c1, nnz(j > 0 & par), 1); Cv(j > 0 & ~par, :) = repmat(c2, nnz(j > 0 & ~par), 1);
        patch(ax, 'Faces', M.F, 'Vertices', M.V, 'FaceVertexCData', Cv, 'FaceColor', 'interp', 'EdgeColor', 'none', ...
            'FaceAlpha', 0.15, 'FaceLighting', 'gouraud', 'AmbientStrength', 0.7, 'DiffuseStrength', 0.4, 'SpecularStrength', 0);
        draw_glyphs3(ax, GL, glyph_agree_rgb(GL), hl, 1.3);
        draw_sample_axes(ax, Ys, k, vox, SU, 2.2);
        finish3(ax, d, Vall, bar, lab); camlight(ax, 'headlight');
        nv = Ys.valid_dphi & Ys.inplane_ok;
        title(ax, {sprintf('%s: %g \\mum sample sleeves (alternating)', nm, SU), sprintf(['glyphs: cos 2\\Delta\\phi to their ' ...
            'sample; median \\Delta\\phi %.0f° (%d samples with \\theta \\geq %g°)'], median(Ys.dphi(nv), 'omitnan'), nnz(nv), G.shade)}, ...
            'FontSize', G.font);
    end
    keys_row(tl, tile(4 * nF + 1, 1), k, d, G);
    title(tl, {sprintf('%s: QC sampling, viewed down through the section with the gyrus at the top, tilted %g°', ...
        G.VOL(QC.vol).name, G.qcTilt), ['Glyphs: optic axis averaged over the shell voxels the samples used (\leq 100 \mum, ' ...
        'WM, above the retardance floor), drawn flat (in-plane only). Black: sample axis (dotted: invalid)']}, 'FontSize', G.font);
    save_fig(f, G.outDir, 'FigQC1_example_pieces');
end

function wheel_key(ax, fs, ttl)
    % shared upright wheel (colorwheel_common): hue = mod(phi / 180 + 0.5, 1), phi CCW from x; y (gyrus) = red
    n = 241; [cc, rr] = meshgrid(1:n, 1:n); c0 = (n + 1) / 2;
    xx = (cc - c0) / (n / 2); yy = (rr - c0) / (n / 2); rad = hypot(xx, yy);
    img = hsv2rgb(cat(3, mod(atan2(yy, xx) / pi + 0.5, 1), ones(n), ones(n)));
    image(ax, 'XData', [-1 1], 'YData', [-1 1], 'CData', img, 'AlphaData', double(rad <= 1 & rad >= 0.4));
    hold(ax, 'on'); axis(ax, 'image'); axis(ax, 'off'); set(ax, 'YDir', 'normal');
    text(ax, 0, 1.08, 'y (gyrus)', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', fs - 2);
    text(ax, 1.08, 0, 'x', 'HorizontalAlignment', 'left', 'FontSize', fs - 2);
    xlim(ax, [-1.35 1.35]); ylim(ax, [-1.1 1.35]);
    if nargin > 2, title(ax, ttl, 'FontSize', fs - 1); end
end

function keys_row(tl, t1, k, d, G)
    % colour keys under the three columns: RGB direction sphere (same camera), optic-axis wheel, cos 2 dphi bar
    ax = nexttile(tl, t1); [x, y, z] = sphere(80); hold(ax, 'on');
    if G.qcUpright || mod(k, 2) == 0, C = cat(3, abs(y), abs(x), abs(z)); else, C = cat(3, abs(x), abs(y), abs(z)); end
    surf(ax, x, y, z, C, 'EdgeColor', 'none'); axis(ax, 'equal'); axis(ax, 'off');
    E = 1.45 * eye(3); L = {'x (G)', 'y, gyrus (R)', 'z (B)'};
    for i = 1:3
        plot3(ax, [0 E(i, 1)], [0 E(i, 2)], [0 E(i, 3)], 'k-', 'LineWidth', 1);
        text(ax, 1.1 * E(i, 1), 1.1 * E(i, 2), 1.1 * E(i, 3), L{i}, 'FontSize', G.font - 2);
    end
    set_cam(ax, d, [0 1 0], [-1.6 -1.6 -1.6; 1.6 1.6 1.6]); camlight(ax, 'headlight'); lighting(ax, 'gouraud');
    title(ax, {'Structure direction: R = |y|, G = |x|, B = |z|', 'grey: tube coherence < 0.5'}, 'FontSize', G.font - 1);
    ax = nexttile(tl, t1 + 1);
    wheel_key(ax, G.font, {'Optic axis (en-face) on the shared wheel', 'y (gyrus) = red, x = cyan'});
    ax = nexttile(tl, t1 + 2); cm = agreement_cmap(); dm = cm(7:end, :); hold(ax, 'on');
    image(ax, 'XData', [-1 1], 'YData', [0 1], 'CData', reshape(dm, 1, [], 3));
    patch(ax, [1.15 1.4 1.4 1.15], [0 0 1 1], [0.62 0.62 0.62], 'EdgeColor', 'none');
    text(ax, -1, -0.15, {'-1', 'perpendicular'}, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', G.font - 2);
    text(ax, 0, -0.15, {'0', '(45°)'}, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', G.font - 2);
    text(ax, 1, -0.15, {'+1', 'parallel'}, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', G.font - 2);
    text(ax, 1.275, -0.15, {'', '\theta < 45°'}, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', G.font - 2);
    axis(ax, 'off'); xlim(ax, [-1.2 1.9]); ylim(ax, [-1.2 1.6]); pbaspect(ax, [3.5 1 1]);
    title(ax, 'cos 2\Delta\phi: optic axis vs its sample axis', 'FontSize', G.font - 1);
end

function F = footprint(u, n1, len, r, t)
    % en-face (x, y) outline of a cylinder segment (axis u, radius r, length len, centred at 0): convex hull of
    % its two end circles projected along z
    E = [];
    for sgn = [-1 1]
        E = [E; sgn * len / 2 * u + r * (cos(t) * n1(:, 1)' + sin(t) * n1(:, 2)')]; %#ok<AGROW>
    end
    h = convhull(E(:, 1), E(:, 2)); F = E(h, 1:2);
end

function phi_arc(ax, zb, pu, r, col, fs)
    % arc in the en-face plane (height zb) from x to the projection direction pu, labelled phi
    A = arc3([0 0 zb], [1 0 0], pu, r, 40);
    plot3(ax, A(:, 1), A(:, 2), A(:, 3), '-', 'Color', 'w', 'LineWidth', 4.5);
    plot3(ax, A(:, 1), A(:, 2), A(:, 3), '-', 'Color', col, 'LineWidth', 2.2);
    m = A(20, :) - [0 0 zb]; m = m / norm(m);
    text(ax, 1.3 * r * m(1), 1.3 * r * m(2), zb, '\phi', 'Color', col, 'FontSize', fs + 3, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center');
end

function an_methods(G)
    % FigM1 (schematic, display frame: x horizontal, y toward the gyrus, z through-plane; example theta = 55 deg):
    % (a) theta as seen side-on, with sin(theta) = en-face length and the 45 deg cut-off below; (b) one sample's
    % shell and its in-plane optic axis, same camera as (a); (c) that sample projected en face over all depths,
    % gyrus up as in the stacks: shell footprint, every glyph, phi_oa = their doubled-angle mean (green), the
    % sample axis projection (black) and dphi.
    fs = G.font; th = 55; ph = 35; rV = 0.13; rS = 0.45; sL = 1.0;     % sL: one sample's length
    oa = 50;                                                        % fibres near-parallel to the vessel, as in the data
    zb = -0.85;                                                     % en-face plane drawn below the sample
    u = [sind(th) * cosd(ph), sind(th) * sind(ph), cosd(th)]; pu = [cosd(ph) sind(ph) 0]; o = [cosd(oa) sind(oa) 0];
    red = [0.80 0.20 0.15]; green = [0.10 0.50 0.25]; blue = [0.10 0.30 0.80]; purple = [0.55 0.10 0.55];
    hue = @(a) hsv2rgb([mod(a(:) / 180 + 0.5, 1), ones(numel(a), 2)]);
    rs = RandStream('mt19937ar', 'Seed', 5);
    % one sample's shell: optic-axis glyphs at random positions through the whole sleeve segment (all depths)
    n1 = null(u); nG = 150; s_ = (rand(rs, nG, 1) - 0.5) * sL; rr_ = rV + 0.03 + (rS - rV - 0.03) * sqrt(rand(rs, nG, 1));
    tt_ = 2 * pi * rand(rs, nG, 1); Pg = s_ * u + rr_ .* (cos(tt_) * n1(:, 1)' + sin(tt_) * n1(:, 2)');
    ag = oa + 14 * randn(rs, nG, 1); Dg = [cosd(ag) sind(ag) zeros(nG, 1)] * 0.05; Cg = hue(ag);
    f = figure('Color', 'w', 'Position', [30 30 1800 820]);
    tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

    % (a) theta, side-on; sin(theta) below
    ta = tiledlayout(tl, 3, 1, 'TileSpacing', 'compact'); ta.Layout.Tile = 1;
    ax = nexttile(ta, [2 1]); hold(ax, 'on');
    patch(ax, [-1 1 1 -1], [-1 -1 1 1], zb * [1 1 1 1], [0.9 0.9 0.9], 'FaceAlpha', 0.45, 'EdgeColor', [0.7 0.7 0.7]);
    A3 = {[1.1 0 0], [0 1.1 0], [0 0 1.25 - zb]}; L3 = {'x', 'y (toward gyrus)', 'z (through-plane)'};
    for i = 1:3                                                     % frame on the en-face plane, below the sample
        quiver3(ax, 0, 0, zb, A3{i}(1), A3{i}(2), A3{i}(3), 0, 'k', 'LineWidth', 1, 'MaxHeadSize', 0.2);
        text(ax, 1.08 * A3{i}(1), 1.08 * A3{i}(2), zb + 1.03 * A3{i}(3) + 0.04, L3{i}, 'FontSize', fs - 1);
    end
    cyl(ax, [0 0 0], u, 1.8, rV, red, 0.22);
    plot3(ax, [-0.9 0.9] * u(1), [-0.9 0.9] * u(2), [-0.9 0.9] * u(3), 'k-', 'LineWidth', 2.5);
    plot3(ax, [-0.9 0.9] * u(1), [-0.9 0.9] * u(2), zb * [1 1], 'k--', 'LineWidth', 1.4);   % projection onto the plane
    phi_arc(ax, zb, pu, 0.4, blue, fs);                             % phi: azimuth of the projection, from x
    for sg = [-1 1]
        plot3(ax, sg * 0.9 * u(1) * [1 1], sg * 0.9 * u(2) * [1 1], [sg * 0.9 * u(3) zb], ':', 'Color', [0.45 0.45 0.45]);
    end
    Aa = arc3([0 0 0], [0 0 1], u, 0.55, 50); plot3(ax, Aa(:, 1), Aa(:, 2), Aa(:, 3), '-', 'Color', blue, 'LineWidth', 2.5);
    nP = cross([0 0 1], u); nP = nP / norm(nP); mid = Aa(25, :) / norm(Aa(25, :));
    text(ax, 0.68 * mid(1), 0.68 * mid(2), 0.68 * mid(3), sprintf('\\theta = %d°', th), 'Color', blue, 'FontSize', fs + 2, ...
        'FontWeight', 'bold');
    axis(ax, 'equal'); axis(ax, 'off');
    if dot(nP, [0 -1 0]) < 0, nP = -nP; end                       % look at the z-axis plane from the -y side
    camA = nP + 0.45 * [0 0 1];                                     % (a) and (b) share this camera
    set_cam(ax, camA, [0 0 1], [-1.2 -1.2 zb - 0.1; 1.3 1.3 1.35]);
    title(ax, {'(a) Sample axis: \theta = angle from z', '0° = straight through the en-face plane, 90° = in it', ...
        'dashed: the whole axis projected onto the en-face plane (grey); \phi: its azimuth from x'}, 'FontSize', fs);
    ax = nexttile(ta); hold(ax, 'on'); box(ax, 'off');
    patch(ax, [0 45 45 0], [0 0 1.05 1.05], [0.88 0.88 0.88], 'EdgeColor', 'none');
    tq = 0:90; plot(ax, tq, sind(tq), 'k-', 'LineWidth', 1.8);
    plot(ax, th, sind(th), 'o', 'MarkerFaceColor', blue, 'MarkerEdgeColor', 'k', 'MarkerSize', 7);
    text(ax, th + 2, sind(th) - 0.08, sprintf('example (\\theta = %d°)', th), 'Color', blue, 'FontSize', fs - 2);
    text(ax, 22.5, 0.9, {'\theta < 45°: projection short,', '\phi unreliable: excluded'}, 'HorizontalAlignment', 'center', ...
        'FontSize', fs - 2);
    xlabel(ax, '\theta (deg)'); ylabel(ax, {'en-face length', '(sin\theta)'}); xlim(ax, [0 90]); ylim(ax, [0 1.05]);
    set(ax, 'XTick', 0:15:90);

    % (b) the shell around one sample and its in-plane optic axis, same camera as (a); colour wheel below
    tb = tiledlayout(tl, 4, 1, 'TileSpacing', 'compact'); tb.Layout.Tile = 2;
    ax = nexttile(tb, [3 1]); hold(ax, 'on');
    patch(ax, [-1 1 1 -1], [-1 -1 1 1], zb * [1 1 1 1], [0.9 0.9 0.9], 'FaceAlpha', 0.35, 'EdgeColor', [0.7 0.7 0.7]);
    for i = 1:3
        quiver3(ax, 0, 0, zb, A3{i}(1), A3{i}(2), A3{i}(3), 0, 'Color', [0.35 0.35 0.35], 'LineWidth', 1, 'MaxHeadSize', 0.2);
        text(ax, 1.08 * A3{i}(1), 1.08 * A3{i}(2), zb + 1.03 * A3{i}(3) + 0.04, L3{i}, 'FontSize', fs - 1, 'Color', [0.35 0.35 0.35]);
    end
    tt = linspace(0, 2 * pi, 120)'; Fo = footprint(u, n1, sL, rS, tt); Fi = footprint(u, n1, sL, rV, tt);
    patch(ax, Fo(:, 1), Fo(:, 2), zb * ones(size(Fo, 1), 1), [0.75 0.75 0.75], 'FaceAlpha', 0.5, 'EdgeColor', [0.5 0.5 0.5], ...
        'LineStyle', '--');                                         % the shell projected onto the plane (all depths)
    patch(ax, Fi(:, 1), Fi(:, 2), zb * ones(size(Fi, 1), 1), 1 - 0.35 * (1 - red), 'FaceAlpha', 0.6, 'EdgeColor', red);
    plot3(ax, [-0.5 0.5] * sL * u(1), [-0.5 0.5] * sL * u(2), zb * [1 1], 'k--', 'LineWidth', 1.4);
    phi_arc(ax, zb, pu, 0.4, blue, fs);
    for sg = [-1 1]                                                 % drop lines from the sample's ends
        plot3(ax, sg * 0.5 * sL * u(1) * [1 1], sg * 0.5 * sL * u(2) * [1 1], [sg * 0.5 * sL * u(3) zb], ':', 'Color', [0.45 0.45 0.45]);
    end
    cyl(ax, [0 0 0], u, 1.8, rV, red, 0.30);                       % the vessel
    cyl(ax, [0 0 0], u, sL, rS, [0.55 0.55 0.55], 0.14);           % one sample's shell (sleeve segment)
    plot3(ax, [-0.9 0.9] * u(1), [-0.9 0.9] * u(2), [-0.9 0.9] * u(3), 'k-', 'LineWidth', 2.5);
    for i = 1:nG
        plot3(ax, Pg(i, 1) + [-1 1] * Dg(i, 1), Pg(i, 2) + [-1 1] * Dg(i, 2), Pg(i, 3) * [1 1], '-', 'Color', Cg(i, :), 'LineWidth', 1.4);
    end
    axis(ax, 'equal'); axis(ax, 'off');
    set_cam(ax, camA, [0 0 1], [-1.2 -1.2 zb - 0.1; 1.3 1.3 1.35]);
    title(ax, {'(b) The shell of one sample, projected onto the en-face plane (grey)', ['shell: WM voxels \leq 100 \mum from the vessel ' ...
        'whose nearest vessel voxel is in this sample, above the retardance floor'], ['optic axis: in-plane only ' ...
        '(glyphs lie flat), measured at every depth of the shell; all depths are pooled in (c)']}, 'FontSize', fs);
    wheel_key(nexttile(tb), fs, 'glyph colour: optic-axis direction');

    % (c) en-face projection of the whole sample (all depths), gyrus up as in the stacks
    tc = tiledlayout(tl, 4, 1, 'TileSpacing', 'compact'); tc.Layout.Tile = 3;
    ax = nexttile(tc, [3 1]); hold(ax, 'on');
    tt = linspace(0, 2 * pi, 120)';
    foot = @(r) footprint(u, n1, sL, r, tt);                       % en-face outline of a cylinder segment
    Fo = foot(rS); Fi = foot(rV);
    patch(ax, [-1 1 1 -1], [-1 -1 1 1], [0.9 0.9 0.9], 'FaceAlpha', 0.45, 'EdgeColor', [0.7 0.7 0.7]);   % en-face plane
    patch(ax, Fo(:, 1), Fo(:, 2), [0.78 0.78 0.78], 'FaceAlpha', 0.6, 'EdgeColor', [0.5 0.5 0.5], 'LineStyle', '--');
    patch(ax, Fi(:, 1), Fi(:, 2), 1 - 0.35 * (1 - red), 'EdgeColor', red, 'LineWidth', 1.2, 'FaceAlpha', 0.6);
    for i = 1:nG, plot(ax, Pg(i, 1) + [-1 1] * Dg(i, 1), Pg(i, 2) + [-1 1] * Dg(i, 2), '-', 'Color', Cg(i, :), 'LineWidth', 1.4); end
    phiOa = mod(0.5 * atan2d(mean(sind(2 * ag)), mean(cosd(2 * ag))), 180); Roa = hypot(mean(sind(2 * ag)), mean(cosd(2 * ag)));
    o = [cosd(phiOa) sind(phiOa) 0]; dph = axial_diff_deg(phiOa, ph);
    Lo = 1.02; plot(ax, [-1 1] * Lo * o(1), [-1 1] * Lo * o(2), '-', 'Color', green, 'LineWidth', 3.5);
    Ls = 0.5 * sL * sind(th);                                       % the sample axis projected: length ~ sin(theta)
    rA = 0.94;                                                      % dphi arc outside the shell footprint
    plot(ax, [-1 1] * rA * pu(1), [-1 1] * rA * pu(2), 'k:', 'LineWidth', 1.2);       % projection direction, extended
    plot(ax, [-1 1] * Ls * pu(1), [-1 1] * Ls * pu(2), 'k-', 'LineWidth', 3.5);
    Ac = arc3([0 0 0], pu, o, rA, 60);
    plot(ax, Ac(:, 1), Ac(:, 2), '-', 'Color', 'w', 'LineWidth', 5);                  % white halo
    plot(ax, Ac(:, 1), Ac(:, 2), '-', 'Color', purple, 'LineWidth', 2.5);
    mid = Ac(30, 1:2) / norm(Ac(30, 1:2));
    text(ax, 1.1 * rA * mid(1), 1.1 * rA * mid(2), sprintf('\\Delta\\phi = %.0f°', dph), 'Color', purple, 'FontSize', fs + 2, ...
        'FontWeight', 'bold', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
    text(ax, Lo * o(1), Lo * o(2) + 0.05, sprintf('\\phi_{oa} (R = %.2f)', Roa), 'Color', green, 'FontSize', fs, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontWeight', 'bold');
    text(ax, Ls * pu(1) + 0.04, Ls * pu(2) - 0.04, {'sample axis,', 'en-face projection'}, 'FontSize', fs - 2);
    quiver(ax, -0.92, -0.9, 0.22, 0, 0, 'Color', [0.35 0.35 0.35], 'LineWidth', 1.2, 'MaxHeadSize', 0.6);
    quiver(ax, -0.92, -0.9, 0, 0.22, 0, 'Color', [0.35 0.35 0.35], 'LineWidth', 1.2, 'MaxHeadSize', 0.6);
    text(ax, -0.67, -0.9, 'x', 'FontSize', fs - 2); text(ax, -0.92, -0.63, 'y (gyrus)', 'FontSize', fs - 2, 'HorizontalAlignment', 'center');
    axis(ax, 'equal'); axis(ax, 'off'); xlim(ax, [-1.2 1.35]); ylim(ax, [-1.1 1.3]);
    title(ax, {'(c) The same sample projected en face (all depths; gyrus up, as the stacks)', ['grey: shell footprint; ' ...
        'red: vessel; glyphs: every shell voxel''s optic axis'], ['green: \phi_{oa} = doubled-angle mean of all of them; ' ...
        'black: sample axis projection; \Delta\phi folded to 0-90°']}, 'FontSize', fs);
    wheel_key(nexttile(tc), fs, 'glyph colour: optic-axis direction');
    title(tl, sprintf(['Measuring \\theta and \\Delta\\phi (schematic; frame: x horizontal, y toward the gyrus, z ' ...
        'through-plane; example \\theta = %d°, \\Delta\\phi = %.0f°)'], th, dph), 'FontSize', fs + 2);
    save_fig(f, G.outDir, 'FigM1_theta_dphi_methods');
end

function an_methods_tensor(G)
    % FigM2 (main): (a) synthetic vessel, (b) tensor ellipsoids, (c) recovered axis.
    % FigSM2 (supplementary): (a) tensor ellipsoids, (b) smoothed mask and gradient, (c) integration scale,
    % (d) accuracy against the known tangent. Synthetic vessel: radius 50 um, 20 um voxels, curving x -> y -> z.
    % Steps and settings as vessel_orientation_isosurface.m (vessels): mask -> Gaussian smoothing (sigma_D) ->
    % gradient g -> J = G_sigmaI * (g g') per voxel at sigma_I = 40, 80, 160 um -> axis = eigenvector of the
    % smallest eigenvalue, tube coherence c = (l2 - l1) / (l2 + l1); the scale with the largest c is kept;
    % c < 0.5: no valid axis (grey).
    D = mt_compute(G); fs = G.font;
    f = figure('Color', 'w', 'Position', [30 30 1850 650]);
    tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    mt_mask(nexttile(tl), D, fs, '(a)');
    mt_glyphs(nexttile(tl), D, fs, '(b)');
    mt_axis(tl, 3, D, fs, '(c)');
    title(tl, {'Structure-tensor axis of a vessel (synthetic example; settings as vessel\_orientation\_isosurface.m)', ...
        'Gradient, choice of the integration scale and accuracy: FigSM2. EPVS: FigM3'}, 'FontSize', fs + 1);
    save_fig(f, G.outDir, 'FigM2_structure_tensor_methods');

    f = figure('Color', 'w', 'Position', [30 30 1350 1180]);
    tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    mt_glyphs(nexttile(tl), D, fs, '(a)');
    mt_gradient(nexttile(tl), D, fs, '(b)');
    mt_coherence(nexttile(tl), D, fs, '(c)');
    mt_error(nexttile(tl), D, fs, '(d)');
    title(tl, 'Structure-tensor axis of a vessel: details (synthetic example of FigM2)', 'FontSize', fs + 1);
    save_fig(f, G.outDir, 'FigSM2_structure_tensor_details');
end

function D = mt_compute(G)
    % synthetic vessel of FigM2 / FigSM2 and its structure tensor at three integration scales
    vox = G.prm.vox; sD = 20; sI = [40 80 160]; minCoh = 0.5; rad = 2.5; n = [96 96 96];
    Pc = [8 22 12; 38 16 13; 58 22 16; 62 44 20; 50 58 30; 56 70 50; 62 80 72; 60 84 88];   % control points
                                                                    % (x y z, voxels): 3.3 mm, tightest bend ~200 um
    np = size(Pc, 1); s = linspace(1, np, 4000);
    C = [spline(1:np, Pc(:, 1)', s)', spline(1:np, Pc(:, 2)', s)', spline(1:np, Pc(:, 3)', s)'];
    T = [gradient(C(:, 1)), gradient(C(:, 2)), gradient(C(:, 3))]; ds = vecnorm(T, 2, 2); T = T ./ ds;
    kap = vecnorm([gradient(T(:, 1)), gradient(T(:, 2)), gradient(T(:, 3))], 2, 2) ./ ds / vox;   % 1/um
    S = [0; cumsum(vecnorm(diff(C), 2, 2))] * vox;                                    % arc length (um)

    % synthetic mask: voxels within rad of the centreline
    li = sub2ind(n, round(C(:, 1)), round(C(:, 2)), round(C(:, 3)));
    Lr = false(n); Lr(li) = true; ptOf = zeros(n, 'uint32'); ptOf(li) = 1:numel(li);
    [Dd, I] = bwdist(Lr); M = Dd <= rad; clear Dd
    vI = find(M); nv = numel(vI); rowOf = zeros(n, 'uint32'); rowOf(vI) = 1:nv;
    Ttrue = T(ptOf(I(vI)), :); clear I

    % structure tensor at three integration scales
    Is = imgaussfilt3(single(M), sD / vox);
    [g2, g1, g3] = gradient(Is); Gc = {g1, g2, g3};                % components along x (dim 1), y, z
    pairs = [1 1; 1 2; 1 3; 2 2; 2 3; 3 3]; nq = numel(sI);
    Jq = zeros(nv, 6, nq); tq = zeros(nv, 3, nq); cq = zeros(nv, nq);
    for q = 1:nq
        for p = 1:6
            Jp = imgaussfilt3(Gc{pairs(p, 1)} .* Gc{pairs(p, 2)}, sI(q) / vox); Jq(:, p, q) = Jp(vI);
        end
        [tq(:, :, q), cq(:, q)] = eig_small(Jq(:, :, q));
    end
    [coh, qb] = max(cq, [], 2);
    t = zeros(nv, 3); for q = 1:nq, m = qb == q; t(m, :) = tq(m, :, q); end

    % display surface (as the isosurface script: Gaussian sigma 1 voxel, level 0.5), vertex -> nearest voxel
    [Fs, Vum, vr] = mt_surface(M, rowOf, vox);
    kk = unique(round(linspace(1, numel(S), 160))); cr = double(rowOf(li(kk))); kk = kk(cr > 0); cr = cr(cr > 0);

    D = struct('vox', vox, 'sD', sD, 'sI', sI, 'nq', nq, 'minCoh', minCoh, 'rad', rad, 'n', n, 'C', C, 'T', T, ...
        'S', S, 'Rc', 1 ./ max(kap, eps), 'bendUm', 400, 'li', li, 'M', M, 'nv', nv, 'rowOf', rowOf, 'Ttrue', Ttrue, ...
        'Is', Is, 'g1', g1, 'g2', g2, 'Jq', Jq, 'tq', tq, 'cq', cq, 'qb', qb, 'coh', coh, 't', t, 'ok', coh >= minCoh, ...
        'err', acosd(min(1, abs(sum(t .* Ttrue, 2)))), 'Fs', Fs, 'Vum', Vum, 'vr', vr, 'kk', kk, 'cr', cr, ...
        'vw', [-38 24]);
end

function [t, c, lam] = eig_small(Jv)
    % per row of [J11 J12 J13 J22 J23 J33]: eigenvector of the smallest eigenvalue, tube coherence
    % c = (l2 - l1) / (l2 + l1), eigenvalues ascending; rows without gradient energy get c = 0
    n = size(Jv, 1); t = nan(n, 3); c = zeros(n, 1); lam = zeros(n, 3);
    for i = 1:n
        J = [Jv(i, 1) Jv(i, 2) Jv(i, 3); Jv(i, 2) Jv(i, 4) Jv(i, 5); Jv(i, 3) Jv(i, 5) Jv(i, 6)];
        [Ve, Le] = eig(J); [l, o] = sort(diag(Le), 'ascend');
        t(i, :) = Ve(:, o(1))'; lam(i, :) = l'; c(i) = (l(2) - l(1)) / (l(2) + l(1) + eps);
    end
    e = sum(lam, 2); c(e < 1e-6 * max([e; eps])) = 0;
end

function [Fs, Vum, vr] = mt_surface(M, rowOf, vox)
    % isosurface (Gaussian sigma 1 voxel, level 0.5) in um, [dim1 dim2 dim3]; vr = row of the nearest mask voxel
    n = size(M); [~, Nm] = bwdist(M);
    [Fs, Vq] = isosurface(imgaussfilt3(single(M), 1), 0.5); Vs = Vq(:, [2 1 3]); Fs = Fs(:, [1 3 2]);
    sv = min(max(round(Vs), 1), n); vr = double(rowOf(Nm(sub2ind(n, sv(:, 1), sv(:, 2), sv(:, 3))))); vr = max(vr, 1);
    Vum = Vs * vox;
end

function C = mt_rgb(tt, okk)
    % RGB = |y|, |x|, |z| (as the isosurface renders); invalid -> grey
    C = setrows(abs(tt(:, [2 1 3])) ./ max(vecnorm(tt, 2, 2), eps), ~okk, [0.55 0.55 0.55]);
end

function mt_mask(ax, D, fs, lbl)
    hold(ax, 'on');
    patch(ax, 'Faces', D.Fs, 'Vertices', D.Vum, 'FaceColor', [0.75 0.75 0.75], 'EdgeColor', 'none', 'FaceAlpha', 0.55, ...
        'FaceLighting', 'gouraud');
    Cum = D.C * D.vox; plot3(ax, Cum(:, 1), Cum(:, 2), Cum(:, 3), 'k-', 'LineWidth', 1.5);
    frame3(ax, D.vw, D.n * D.vox, fs); camlight(ax, 'headlight');
    title(ax, {[lbl ' Synthetic vessel mask'], sprintf('radius %g \\mum, %g \\mum voxels', D.rad * D.vox, D.vox), ...
        'centreline (black) turns x \rightarrow y \rightarrow z; its tangent = true axis'}, 'FontSize', fs);
end

function mt_gradient(ax, D, fs, lbl)
    % smoothed mask and gradient in the cross-section where the vessel runs along z
    hold(ax, 'on'); vox = D.vox; n = D.n; C = D.C; T = D.T;
    mid = round(numel(D.S) * 0.55):numel(D.S); [~, k0] = max(abs(T(mid, 3))); k0 = mid(k0);
    z0 = round(C(k0, 3)); c0 = round(C(k0, 1:2)); w = 9; xr = max(1, c0(1) - w):min(n(1), c0(1) + w);
    yr = max(1, c0(2) - w):min(n(2), c0(2) + w);
    imagesc(ax, xr * vox, yr * vox, D.Is(xr, yr, z0)'); colormap(ax, gray); set(ax, 'YDir', 'normal'); axis(ax, 'image');
    contour(ax, xr * vox, yr * vox, double(D.M(xr, yr, z0))', [0.5 0.5], 'r-', 'LineWidth', 1.2);
    [xq, yq] = ndgrid(xr, yr); gx = D.g1(xr, yr, z0); gy = D.g2(xr, yr, z0); gm = hypot(gx, gy); keep = gm > 0.1 * max(gm(:));
    quiver(ax, xq(keep) * vox, yq(keep) * vox, gx(keep), gy(keep), 1.2, 'Color', [0.1 0.6 0.95], 'LineWidth', 1);
    plot(ax, C(k0, 1) * vox, C(k0, 2) * vox, 'kx', 'MarkerSize', 10, 'LineWidth', 2);
    xlabel(ax, 'x (\mum)'); ylabel(ax, 'y (\mum)');
    title(ax, {sprintf('%s Smoothed mask (\\sigma_D = %g \\mum) and gradient g', lbl, D.sD), sprintf(['cross-section at ' ...
        'z = %d \\mum; red: mask edge'], z0 * vox), 'g points across the wall, never along the axis (\times)'}, 'FontSize', fs);
end

function mt_glyphs(ax, D, fs, lbl)
    % tensor ellipsoids along the vessel: semi-axes along the eigenvectors, lengths proportional to the eigenvalues
    hold(ax, 'on'); vox = D.vox;
    patch(ax, 'Faces', D.Fs, 'Vertices', D.Vum, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'none', 'FaceAlpha', 0.18);
    [xs, ys, zs] = sphere(24); U = [xs(:) ys(:) zs(:)]';
    for k = round(linspace(0.06, 0.96, 9) * numel(D.S))
        r = double(D.rowOf(D.li(k))); if r == 0, continue; end
        J = reshape(D.Jq(r, [1 2 3 2 4 5 3 5 6], D.qb(r)), 3, 3); [Ve, Le] = eig(J); [l, o] = sort(diag(Le)); Ve = Ve(:, o);
        a = 3.2 * D.rad * vox * (0.12 + 0.88 * l / max(l(3), eps));
        Pe = Ve * diag(a) * U; c = D.C(k, :) * vox;
        surf(ax, reshape(Pe(1, :), size(xs)) + c(1), reshape(Pe(2, :), size(xs)) + c(2), reshape(Pe(3, :), size(xs)) + c(3), ...
            'FaceColor', mt_rgb(Ve(:, 1)', true), 'EdgeColor', 'none', 'FaceAlpha', 0.85, 'FaceLighting', 'gouraud');
        e = 3 * D.rad * vox * Ve(:, 1)';
        plot3(ax, c(1) + [-1 1] * e(1), c(2) + [-1 1] * e(2), c(3) + [-1 1] * e(3), 'k-', 'LineWidth', 2);
    end
    frame3(ax, D.vw, D.n * vox, fs); camlight(ax, 'headlight');
    title(ax, {[lbl ' Tensor J = G_{\sigma_I} * (g g^T) as ellipsoids'], ['semi-axes \propto eigenvalues: flat discs, ' ...
        '\lambda_1 << \lambda_2 \approx \lambda_3'], 'axis = eigenvector of \lambda_1 (black); colour: its direction'}, 'FontSize', fs);
end

function mt_coherence(ax, D, fs, lbl)
    hold(ax, 'on'); box(ax, 'off'); cs = lines(D.nq); S = D.S; kk = D.kk; cr = D.cr;
    bend_bands(ax, S, D.Rc, D.bendUm, [0 1.02]);
    hd = gobjects(D.nq + 2, 1);
    for q = 1:D.nq, hd(q) = plot(ax, S(kk), D.cq(cr, q), '-', 'Color', cs(q, :), 'LineWidth', 1.6); end
    hd(D.nq + 1) = plot(ax, S(kk), D.coh(cr), 'k--', 'LineWidth', 1.4);
    hd(D.nq + 2) = plot(ax, S(kk([1 end])), D.minCoh * [1 1], ':', 'Color', [0.4 0.4 0.4]);
    ylabel(ax, 'tube coherence c = (\lambda_2 - \lambda_1) / (\lambda_2 + \lambda_1)'); ylim(ax, [0 1.02]);
    xlim(ax, [0 S(end)]); xlabel(ax, 'distance along the centreline (\mum)');
    legend(ax, hd, [arrayfun(@(x) sprintf('\\sigma_I = %g \\mum', x), D.sI, 'UniformOutput', false), {'kept (max c)', ...
        'c = 0.5'}], 'Location', 'southwest', 'Box', 'off', 'FontSize', fs - 2);
    title(ax, {[lbl ' Integration scale, chosen per voxel'], sprintf(['centreline voxels; grey: bends (radius of ' ...
        'curvature < %d \\mum)'], D.bendUm), 'large \sigma_I averages across bends; the largest c is kept'}, 'FontSize', fs);
end

function mt_axis(tl, tileIdx, D, fs, lbl)
    % recovered axis on the surface, with the RGB key beside it
    te = tiledlayout(tl, 1, 4, 'TileSpacing', 'none', 'Padding', 'none'); te.Layout.Tile = tileIdx;
    ax = nexttile(te, [1 3]); hold(ax, 'on');
    patch(ax, 'Faces', D.Fs, 'Vertices', D.Vum, 'FaceVertexCData', mt_rgb(D.t(D.vr, :), D.ok(D.vr)), 'FaceColor', 'interp', ...
        'EdgeColor', 'none', 'FaceLighting', 'gouraud', 'AmbientStrength', 0.5, 'DiffuseStrength', 0.6);
    frame3(ax, D.vw, D.n * D.vox, fs); camlight(ax, 'headlight');
    title(ax, {[lbl ' Recovered axis at every voxel'], 'RGB = |y|, |x|, |z| (as the isosurface renders)', ...
        sprintf('grey: c < %g', D.minCoh)}, 'FontSize', fs);
    rgb_key(nexttile(te), D.vw, fs);
end

function rgb_key(ax, vw, fs)
    [x, y, z] = sphere(60); surf(ax, x, y, z, cat(3, abs(y), abs(x), abs(z)), 'EdgeColor', 'none'); hold(ax, 'on');
    E = 1.45 * eye(3); Lb = {'x (G)', 'y, gyrus (R)', 'z (B)'}; HA = {'left', 'left', 'center'}; VA = {'top', 'bottom', 'bottom'};
    for i = 1:3
        plot3(ax, [0 E(i, 1)], [0 E(i, 2)], [0 E(i, 3)], 'k-');
        text(ax, 1.08 * E(i, 1), 1.08 * E(i, 2), 1.08 * E(i, 3), Lb{i}, 'FontSize', fs - 2, ...
            'HorizontalAlignment', HA{i}, 'VerticalAlignment', VA{i});
    end
    axis(ax, 'equal'); axis(ax, 'off'); xlim(ax, [-1.9 1.9]); ylim(ax, [-1.9 1.9]); zlim(ax, [-1.9 1.9]);
    view(ax, vw); camlight(ax, 'headlight'); lighting(ax, 'gouraud');
    title(ax, 'colour key', 'FontSize', fs - 1, 'FontWeight', 'normal');
end

function mt_error(ax, D, fs, lbl)
    hold(ax, 'on'); box(ax, 'off'); cs = lines(D.nq); S = D.S; kk = D.kk; cr = D.cr; err = D.err;
    yMax = max(10, ceil(prctile(err(cr), 98) / 5) * 5); bend_bands(ax, S, D.Rc, D.bendUm, [0 yMax]);
    hf = gobjects(D.nq + 1, 1); hf(1) = plot(ax, S(kk), err(cr), 'k-', 'LineWidth', 1.6);
    for q = 1:D.nq
        hf(q + 1) = plot(ax, S(kk), acosd(min(1, abs(sum(D.tq(cr, :, q) .* D.Ttrue(cr, :), 2)))), ':', ...
            'Color', cs(q, :), 'LineWidth', 1.2);
    end
    ylabel(ax, 'angle to the true tangent (deg)'); xlabel(ax, 'distance along the centreline (\mum)');
    xlim(ax, [0 S(end)]); ylim(ax, [0 yMax]);
    legend(ax, hf, [{'kept scale'}, arrayfun(@(x) sprintf('\\sigma_I = %g \\mum only', x), D.sI, 'UniformOutput', false)], ...
        'Location', 'northwest', 'Box', 'off', 'FontSize', fs - 2);
    title(ax, {[lbl ' Accuracy against the known tangent'], sprintf(['all %d voxels: median %.1f°, 95th pct %.1f°; ' ...
        '%.0f%% with c \\geq %g'], D.nv, median(err), prctile(err, 95), 100 * mean(D.ok), D.minCoh), ['centreline voxels; grey: ' ...
        'bends; error peaks at the cut ends']}, 'FontSize', fs);
end

function an_methods_epvs(G)
    % FigM3: the EPVS axis. The EPVS annotation is a filled tube (vessel lumen + enlarged space) with an irregular
    % wall. Synthetic EPVS: radius 60 -> 120 um along the path, a one-sided bulge (+140 um) and wall irregularity
    % (EPVS_ROUGHNESS, smooth random field), around a 25 um vessel; same curve shape as FigM2, scaled up.
    % Compared: (1) vessel settings: voxelwise tensor at sigma_I = 40, 80, 160 um, largest coherence kept;
    % (2) centreline: skeleton of the mask, local radius r = distance to the wall at each skeleton voxel,
    % J = G_{alpha r} * (g g') evaluated there (sigma_I quantised to 20 um, at least 40 um), and every EPVS voxel
    % takes the axis of its nearest skeleton voxel, so each cross-section shares one axis.
    vox = G.prm.vox; fs = G.font; sD = 20; sI = [40 80 160]; minCoh = 0.5; alpha = G.epvsAlpha; rough = G.epvsRough;
    rVes = 25; n = [112 112 112]; sigStep = 20; vw = [-38 24];
    Pc = [12 26 14; 46 20 16; 70 28 22; 78 52 28; 66 70 40; 72 84 62; 78 94 84; 76 98 100];
    np = size(Pc, 1); s = linspace(1, np, 5000);
    C = [spline(1:np, Pc(:, 1)', s)', spline(1:np, Pc(:, 2)', s)', spline(1:np, Pc(:, 3)', s)'];
    T = [gradient(C(:, 1)), gradient(C(:, 2)), gradient(C(:, 3))]; T = T ./ vecnorm(T, 2, 2);
    S = [0; cumsum(vecnorm(diff(C), 2, 2))] * vox; u = S / S(end);
    bulge = 70 * exp(-((u - 0.45) / 0.08) .^ 2);

    % mask: radius around the nearest centreline point, bulge on one side, irregular wall
    li = sub2ind(n, round(C(:, 1)), round(C(:, 2)), round(C(:, 3)));
    Lr = false(n); Lr(li) = true; ptOf = zeros(n, 'uint32'); ptOf(li) = 1:numel(li);
    [Dc, Ic] = bwdist(Lr); p = double(ptOf(Ic)); clear Ic
    N1 = cross(T, repmat([0 0 1], size(T, 1), 1), 2); badN = vecnorm(N1, 2, 2) < 0.2;
    N1(badN, :) = cross(T(badN, :), repmat([1 0 0], nnz(badN), 1), 2); N1 = N1 ./ vecnorm(N1, 2, 2); N2 = cross(T, N1, 2);
    [X1, X2, X3] = ndgrid(1:n(1), 1:n(2), 1:n(3));
    O1 = X1(:) - C(p(:), 1); O2 = X2(:) - C(p(:), 2); O3 = X3(:) - C(p(:), 3); clear X1 X2 X3
    ang = reshape(atan2(O1 .* N2(p(:), 1) + O2 .* N2(p(:), 2) + O3 .* N2(p(:), 3), ...
        O1 .* N1(p(:), 1) + O2 .* N1(p(:), 2) + O3 .* N1(p(:), 3)), n); clear O1 O2 O3
    R = 60 + 60 * u(p) + 2 * bulge(p) .* max(cos(ang), 0) .^ 2; clear ang
    rs = RandStream('mt19937ar', 'Seed', 3);
    Z = imgaussfilt3(randn(rs, n), 3); Z = Z / std(Z(:)); R = R .* (1 + rough * Z); clear Z
    Dum = double(Dc) * vox; clear Dc
    M = imfill(Dum <= R, 'holes'); CCm = bwconncomp(M, 26); [~, big] = max(cellfun(@numel, CCm.PixelIdxList));
    M = false(n); M(CCm.PixelIdxList{big}) = true; clear R CCm
    Vm = M & Dum <= rVes;                                           % the vessel inside (display only)
    vI = find(M); nv = numel(vI); rowOf = zeros(n, 'uint32'); rowOf(vI) = 1:nv;
    Ttrue = T(p(vI), :); Sv = S(p(vI));

    % (1) vessel settings, voxelwise
    Is = imgaussfilt3(single(M), sD / vox); [g2, g1, g3] = gradient(Is); Gc = {g1, g2, g3}; clear Is g1 g2 g3
    pairs = [1 1; 1 2; 1 3; 2 2; 2 3; 3 3]; GG = cell(1, 6);
    for k = 1:6, GG{k} = Gc{pairs(k, 1)} .* Gc{pairs(k, 2)}; end; clear Gc
    cV = -inf(nv, 1); tV = nan(nv, 3);
    for q = 1:numel(sI)
        Jv = zeros(nv, 6);
        for k = 1:6, Jp = imgaussfilt3(GG{k}, sI(q) / vox); Jv(:, k) = Jp(vI); end
        [tq, cq] = eig_small(Jv); m = cq > cV; tV(m, :) = tq(m, :); cV(m) = cq(m);
    end
    okV = cV >= minCoh; errV = acosd(min(1, abs(sum(tV .* Ttrue, 2))));

    % (2) centreline: skeleton, sigma_I = alpha x local radius, nearest skeleton voxel
    Din = bwdist(~M); sk = bwskel(M, 'MinBranchLength', 5); ks = find(sk); nk = numel(ks);
    rK = double(Din(ks)) * vox; sq = max(sigStep, round(max(sI(1), alpha * rK) / sigStep) * sigStep);
    Jk = zeros(nk, 6);
    for sv = unique(sq)'
        m = sq == sv;
        for k = 1:6, Jp = imgaussfilt3(GG{k}, sv / vox); Jk(m, k) = Jp(ks(m)); end
    end
    clear GG Jp
    [tK, cK] = eig_small(Jk);
    [~, Isk] = bwdist(sk); kOf = zeros(n, 'uint32'); kOf(ks) = 1:nk; kv = double(kOf(Isk(vI))); clear Isk
    tC = tK(kv, :); okC = cK(kv) >= minCoh; errC = acosd(min(1, abs(sum(tC .* Ttrue, 2))));
    [k1, k2, k3] = ind2sub(n, ks); sK = S(p(ks));

    [Fs, Vum, vr] = mt_surface(M, rowOf, vox);
    [Fv, Vv] = isosurface(imgaussfilt3(single(Vm), 1), 0.5); Vv = Vv(:, [2 1 3]) * vox; Fv = Fv(:, [1 3 2]);
    f = figure('Color', 'w', 'Position', [30 30 1850 1150]);
    tl = tiledlayout(f, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

    % (a) synthetic EPVS
    ax = nexttile(tl); hold(ax, 'on');
    patch(ax, 'Faces', Fs, 'Vertices', Vum, 'FaceColor', [0.55 0.70 0.90], 'EdgeColor', 'none', 'FaceAlpha', 0.35, ...
        'FaceLighting', 'gouraud');
    patch(ax, 'Faces', Fv, 'Vertices', Vv, 'FaceColor', [0.80 0.20 0.15], 'EdgeColor', 'none', 'FaceLighting', 'gouraud');
    plot3(ax, C(:, 1) * vox, C(:, 2) * vox, C(:, 3) * vox, 'k-', 'LineWidth', 1.2);
    frame3(ax, vw, n * vox, fs); camlight(ax, 'headlight');
    title(ax, {'(a) Synthetic EPVS (blue) around a vessel (red)', sprintf(['filled tube as the annotation (lumen + ' ...
        'enlarged space); radius 60-120 \\mum, one-sided bulge, irregular wall (SD %.0f%%)'], 100 * rough), ...
        'black: true centreline; its tangent = true axis'}, 'FontSize', fs);

    % (b) cross-section at the bulge: per-voxel error of the vessel settings
    ax = nexttile(tl); hold(ax, 'on');
    [~, k0] = max(bulge); t0 = T(k0, :); Nb = null(t0); c0 = C(k0, :); w = 11;
    [aa, bb] = ndgrid(-w:0.5:w); P = c0 + aa(:) * Nb(:, 1)' + bb(:) * Nb(:, 2)';
    smp = @(V) reshape(interp3(V, P(:, 2), P(:, 1), P(:, 3), 'nearest', NaN), size(aa));
    Ev = nan(n); Ev(vI) = errV; Ov = zeros(n); Ov(vI) = double(okV);
    Es = smp(Ev); Os = smp(Ov); Ms = smp(double(M)); Vs_ = smp(double(Vm));
    xa = aa(:, 1) * vox; ya = bb(1, :) * vox;
    imagesc(ax, xa, ya, Es', 'AlphaData', double(isfinite(Es') & Os' > 0)); set(ax, 'YDir', 'normal', 'Color', 'w');
    colormap(ax, parula); caxis(ax, [0 45]); cb = colorbar(ax); cb.Label.String = 'axis error (deg), vessel settings';
    image(ax, xa, ya, repmat(reshape([0.6 0.6 0.6], 1, 1, 3), numel(ya), numel(xa)), 'AlphaData', 0.9 * double(Ms' > 0 & Os' == 0));
    contour(ax, xa, ya, Ms', [0.5 0.5], 'k-', 'LineWidth', 1.2);
    contour(ax, xa, ya, Vs_', [0.5 0.5], 'r-', 'LineWidth', 1);
    axis(ax, 'image'); xlabel(ax, '\mum'); ylabel(ax, '\mum');
    inSec = abs(Sv - S(k0)) <= vox;
    title(ax, {sprintf('(b) Cross-section at the bulge, perpendicular to the true axis'), sprintf(['vessel settings: ' ...
        'median error %.0f° (grey: c < %g, %.0f%% of the section)'], median(errV(inSec & okV)), minCoh, ...
        100 * mean(~okV(inSec))), sprintf('centreline: one axis for the whole section, error %.0f°', median(errC(inSec)))}, ...
        'FontSize', fs);

    % (c) centreline tensors
    ax = nexttile(tl); hold(ax, 'on');
    patch(ax, 'Faces', Fs, 'Vertices', Vum, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'none', 'FaceAlpha', 0.15);
    plot3(ax, k1 * vox, k2 * vox, k3 * vox, '.', 'Color', [0.3 0.3 0.3], 'MarkerSize', 4);
    [xs, ys, zs] = sphere(24); U = [xs(:) ys(:) zs(:)]';
    [~, ord] = sort(sK); pick = ord(unique(round(linspace(0.06, 0.96, 9) * nk)));
    for i = pick(:)'
        J = reshape(Jk(i, [1 2 3 2 4 5 3 5 6]), 3, 3); [Ve, Le] = eig(J); [l, o] = sort(diag(Le)); Ve = Ve(:, o);
        a = 1.1 * rK(i) * (0.12 + 0.88 * l / max(l(3), eps)); Pe = Ve * diag(a) * U; c = [k1(i) k2(i) k3(i)] * vox;
        surf(ax, reshape(Pe(1, :), size(xs)) + c(1), reshape(Pe(2, :), size(xs)) + c(2), reshape(Pe(3, :), size(xs)) + c(3), ...
            'FaceColor', mt_rgb(Ve(:, 1)', cK(i) >= minCoh), 'EdgeColor', 'none', 'FaceAlpha', 0.85, 'FaceLighting', 'gouraud');
        e = 1.3 * rK(i) * Ve(:, 1)';
        plot3(ax, c(1) + [-1 1] * e(1), c(2) + [-1 1] * e(2), c(3) + [-1 1] * e(3), 'k-', 'LineWidth', 2);
    end
    frame3(ax, vw, n * vox, fs); camlight(ax, 'headlight');
    title(ax, {'(c) Centreline tensor: one per skeleton voxel (dots)', sprintf(['\\sigma_I = %g \\times local radius ' ...
        '(distance to the wall), so the window spans the whole cross-section'], alpha), ...
        'ellipsoid size \propto local radius; black: axis'}, 'FontSize', fs);

    % (d) vessel settings on the surface; (e) centreline axis on the surface
    ax = nexttile(tl); hold(ax, 'on');
    patch(ax, 'Faces', Fs, 'Vertices', Vum, 'FaceVertexCData', mt_rgb(tV(vr, :), okV(vr)), 'FaceColor', 'interp', ...
        'EdgeColor', 'none', 'FaceLighting', 'gouraud', 'AmbientStrength', 0.5, 'DiffuseStrength', 0.6);
    frame3(ax, vw, n * vox, fs); camlight(ax, 'headlight');
    title(ax, {'(d) Vessel settings: axis at every voxel', sprintf(['\\sigma_I = %s \\mum, largest c kept; ' ...
        'grey: c < %g'], strjoin(arrayfun(@num2str, sI, 'UniformOutput', false), ', '), minCoh), ...
        'RGB = |y|, |x|, |z|'}, 'FontSize', fs);
    te = tiledlayout(tl, 1, 4, 'TileSpacing', 'none', 'Padding', 'none'); te.Layout.Tile = 5;
    ax = nexttile(te, [1 3]); hold(ax, 'on');
    patch(ax, 'Faces', Fs, 'Vertices', Vum, 'FaceVertexCData', mt_rgb(tC(vr, :), okC(vr)), 'FaceColor', 'interp', ...
        'EdgeColor', 'none', 'FaceLighting', 'gouraud', 'AmbientStrength', 0.5, 'DiffuseStrength', 0.6);
    frame3(ax, vw, n * vox, fs); camlight(ax, 'headlight');
    title(ax, {'(e) Centreline: each voxel takes the axis', 'of its nearest skeleton voxel', ...
        sprintf('grey: c < %g at that skeleton voxel', minCoh)}, 'FontSize', fs);
    rgb_key(nexttile(te), vw, fs);

    % (f) accuracy along the path, and the local radius
    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
    eb = 0:50:ceil(S(end) / 50) * 50; bc = (eb(1:end-1) + eb(2:end)) / 2; bi = discretize(Sv, eb);
    mV = accumarray(bi(okV), errV(okV), [numel(bc) 1], @median, NaN);
    mC = accumarray(bi(okC), errC(okC), [numel(bc) 1], @median, NaN);
    yyaxis(ax, 'left');
    h1 = plot(ax, bc, mV, '-', 'Color', [0.85 0.45 0.10], 'LineWidth', 1.6);
    h2 = plot(ax, bc, mC, '-', 'Color', [0.10 0.35 0.75], 'LineWidth', 1.6);
    ylabel(ax, 'median angle to the true tangent (deg)'); ylim(ax, [0 max(15, ceil(max([mV; mC]) / 5) * 5)]);
    ax.YAxis(1).Color = 'k';
    yyaxis(ax, 'right');
    h3 = plot(ax, sK, rK, '.', 'Color', [0.55 0.55 0.55], 'MarkerSize', 6);
    ylabel(ax, 'local radius at the skeleton (\mum)'); ax.YAxis(2).Color = [0.45 0.45 0.45];
    xlim(ax, [0 S(end)]); xlabel(ax, 'distance along the centreline (\mum)');
    legend(ax, [h1 h2 h3], {'vessel settings', 'centreline', 'local radius'}, 'Location', 'northwest', 'Box', 'off', ...
        'FontSize', fs - 2);
    title(ax, {'(f) Accuracy against the known tangent (50 \mum bins, valid voxels)', ...
        sprintf('vessel settings: median %.1f°, 95th pct %.1f°, %.0f%% with c \\geq %g', median(errV(okV)), ...
        prctile(errV(okV), 95), 100 * mean(okV), minCoh), sprintf('centreline: median %.1f°, 95th pct %.1f°, %.0f%% with c \\geq %g', ...
        median(errC(okC)), prctile(errC(okC), 95), 100 * mean(okC), minCoh)}, 'FontSize', fs);

    title(tl, {'Axis of an EPVS (synthetic example)', sprintf(['Vessel settings vs the centreline tensor ' ...
        '(\\sigma_I = %g \\times local radius; set EPVS\\_SIGMA\\_ALPHA to the value of vessel\\_orientation\\_isosurface.m)'], alpha)}, ...
        'FontSize', fs + 1);
    save_fig(f, G.outDir, 'FigM3_epvs_axis_methods');
    writetable(table(nv, mean(okV), median(errV(okV)), prctile(errV(okV), 95), mean(okC), median(errC(okC)), ...
        prctile(errC(okC), 95), alpha, rough, 'VariableNames', {'n_voxels','valid_vessel_settings', ...
        'median_err_vessel_settings','p95_err_vessel_settings','valid_centreline','median_err_centreline', ...
        'p95_err_centreline','alpha','roughness'}), fullfile(G.outDir, 'FigM3_epvs_axis_methods.csv'));
end

function bend_bands(ax, S, Rc, thr, yl)
    % grey bands where the radius of curvature is below thr (um)
    b = Rc(:)' < thr; d = diff([false b false]); i0 = find(d == 1); i1 = find(d == -1) - 1;
    for j = 1:numel(i0)
        patch(ax, S([i0(j) i1(j) i1(j) i0(j)]), yl([1 1 2 2]), [0.9 0.9 0.9], 'EdgeColor', 'none', ...
            'HandleVisibility', 'off');
    end
end

function A = setrows(A, m, v)
    A(m, :) = repmat(v, nnz(m), 1);
end

function frame3(ax, vw, ext, fs)
    % equal axes in um with x / y (toward gyrus) / z labels, oblique view
    axis(ax, 'equal'); grid(ax, 'on'); box(ax, 'off'); view(ax, vw);
    xlim(ax, [0 ext(1)]); ylim(ax, [0 ext(2)]); zlim(ax, [0 ext(3)]);
    xlabel(ax, 'x (\mum)'); ylabel(ax, 'y, toward gyrus (\mum)'); zlabel(ax, 'z, through-plane (\mum)');
    set(ax, 'FontSize', fs - 2);
end

function W = width_cut(T, G)
    % one diameter cut-off for all control volumes (vessel samples with a valid axis): two-component Gaussian
    % mixture on log10 diameter if it beats one component by widthMinDBIC (BIC); cut where the two components are
    % equally likely. Otherwise the median. Diameters come in voxel steps, so they are de-quantised with uniform
    % jitter of +-vox/4 before fitting (the cut-off is applied to the measured diameters).
    m = T.cls == 1 & T.valid_axis & isfinite(T.diam_um) & T.diam_um > 0; d = T.diam_um(m);
    W = struct('thr', NaN, 'ter', [NaN NaN], 'method', "none", 'mu', [NaN NaN], 'sd', [NaN NaN], 'w', [NaN NaN], ...
        'bic', [NaN NaN], 'n', numel(d), 'jitter', G.prm.vox / 4);
    if numel(d) < 50, return; end
    rs = RandStream('mt19937ar', 'Seed', 7);
    x = log10(max(d + (rand(rs, size(d)) - 0.5) * 2 * W.jitter, G.prm.vox / 2));
    if numel(x) > 2e4, x = x(randperm(rs, numel(x), 2e4)); end
    W.ter = prctile(d, [100/3 200/3]);
    opt = statset('MaxIter', 1000); g1 = []; g2 = [];
    try
        g1 = fitgmdist(x, 1, 'RegularizationValue', 1e-4, 'Options', opt);
        g2 = fitgmdist(x, 2, 'RegularizationValue', 1e-4, 'Replicates', 5, 'Options', opt);
        W.bic = [g1.BIC g2.BIC];
    catch ME
        warning('width_cut: mixture fit failed (%s); the median is used.', ME.message);
    end
    if ~isempty(g2) && g2.BIC < g1.BIC - G.widthMinDBIC
        [mu, o] = sort(g2.mu(:)'); sg = sqrt(squeeze(g2.Sigma))'; sg = sg(o); wt = g2.ComponentProportion(o);
        xs = linspace(mu(1), mu(2), 4000)'; po = posterior(g2, xs); po = po(:, o(2));
        k = find(po >= 0.5, 1);
        if ~isempty(k) && k > 1
            W.thr = 10 ^ xs(k); W.method = "mixture"; W.mu = mu; W.sd = sg; W.w = wt;
        end
    end
    if ~isfinite(W.thr), W.thr = median(d); W.method = "median"; end
end

function an_width(T, G)
    nV = numel(G.VOL); W = width_cut(T, G);
    if ~isfinite(W.thr), warning('width_classes: too few vessel samples with a diameter.'); return; end
    Tv = T(T.cls == 1 & isfinite(T.diam_um), :);
    Tv.wcls = 1 + (Tv.diam_um >= W.thr); Tv.tert = discretize(Tv.diam_um, [0 W.ter Inf]);

    % width distribution, cut-off and tertiles
    f = figure('Color', 'w', 'Position', [60 60 1000 520]); ax = axes(f); hold(ax, 'on'); box(ax, 'off');
    dv = Tv.diam_um(Tv.valid_axis);
    e = log10(max(5, 0.8 * min(dv))):0.04:log10(1.2 * max(dv)); xc = (e(1:end-1) + e(2:end)) / 2;
    bar(ax, xc, histcounts(log10(dv), e, 'Normalization', 'pdf'), 1, 'FaceColor', [0.85 0.85 0.85], 'EdgeColor', 'none');
    h = gobjects(nV, 1);
    for v = 1:nV
        dd = Tv.diam_um(Tv.vol == v & Tv.valid_axis); if numel(dd) < G.minRows, continue; end
        [col, ~, ls] = vstyle(G, v);
        h(v) = plot(ax, xc, histcounts(log10(dd), e, 'Normalization', 'pdf'), 'Color', col, 'LineStyle', ls, 'LineWidth', 1.4);
    end
    if W.method == "mixture"
        for k = 1:2, plot(ax, xc, W.w(k) * normpdf(xc, W.mu(k), W.sd(k)), 'k:', 'LineWidth', 1.2); end
    end
    xline(ax, log10(W.thr), 'k-', 'LineWidth', 2); xline(ax, log10(W.ter(1)), 'k--'); xline(ax, log10(W.ter(2)), 'k--');
    tk = [10 20 40 80 160 320 640 1280]; tk = tk(log10(tk) >= e(1) & log10(tk) <= e(end));
    set(ax, 'XTick', log10(tk), 'XTickLabel', arrayfun(@num2str, tk, 'UniformOutput', false)); xlim(ax, e([1 end]));
    xlabel(ax, 'Vessel diameter per sample (\mum, log scale; median of skeleton diameters)'); ylabel(ax, 'Density (per log_{10} unit)');
    fr = arrayfun(@(v) mean(Tv.diam_um(Tv.vol == v & Tv.valid_axis) >= W.thr), 1:nV);
    txt = [{sprintf('Cut-off %.1f \\mum (%s); tertiles %.1f / %.1f \\mum', W.thr, W.method, W.ter)}, ...
        arrayfun(@(v) sprintf('%s: %.0f%% wide', G.VOL(v).name, 100 * fr(v)), 1:nV, 'UniformOutput', false)];
    text(ax, 0.98, 0.97, txt, 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', G.font - 2);
    ok = isgraphics(h); legend(ax, h(ok), {G.VOL(ok).name}, 'Location', 'northwest', 'Box', 'off');
    if W.method == "mixture"
        sub = sprintf(['Grey: all vessel samples; dotted: 2-component mixture on log_{10} diameter (BIC %.0f vs %.0f for one); ' ...
            'cut-off where both are equally likely; dashed: tertiles'], W.bic(2), W.bic(1));
    else
        sub = sprintf('One component fits as well (BIC %.0f vs %.0f): cut-off = median; dashed: tertiles', W.bic(1), W.bic(2));
    end
    title(ax, {'Vessel width (EPVS not split)', sub}, 'FontSize', G.font);
    save_fig(f, G.outDir, 'Fig17_vessel_width_distribution');
    writetable(table(string(W.method), W.thr, W.ter(1), W.ter(2), W.bic(1), W.bic(2), W.mu(1), W.mu(2), W.sd(1), W.sd(2), ...
        W.w(1), W.w(2), W.n, 'VariableNames', {'method','cutoff_um','tertile1_um','tertile2_um','bic_1comp','bic_2comp', ...
        'mu1_log10','mu2_log10','sd1_log10','sd2_log10','w1','w2','n_samples'}), fullfile(G.outDir, 'width_cutoff.csv'));

    % violins: narrow vs wide (cut-off), narrowest vs widest third
    base = struct('VOL', G.VOL, 'bw', G.bw, 'nShuffle', G.nShuffle, 'font', G.font, 'sph', G.sph, 'outDir', G.outDir);
    SPL = {Tv, Tv(ismember(Tv.tert, [1 3]), :)};
    SPL{1}.cls = SPL{1}.wcls; SPL{2}.cls = 1 + (SPL{2}.tert == 3);
    LAB = {{sprintf('Narrow (< %.0f \\mum)', W.thr), sprintf('Wide (\\geq %.0f \\mum)', W.thr)}, ...
           {sprintf('Narrowest third (< %.0f \\mum)', W.ter(1)), sprintf('Widest third (> %.0f \\mum)', W.ter(2))}};
    TAG = {'cutoff', 'tertiles'}; VIO = table();
    for q = 1:2
        X = SPL{q}; o = base; o.clsCol = [0.95 0.62 0.55; 0.55 0.08 0.06]; o.clsLab = LAB{q};
        o1 = o; o1.var = 'theta'; o1.base = X.valid_axis; o1.keep = o1.base; o1.edges = 0:0.25:90; o1.mode = 'reflect';
        o1.ref = 'sin'; o1.ylab = '\theta (deg)'; o1.ylim = [0 97]; o1.ytick = 0:15:90; o1.shade = G.shade;
        o1.title = sprintf('Vessels by width (%s): \\theta per sample (dashed: random 3-D orientation)', TAG{q});
        o1.file = sprintf('Fig18a_width_%s_theta', TAG{q}); VIO = [VIO; violin_figure(X, o1)]; %#ok<AGROW>
        o2 = o; o2.var = 'dphi'; o2.base = X.valid_dphi; o2.keep = o2.base & X.inplane_ok; o2.edges = 0:0.25:90;
        o2.mode = 'reflect'; o2.ref = 'null'; o2.ylab = '\Delta\phi to the optic axis (deg)'; o2.ylim = [0 97]; o2.ytick = 0:15:90;
        o2.shade = []; o2.title = sprintf('Vessels by width (%s): \\Delta\\phi, \\theta \\geq %g° (dashed: shuffled)', TAG{q}, G.shade);
        o2.file = sprintf('Fig18b_width_%s_dphi', TAG{q}); VIO = [VIO; violin_figure(X, o2)]; %#ok<AGROW>
        o3 = o; o3.var = 'phi_struct'; o3.base = X.valid_axis; o3.keep = o3.base & X.inplane_ok; o3.edges = 0:0.5:180;
        o3.mode = 'wrap'; o3.ref = 'uniform'; o3.ylab = '\phi_{struct} (deg, image frame)'; o3.ylim = [0 190]; o3.ytick = 0:30:180;
        o3.shade = []; o3.title = sprintf('Vessels by width (%s): \\phi_{struct}, \\theta \\geq %g° (dashed: uniform)', TAG{q}, G.shade);
        o3.file = sprintf('Fig18c_width_%s_phi_struct', TAG{q}); VIO = [VIO; violin_figure(X, o3)]; %#ok<AGROW>
    end
    writetable(VIO, fullfile(G.outDir, 'violins_width.csv'));

    % statistics per volume and width class; wide - narrow from independent block bootstraps
    M = {'median_diam_um','median_theta','median_dphi','frac_dphi_gt_perp','median_axis_coh'};
    fW = @(Z) [median(Z.diam_um, 'omitnan'); strat_metrics(Z, G.perp, G.minRows); median(Z.axis_coh(Z.valid_axis), 'omitnan')];
    R = table();
    for q = 1:2
        X = SPL{q};
        for v = 1:nV
            reps = cell(1, 2); pts = cell(1, 2);
            for k = 1:2
                Z = X(X.vol == v & X.cls == k, :); if height(Z) == 0, continue; end
                [pt, lo, hi, reps{k}] = boot_metrics(Z, fW, G.nBootSmall); pts{k} = pt;
                R = [R; table(repmat(string(TAG{q}), 5, 1), repmat(string(G.VOL(v).sub), 5, 1), ...
                    repmat(string(G.VOL(v).reg), 5, 1), repmat(string(LAB{q}{k}), 5, 1), repmat(height(Z), 5, 1), ...
                    string(M(:)), pt, lo, hi, [NaN; NaN; NaN; shuffle_frac(Z, G); NaN], 'VariableNames', ...
                    {'split','subject','region','class','n_samples','metric','pt','lo','hi','shuffled_null'})]; %#ok<AGROW>
            end
            if ~isempty(reps{1}) && ~isempty(reps{2})
                dd = reps{2} - reps{1};
                R = [R; table(repmat(string(TAG{q}), 5, 1), repmat(string(G.VOL(v).sub), 5, 1), ...
                    repmat(string(G.VOL(v).reg), 5, 1), repmat("wide - narrow", 5, 1), nan(5, 1), string(M(:)), ...
                    pts{2} - pts{1}, prctile(dd, 2.5, 2), prctile(dd, 97.5, 2), nan(5, 1), 'VariableNames', ...
                    {'split','subject','region','class','n_samples','metric','pt','lo','hi','shuffled_null'})]; %#ok<AGROW>
            end
        end
    end
    writetable(R, fullfile(G.outDir, 'width_classes.csv'));
end

% ---- 14. agreement stacks ----

function an_agreement(STK, G)
    cmap = agreement_cmap(); nV = numel(G.VOL); CL = {'vessel', 'epvs'}; PR = table();
    for v = 1:min(nV, numel(STK))
        if isempty(STK{v}), continue; end
        for c = 1:2
            I = STK{v}.(CL{c}); if isempty(I) || isempty(I.mont), continue; end
            PR = [PR; [table(repmat(string(G.VOL(v).sub), height(I.prof), 1), repmat(string(G.VOL(v).reg), height(I.prof), 1), ...
                repmat(string(G.clsLab{c}), height(I.prof), 1), 'VariableNames', {'subject','region','class'}), I.prof]]; %#ok<AGROW>
            nM = numel(I.mont); nc = min(4, nM); nr = ceil(nM / nc);
            f = figure('Color', 'w', 'Position', [40 40 340 * nc + 140 320 * nr + 90]);
            tl = tiledlayout(f, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
            for k = 1:nM
                ax = nexttile(tl); image(ax, I.mont{k}); colormap(ax, cmap); axis(ax, 'image'); axis(ax, 'off');
                title(ax, sprintf('section %d', I.montZ(k)), 'FontSize', G.font - 1);
            end
            axc = axes(tl); axc.Layout.Tile = 'east';
            imagesc(axc, [0 1], [-1 1], linspace(-1, 1, 250)'); colormap(axc, flipud(div_map(501)));
            set(axc, 'YDir', 'normal', 'XTick', [], 'YAxisLocation', 'right', 'YTick', [-1 0 1], ...
                'YTickLabel', {'-1 perpendicular', '0 (45°)', '+1 parallel'});
            title(tl, {sprintf('%s, %s shells: agreement of each optic-axis voxel with its sample''s axis, cos(2\\Delta\\phi)', ...
                G.VOL(v).name, G.clsLab{c}), sprintf(['Black: %s, dark grey: the other class, mid grey: shells of samples with ' ...
                '\\theta < %g°; light: WM without a reliable optic axis. Full stack: %s'], lower(G.clsLab{c}), G.shade, ...
                strrep(fliplr(strtok(fliplr(I.file), filesep)), '_', '\_'))});
            save_fig(f, G.outDir, sprintf('Fig19_agreement_%s_%s_%s', G.VOL(v).sub, G.VOL(v).reg, CL{c}));
        end
    end
    if height(PR) == 0, return; end
    writetable(PR, fullfile(G.outDir, 'agreement_zprofile.csv'));
    f = figure('Color', 'w', 'Position', [60 60 1200 440]);
    tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for c = 1:2
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off'); h = gobjects(nV, 1);
        for v = 1:nV
            m = PR.subject == G.VOL(v).sub & PR.region == G.VOL(v).reg & PR.class == G.clsLab{c} & PR.n_vox >= 100;
            if ~any(m), continue; end
            [col, ~, ls] = vstyle(G, v);
            h(v) = plot(ax, PR.z(m) * G.prm.vox / 1000, PR.mean_cos2dphi(m), 'Color', col, 'LineStyle', ls, 'LineWidth', 1.2);
        end
        yline(ax, 0, 'k:'); ylim(ax, [-1 1]); xlabel(ax, 'Section position (mm along z)');
        ylabel(ax, 'Mean cos(2\Delta\phi) in the shells (+1 parallel)'); title(ax, G.clsLab{c});
        ok = isgraphics(h); if any(ok), legend(ax, h(ok), {G.VOL(ok).name}, 'Location', 'best', 'Box', 'off'); end
    end
    title(tl, sprintf('Agreement per section (shell voxels of samples with \\theta \\geq %g°, sections with \\geq 100 voxels)', G.shade));
    save_fig(f, G.outDir, 'Fig19_agreement_by_section');
end

% ---- 15. ODF glyph stacks ----

function an_odf(T, ODF, G)
    W = width_cut(T, G); nV = numel(G.VOL); dpi = getfield_or(G.prm, 'odfPageDpi', 250);
    tbAll = []; if has_data(T, 'trunk_frac'), tbAll = tb_class(T, W, G); end    % trunks / branches, else widths
    sdir = fullfile(G.outDir, 'stacks'); if ~exist(sdir, 'dir'), mkdir(sdir); end
    for v = 1:min(nV, numel(ODF))
        O = ODF{v}; if isempty(O), continue; end
        nT = O.dims(1) * O.dims(2); nC = nT * O.dims(3);
        Y = T(T.vol == v & T.cls == 1 & T.valid_axis & isfinite(T.phi_struct), :);
        ti = min(max(ceil(Y.cen_dim1 / O.Tu), 1), O.dims(1)); tj = min(max(ceil(Y.cen_dim2 / O.Tu), 1), O.dims(2));
        sl = min(max(ceil(Y.cen_dim3 / O.Su), 1), O.dims(3));
        cel = (sl - 1) * nT + sub2ind(O.dims(1:2), ti, tj);
        b = min(O.nb, floor(mod(Y.phi_struct, 180) / (180 / O.nb)) + 1);
        w = max(Y.s_hi_um - Y.s_lo_um, 0) .* sind(Y.theta);              % en-face projected length
        SUB = {true(height(Y), 1)}; LAB = {'All vessels'};
        if ~isempty(tbAll)
            tbY = tbAll(T.vol == v & T.cls == 1 & T.valid_axis & isfinite(T.phi_struct));
            SUB = [SUB, {tbY == 1, tbY == 2}]; LAB = [LAB, {'Trunks', 'Branches'}];
        elseif isfinite(W.thr)
            SUB = [SUB, {Y.diam_um >= W.thr, Y.diam_um < W.thr}];
            LAB = [LAB, {sprintf('Wide vessels (\\geq %.0f \\mum)', W.thr), sprintf('Narrow vessels (< %.0f \\mum)', W.thr)}];
        end
        PV = struct('H', double(O.H), 'amt', double(sum(O.H, 2)), 'th', [], 'lab', 'Fibers (optic-axis voxels)', ...
            'minAmt', 0.1 * O.Tu^2 * O.Su);
        for q = 1:numel(SUB)
            m = SUB{q} & isfinite(w) & w > 0;
            Hq = accumarray([cel(m) b(m)], w(m), [nC O.nb]); nq = accumarray(cel(m), 1, [nC 1]);
            thq = accumarray(cel(m), Y.theta(m), [nC 1], @median, NaN);
            amt = sum(Hq, 2); amt(nq < 2) = 0;                             % >= 2 samples per tile
            PV(end+1) = struct('H', Hq, 'amt', amt, 'th', thq, 'lab', LAB{q}, 'minAmt', eps); %#ok<AGROW>
        end
        slabs = find(~cellfun(@isempty, O.base))'; if isempty(slabs), continue; end
        vesAmt = arrayfun(@(s) sum(PV(2).amt((s - 1) * nT + (1:nT))), slabs);
        file = fullfile(sdir, sprintf('odf_%s_%s.tif', G.VOL(v).sub, G.VOL(v).reg)); if isfile(file), delete(file); end
        for i = 1:numel(slabs)
            f = odf_page(O, PV, slabs(i), G, sprintf('%s, slab %d', G.VOL(v).name, slabs(i)));
            fr = print(f, '-RGBImage', sprintf('-r%d', dpi)); close(f);
            if i == 1, imwrite(fr, file, 'Compression', 'deflate');
            else, imwrite(fr, file, 'WriteMode', 'append', 'Compression', 'deflate'); end
        end
        Zr = (slabs(:) - 1) * O.Su + [1 O.Su];
        writetable(table((1:numel(slabs))', slabs(:), Zr(:, 1), Zr(:, 2), vesAmt(:), 'VariableNames', ...
            {'page','slab','z_first','z_last','vessel_projected_length_um'}), strrep(file, '.tif', '_pages.csv'));
        [~, o] = sort(vesAmt, 'descend'); pick = sort(slabs(o(1:min(3, numel(o)))));
        f = odf_page(O, PV, pick, G, sprintf('%s: the 3 slabs with the most vessel length (full stack: %s)', ...
            G.VOL(v).name, strrep(sprintf('odf_%s_%s.tif', G.VOL(v).sub, G.VOL(v).reg), '_', '\_')));
        save_fig(f, G.outDir, sprintf('Fig20_odf_%s_%s', G.VOL(v).sub, G.VOL(v).reg)); close(f);
    end
end

function f = odf_page(O, PV, slabs, G, ttl)
    % rows: slabs; columns: fibers, all vessels, trunks, branches (or wide, narrow). Rose glyph per tile: azimuth distribution
    % (axial, mirrored), shape normalised to its peak, size proportional to sqrt(amount) relative to the panel's max
    nP = numel(PV); nS = numel(slabs); vx = O.vox; nT = O.dims(1) * O.dims(2); cm = parula(256);
    bmap = [1 1 1; 0.75 0.75 0.75; 0.92 0.92 0.92; 0.88 0.62 0.62; 0.68 0.78 0.92];
    f = figure('Color', 'w', 'Position', [40 40 360 * nP + 120 340 * nS + 110], 'Visible', 'off');
    tl = tiledlayout(f, nS, nP, 'TileSpacing', 'compact', 'Padding', 'compact');
    for i = 1:nS
        s = slabs(i); B = O.base{s}; rows = (s - 1) * nT + (1:nT);
        for q = 1:nP
            ax = nexttile(tl);
            if isempty(B), axis(ax, 'off'); continue; end
            x0 = (O.off(2) + 0.5) * vx; y0 = (O.off(1) + 0.5) * vx;
            image(ax, 'XData', [x0, x0 + (size(B, 2) - 1) * O.ds * vx], 'YData', [y0, y0 + (size(B, 1) - 1) * O.ds * vx], 'CData', B);
            colormap(ax, bmap); axis(ax, 'image'); set(ax, 'YDir', 'reverse'); hold(ax, 'on'); axis(ax, 'off');
            amt = PV(q).amt(rows); sel = find(amt >= PV(q).minAmt & amt > 0);
            if ~isempty(sel)
                [ti, tj] = ind2sub(O.dims(1:2), sel);
                xc = (tj - 0.5) * O.Tu * vx; yc = (ti - 0.5) * O.Tu * vx;
                R = 0.48 * O.Tu * vx * sqrt(amt(sel) / max(amt(sel)));
                if isempty(PV(q).th)
                    C = repmat([0.10 0.55 0.55], numel(sel), 1);
                else
                    t = PV(q).th(rows(sel)); C = cm(min(256, max(1, round(t / 90 * 255) + 1)), :); C(~isfinite(t), :) = 0.5;
                end
                draw_glyphs(ax, xc, yc, PV(q).H(rows(sel), :), R, C, G.prm);
            end
            if i == 1, title(ax, PV(q).lab, 'FontSize', G.font - 1); end
            if q == 1
                text(ax, 0.01, 0.01, sprintf('z %d-%d', (s - 1) * O.Su + 1, s * O.Su), 'Units', 'normalized', ...
                    'VerticalAlignment', 'bottom', 'FontSize', G.font - 2);
            end
        end
    end
    axc = axes(tl); axc.Layout.Tile = 'east';
    imagesc(axc, [0 1], [0 90], (0:90)'); colormap(axc, cm); set(axc, 'YDir', 'normal', 'XTick', [], 'YAxisLocation', 'right');
    ylabel(axc, 'Vessel glyphs: median \theta of the tile (deg)');
    title(tl, {ttl, sprintf(['Rose glyphs per %g \\mum tile and %g \\mum slab: en-face azimuth distribution (vessels weighted ' ...
        'by projected length, fibers by voxels); size \\propto \\surdamount; image not rotated'], O.Tu * vx, O.Su * vx)}, ...
        'FontSize', G.font - 1);
end

function draw_glyphs(ax, x, y, H, R, C, prm)
    % axial rose glyphs: bins over 0-180 mirrored to 180-360, lightly smoothed, normalised to each glyph's peak
    nb = size(H, 2); H = double(H);
    H = (circshift(H, 1, 2) + 2 * H + circshift(H, -1, 2)) / 4;
    phiC = ((1:nb) - 0.5) * 180 / nb;
    thD = conv_to_display(deg2rad([phiC, phiC + 180]), prm.zeroAxis, prm.ccw);
    dx = cos(thD); dy = -sin(thD);                                       % image axes: x = column, y = row (down)
    [~, o] = sort(mod(atan2(-dy, dx), 2 * pi));
    hn = H ./ max(max(H, [], 2), eps); hn = [hn hn]; hn = hn(:, o); dx = dx(o); dy = dy(o);
    n = numel(x); nv = 2 * nb;
    VX = x(:) + R(:) .* hn .* dx; VY = y(:) + R(:) .* hn .* dy;
    V = [reshape(VX', [], 1), reshape(VY', [], 1)]; F = reshape(1:n * nv, nv, n)';
    patch(ax, 'Faces', F, 'Vertices', V, 'FaceVertexCData', C, 'FaceColor', 'flat', 'EdgeColor', [0.2 0.2 0.2], ...
        'LineWidth', 0.4);
end

% ---- helpers ----

function [col, mk, ls] = vstyle(G, v)
    % region = colour, subject = marker / line style
    col = G.regCol.(G.VOL(v).reg); s = find(strcmp(G.subj, G.VOL(v).sub), 1);
    mk = G.subjMk{s}; ls = G.subjLs{s};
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

function p = perm_within(g)
    % permutation that shuffles rows only within groups g
    n = numel(g);
    [~, o1] = sortrows([g(:), (1:n)']);
    [~, o2] = sortrows([g(:), rand(n, 1)]);
    p = zeros(n, 1); p(o1) = o2;
end

function thDisp = conv_to_display(conv, zeroAxis, ccw)
    % inverse of display_to_conv (rad): image direction (row, col) = (-sin thDisp, cos thDisp)
    th0 = 0; if strcmp(zeroAxis, 'dim1'), th0 = -pi/2; end
    sgn = 1; if ~ccw, sgn = -1; end
    thDisp = sgn * conv + th0;
end

function L = edge_labels(e)
    L = cell(1, numel(e) - 1);
    for k = 1:numel(e) - 1
        if isinf(e(k+1)), L{k} = sprintf('>%g', e(k)); else, L{k} = sprintf('%g-%g', e(k), e(k+1)); end
    end
end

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

function write_readme(G, A, ran, testMode, nPieces)
    p = G.prm; fid = fopen(fullfile(G.outDir, 'README.txt'), 'w');
    fprintf(fid, 'vessel_epvs_fiber_angles.m, %s\n\nAnalyses in this run:\n', datestr(now));
    for k = 1:numel(ran), fprintf(fid, '  %s\n', ran{k}); end
    fn = fieldnames(A); off_ = fn(~cellfun(@(f) A.(f), fn));
    if ~isempty(off_), fprintf(fid, '  not selected: %s\n', strjoin(off_', ', ')); end
    fprintf(fid, ['\nAngles (spherical coordinates, axial). theta: sample axis vs z (through-plane, dim 3), 0 = ' ...
        'through the en-face plane, 90 = in it. phi_struct: en-face azimuth (optic-axis convention, zero %s, ccw %d, ' ...
        'image frame). phi_oa: doubled-angle circular mean of optic-axis voxels <= %g um from the sample''s class ' ...
        'mask whose nearest class voxel is in the sample (WM, outside vessels / EPVS, retardance >= p%g of control ' ...
        'WM). dphi = |phi_struct - phi_oa| (0-90). phi_norm = |phi_struct - en-face cortical normal| (0 radial). ' ...
        'radS = 3-D angle to the cortical normal; fibN = |phi_oa - en-face normal| (90 = tangential fibers).\n'], ...
        p.zeroAxis, p.ccw, p.shellMaxUm, p.retFloorPctl);
    fprintf(fid, ['Samples: %g um of geodesic path inside each piece (double sweep from one end; very large pieces: ' ...
        'straight principal axis); remainder >= %g um is its own sample; pieces < %g um give none. Sample axis: ' ...
        'principal axis of sum(w u u'') over interior voxels (>= %g voxels deep, or the sample''s deepest); valid: ' ...
        '>= %d axis voxels and coherence >= %g. dphi valid: also >= %d optic-axis voxels and shell cover >= %g. ' ...
        'theta < %g: in-plane angles shaded in maps and left out of dphi statistics (FigS*: all samples).\n'], ...
        p.sampleUm, p.minLastUm, p.minPieceUm, p.interiorVox, p.minAxisVox, p.minAxisCoh, p.minOAVox, p.minCover, ...
        p.thetaShade);
    fprintf(fid, ['Statistics: every sample counts once; combined maps weight subjects equally; CIs from %g um ' ...
        'blocks resampled within volume (core %d, others %d). Null: phi_oa shuffled across samples of the same ' ...
        'volume and class (%d). n = 2 subjects: CIs describe these specimens only.\n\n'], p.block, G.nBoot, ...
        G.nBootSmall, G.nShuffle);
    fprintf(fid, ['Files: Fig1-5 + summary.csv, region_contrast.csv, exclusions.csv, violins.csv, heatmaps.csv, lme_region_dphi.csv (core; Fig3 also shows both subjects pooled with equal weight and frontal-occipital brackets from three models: dphi LMM, cos 2dphi LMM, binomial GLMM of dphi > PERP_DEG); ' ...
        'FigQC1-2 (1); Fig6 + spatial_null.csv (2; excess = median(null) - median(observed): > 0 more parallel, < 0 ' ...
        'more perpendicular; block = shuffle within %g um blocks; shift = smoothed field (sigma %g um) at the centroid ' ...
        'vs shifted %s um); Fig7 + vessel_level.csv, vessels.csv (3); Fig8 + sensitivity.csv (4); Fig12 + ' ...
        'alps_configuration.csv (5; radial <= %g deg, tangential fibers >= %g deg, perpendicular dphi > %g); Fig9-11 ' ...
        '(6-8); Fig13 + along_vessel.csv (9; within = along the same vessel, between = distance-matched samples of ' ...
        'other vessels); Fig14 + epvs_vs_vessel.csv (10; vessel sample paired with the EPVS sample holding >= %g%% of ' ...
        'its voxels within %g um); Fig15 + fiber_alpha.csv (11; alpha = acos(sqrt(ret / ret_ref)), ret_ref = p%g; ' ...
        'per volume: %d; gamma bounds for the unknown fiber tilt sign); Fig16 + mri_scale.csv, mri_tiles.csv (12; %g mm tiles).\n'], ...
        p.block, getfield_or(p, 'fieldSigma', NaN), mat2str(getfield_or(p, 'shiftUm', NaN)), G.radMax, G.tangMin, G.perp, ...
        100 * G.pairMinFrac, getfield_or(p, 'pairMaxUm', NaN), getfield_or(p, 'retRefPctl', NaN), ...
        getfield_or(p, 'alphaRefPerVolume', 0), p.tileUm / 1000);
    fprintf(fid, ['13 width_classes: vessels only; diameter per sample = median over its skeleton voxels of (2 x distance ' ...
        'to the wall - 1 voxel); one cut-off for all volumes from a 2-component mixture on log10 diameter (de-quantised ' ...
        'by +-vox/4 jitter), used if it beats one component by %g BIC, else the median; tertile split as a check. ' ...
        'Fig17-18, width_cutoff.csv, width_classes.csv (wide - narrow: independent block bootstraps).\n' ...
        '14 agreement_stack: stacks/agreement_<subject>_<region>_<class>.tif, one indexed page per WM section (cropped ' ...
        'grid, not rotated; page -> section in *_pages.csv); shell voxels coloured by cos(2 x (optic axis - sample axis)) ' ...
        '(+1 parallel, -1 perpendicular); shells of samples with theta below the cut-off grey. Fig19 montages and ' ...
        'section profile.\n15 odf_stack: stacks/odf_<subject>_<region>.tif, one page per slab; rose glyphs per tile for ' ...
        'fibers (optic-axis voxels) and vessels (all / wide / narrow; weighted by en-face projected length, >= 2 ' ...
        'samples per tile; colour = median theta). Fig20 = the 3 slabs with the most vessel length.\n'], G.widthMinDBIC);
    tmd = G.trunkMinDiam; if ~ischar(tmd) && ~isstring(tmd), tmd = sprintf('%g um', tmd); end
    fprintf(fid, ['\nTrunk / branch (16): vessel skeleton graph (field %s), spurs < max(%g um, 1.5 x junction diameter) ' ...
        'pruned. Trunk = longest wide path per tree in trees >= %g um long with trunk median diameter >= %s; sample = ' ...
        'trunk if >= %.0f%% of its voxels are on it, branch if <= %.0f%% or in a tree without a trunk, else excluded. ' ...
        'Fig21-23 trunk vs branch violins (theta, phi_struct, dphi), Fig24 skeleton labels in one en-face slab + ' ...
        'diameters; trees_*.csv, trunk_branch_summary.csv. ODF stacks (15) show trunks / branches.\n'], ...
        string(getfield_or(p, 'treeSegField', '')), getfield_or(p, 'treeSpurUm', NaN), G.trunkMinLen, tmd, ...
        100 * G.tbPure, 100 * (1 - G.tbPure));
    fprintf(fid, ['\nFigQC1 (QC_PIECES %s): per piece, isosurface coloured by the voxel structure-tensor direction ' ...
        '(RGB = |vertical|, |horizontal|, |through-plane| in the upright display frame, as vessel_orientation_isosurface.m); ' ...
        'sample axes with the dashed outline at the shown view and the shell optic axis on the shared colour wheel ' ...
        '(one glyph per %g um cube); translucent sample sleeves with glyphs coloured by cos 2 dphi to their sample. ' ...
        'Camera: down through the section, gyrus at the top, tilted %g deg. FigM1: schematic of theta (with sin(theta), ' ...
        'the en-face length, and the 45 deg cut-off), the shell optic axis and dphi in an en-face cross-section. ' ...
        'FigM2 (+ FigSM2 details): vessel structure-tensor axis on a synthetic curved vessel. FigM3: EPVS axis, vessel ' ...
        'settings vs the centreline tensor (sigma_I = EPVS_SIGMA_ALPHA x local radius) on a synthetic irregular EPVS. ' ...
        'QC_ONLY = %d.\n'], ...
        mat2str(getfield_or(p, 'qcPieces', [])), G.qcGlyphUm, G.qcTilt, G.qcOnly);
    if testMode
        fprintf(fid, ['\nTEST MODE: %d random pieces per class and volume; every vessel / EPVS still masks tissue and ' ...
            'claims its shell. Not for reporting.\n'], nPieces);
    end
    fclose(fid);
end