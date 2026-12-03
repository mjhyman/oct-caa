%% vessel_orientation_isosurface.m
% 3-D isosurfaces of white-matter vessels and EPVS in the control subjects (CAA26, CAA6),
% coloured by the direction of their structure-tensor axis.
%
% Architecture (one tensor, two volumes):
%   1. Combined mask = (seg | epvs) & white matter. The manual EPVS annotation contains the vessel
%      lumen and the enlarged perivascular space, and the vessel segmentation partly includes EPVS,
%      so the union is the most reliable geometry: its surface is the interface between the
%      vessel/fluid compartment and the white matter that the fibers touch.
%   2. The structure tensor, skeleton and watershed are computed once, on the combined mask. The
%      tensor uses mask gradients, which exist only at the union's outer surface, so EPVS voxels
%      get the EPVS envelope's axis and vessel voxels away from EPVS the vessel wall's axis, with no
%      artificial ends where vessels enter or leave an EPVS.
%   3. Class labels: the manual annotation is authoritative. EPVS = epvs & WM; vessel = combined &
%      ~epvs (seg voxels inside an EPVS annotation are EPVS). Every output is split by class.
%   4. EPVS cleanup of the vessel segmentation (EPVS_CLEAN): the automatic seg partly contains EPVS
%      and does not align exactly with the manual annotation, so seg & ~epvs leaves EPVS remnants
%      labelled vessel. Removed, in this order:
%      a. Wide spillover (CLEAN_FAT_R): seg that is part of a body wider than a vessel (a ball of
%         radius CLEAN_FAT_R voxels fits in seg | epvs) connected to the annotation, within
%         CLEAN_FAT_CAP_VOX of it. This catches rims several voxels thick where seg is wider than
%         the annotation; vessels thinner than the ball are untouched, and the cap limits what a
%         wider vessel can lose to a stub at the junction.
%      b. Optional (CLEAN_UNANNOT_R > 0): seg bodies wider than CLEAN_UNANNOT_R that touch no
%         annotation (EPVS missed by the annotator); off by default.
%      c. Thin remnants: within CLEAN_BAND_VOX of the EPVS (as extended by a and b), only seg
%         structures that survive an opening with a sphere of radius CLEAN_OPEN_R (tubes, not shells)
%         stay vessel; components entirely inside the band, and small ones touching it, go too.
%      Removed voxels are relabelled EPVS (CLEAN_REMOVED = 'epvs': geometry unchanged) or deleted from
%      the combined mask ('drop'). The geometry uses the raw seg, so vessels still touch the EPVS they
%      enter (no artificial end caps, as a dilate-and-subtract mask would create).
%      QC: <sub>_<reg>_clean_removed.nii.gz (1 = wide spillover, 2 = unannotated wide body, 3 = thin
%      remnant), <sub>_<reg>_clean_distance_hist.png, clean_summary.csv (incl. vessel radii, to set
%      CLEAN_FAT_R above the radius of real vessels).
%
%   Visualisation 1: tensor at every voxel (integration scale chosen per voxel by max tube coherence,
%                    as in compare_orient_vessel_*.m).
%   Visualisation 2: marker-controlled watershed branches (markers = skeleton pieces between branch
%                    points), each split at the EPVS boundary into a vessel piece and an EPVS piece.
%                    One tensor per piece (BRANCH_MODE = 'branch'): gradients of the combined mask
%                    summed over the piece's own wall voxels (within WALL_VOX of the surface), or a
%                    voxelwise tensor confined to each piece ('local').
%
% EPVS axes (EPVS_AXIAL = true): gradients exist only at the EPVS surface, so a fixed small kernel at
% a voxel inside a wide EPVS sees mostly the nearest wall and its axis varies across the cross
% section. Instead, the tensor is evaluated on the centerline (core skeleton voxels of the combined
% mask) with sigma_i = alpha x local radius (sphere-cover local thickness, continuous in sigma by
% interpolating between a sqrt(2) bank of scales; alpha in EPVS_ALPHA chosen by max tube coherence),
% and every EPVS voxel takes the axis of its nearest centerline voxel of the same watershed branch.
% Each cross section therefore shares one axis and the axis changes only along the centerline.
% Applied to visualisation 1 (all walls) and to visualisation 2 'local' (own piece wall only).
%
% Flat EPVS (EPVS_SHEET): on a flattened EPVS almost all wall gradients point across its thin
% dimension, so length and width look alike to the tensor, tube coherence is low and the piece would
% be gray. EPVS pieces with tube coherence < MIN_TUBE_COH and planarity >= SHEET_MIN_PLANARITY
% (planarity = (mu3 - mu2)/(mu3 + mu2) of the piece tensor) are treated as sheets: the sheet normal is
% the tensor's largest-eigenvalue direction, and the long axis is the principal direction of the
% piece's voxel coordinates projected onto the sheet plane. The long axis is used (and coloured) if
% the in-plane elongation (length / width, sqrt of the PCA eigenvalue ratio) >= SHEET_MIN_ELONG;
% rounder sheets stay gray. With EPVS_SHEET_FILL_VOXEL, low-coherence EPVS voxels of a valid sheet
% piece take its long axis in visualisation 1 and in visualisation 2 'local' as well. pieces.csv
% reports shape (tube / sheet / irregular), planarity, elongation and the sheet normal.
%
% Junctions: within about one integration scale of a vessel/EPVS junction the axis blends both
% shapes. dJ = distance from each voxel to the nearest voxel of the other class (um) is written
% out (NIfTI, branch table) so results can be checked with junction regions excluded.
%
% Direction colour: RGB = |t . dim1|, |t . dim2|, |t . dim3| for the unit axis t (dim3 =
% through-plane), as in DTI direction maps; antiparallel axes share a colour. Axes with tube
% coherence < MIN_TUBE_COH are LOWCOH_COLOR.
% COLOR_UPRIGHT = true: colours are defined in the upright display frame instead, so every volume
% shares one key: R = |vertical on screen (toward the gyrus)|, G = |horizontal|, B = |through-plane|.
% For volumes turned 90 deg for display (rot_k odd: CAA6 / CAA22 / CAA26 occipital) this swaps R and
% G relative to the voxel axes; for unturned volumes it changes nothing. It applies to every colour
% output (PLY, TIF, NIfTI RGB, PNG); geometry and the axis vectors (axis_voxel.nii.gz,
% tensor_voxel.mat) stay in the native voxel frame.
%
% Outputs per subject x region, in OUT_DIR/<sub>_<reg>/ (summary, README and the colour key in
% OUT_DIR); <st> = vessel | epvs. PNG renders and TIFs are rotated so the gyrus is on top
% (RENDER_ROTATE_UPRIGHT, ROTATE_UPRIGHT); PLY and NIfTI geometry keep the native voxel frame:
%   <sub>_<reg>_<st>_dir_voxel.{ply,tif,nii.gz}, _view*.png    visualisation 1
%   <sub>_<reg>_<st>_dir_branch.{ply,tif,nii.gz}, _view*.png   visualisation 2
%       PLY: binary, per-vertex RGB, um, x = dim1, y = dim2, z = dim3, voxel (1,1,1) at 0
%       TIF: RGB stack, full volume, slices along dim3, rot90 + scale bar as export_orient_rgb_tif.m
%       NIfTI: uint8 RGB in 3 frames, full volume, native grid (no rot90), voxel size in mm;
%              freeview -v <file>.nii.gz:rgb=1
%   <sub>_<reg>_overlay_{vessel,epvs,combined}.tif   optic-axis orientation (D.orient) with vessel / EPVS
%       voxels painted by their en-face structure-tensor angle, one shared wheel (colorwheel_common.png)
%   <sub>_<reg>_pieces.csv            one row per piece (branch x class), with class and parent branch
%   <sub>_<reg>_piece_labels.nii.gz   int32 piece ids (0 = background)
%   <sub>_<reg>_class.nii.gz          uint8: 1 = vessel, 2 = EPVS
%   <sub>_<reg>_junction_dist.nii.gz  float32 dJ (um); -1 where the other class is absent
%   <sub>_<reg>_axis_voxel.nii.gz     float32, 3 frames: signed unit axis (dim1, dim2, dim3) of the
%                                     voxelwise tensor; 0 outside vessels/EPVS (Freeview :vector=1)
%   <sub>_<reg>_tensor_voxel.mat      struct TV: TV.vessel and TV.epvs (one row per voxel: full-volume
%                                     index and subscripts, signed axis, en-face angle, inclination,
%                                     tube coherence, chosen sigma_i, junction distance, piece id),
%                                     TV.meta (settings)
%   <sub>_<reg>_pieces.mat            piece label volume (cropped), class, parent, offset
%   direction_color_key.png, summary.csv, README.txt

clearvars -except caa*
close all

%% 0. Config ---------------------------------------------------------------
SUBJECTS = {'CAA26','CAA6'};
REGIONS  = {'front','occip'};
VOX_UM   = 20;

% Test mode: one subject x region, cropped to a small block right after loading, so every step and
% every output runs quickly on real data. Output goes to a folder ending in _TEST; coordinates in the
% outputs (NIfTI, PLY, TIF, tables) refer to the block, not the full volume.
TEST_MODE       = false;
TEST_SUBJECT    = 'CAA26';
TEST_REGION     = 'occip';
TEST_BLOCK_VOX  = [300 300 100];   % block size (dim1 dim2 dim3), voxels (300 = 6 mm)
TEST_CENTER_VOX = [];              % block centre [dim1 dim2 dim3]; [] = where EPVS are densest

SCOPE       = 'wm';           % combined mask restricted to: 'wm' (mask_wm & mask) | 'tissue' | 'all'
VESSEL_FIELD = 'seg_wm_no_epvs';         % raw automatic vessel segmentation (cleaned of EPVS below)

% EPVS cleanup of the vessel segmentation (see header, step 4)
EPVS_CLEAN     = true;        % false = vessel = seg & ~epvs (thin shells along EPVS walls remain vessel)
CLEAN_FAT_R    = 3;           % a. seg bodies wider than a ball of this radius (voxels; 3 = 60 um radius,
                              %    ~140 um diameter) connected to the EPVS are spillover. Must exceed the radius
                              %    of real vessels near EPVS: see vessel_radius_* in clean_summary.csv.
                              %    Larger = safer for vessels, misses thinner spillover; 0 = off.
CLEAN_FAT_CAP_VOX = 10;       %    a. only within this distance of the annotation (voxels; caps loss for wide vessels)
CLEAN_UNANNOT_R = 0;          % b. > 0: also remove seg bodies wider than this radius (voxels) touching no
                              %    annotation (unannotated EPVS); choose well above the largest vessel radius
CLEAN_BAND_VOX = 3;           % c. band around the EPVS (voxels) where thin seg remnants are removed;
                              %    see the distance histogram (clean_distance_hist.png)
CLEAN_OPEN_R   = 1;           % c. opening sphere radius (voxels): structures thinner than ~2r+1 removed in the band
CLEAN_REMOVED  = 'epvs';      % removed voxels: 'epvs' (relabel, geometry unchanged) | 'drop' (delete from mask)
WRITE_CLEAN_QC = true;        % removed-voxel NIfTI + distance histogram per volume
MIN_OBJ_VOX = 27;             % combined-mask fragments smaller than this are removed (26-connected)
JUNCTION_UM = 160;            % voxels within this distance of the other class count as "near junction"

% orientation convention of D.orient (only for the en-face angle column of the piece table)
ORIENT_ZERO_AXIS = 'dim2';
ORIENT_CCW       = false;

% structure tensor (as in the analysis scripts)
SIGMA_D_UM   = 20;
SIGMA_I_UM   = [40 80 160];   % add a larger scale if wide EPVS interiors come out gray
MIN_TUBE_COH = 0.5;

% EPVS: centerline-anchored tensor with radius-adaptive kernel (one axis per cross section)
EPVS_AXIAL        = true;           % false = EPVS use the voxelwise tensor like vessels
EPVS_ALPHA        = [1 1.5 2 3];    % sigma_i = alpha x local EPVS radius; alpha with max tube coherence kept
EPVS_SIGMA_MAX_UM = 640;            % cap on the EPVS sigma_i (also sets the crop padding)
EPVS_CORE_FRAC    = 0.7;            % centerline voxels with radius >= this x local thickness are "core"
                                    % (skeleton spurs running out toward the wall are not used)

% flat EPVS: long axis from the in-plane shape of sheet-like pieces (see header)
EPVS_SHEET            = true;
SHEET_MIN_PLANARITY   = 0.5;    % piece planarity (mu3 - mu2)/(mu3 + mu2) at or above which a low-coherence EPVS is a sheet
SHEET_MIN_ELONG       = 1.5;    % in-plane length / width needed for a long axis (rounder sheets stay gray)
EPVS_SHEET_FILL_VOXEL = true;   % low-coherence EPVS voxels of a valid sheet take its long axis (vis 1, vis 2 'local')

% direction colour
LOWCOH_COLOR = [0.55 0.55 0.55];
RGB_GAMMA    = 1;             % < 1 brightens mixed directions
COLOR_UPRIGHT = true;         % one colour key for all volumes: R = vertical on the upright display,
                              % G = horizontal, B = through-plane (R/G swapped for 90-deg-turned volumes)

% branch separation (marker-controlled watershed on the combined mask)
SKEL_MIN_BRANCH_VOX = 3;      % bwskel MinBranchLength: spurs shorter than this are pruned
BRANCHPT_RADIUS_VOX = 1;      % cube of this radius removed around each skeleton branch point
MIN_MARKER_VOX      = 3;      % shortest skeleton piece kept as a branch marker
WALL_VOX            = 2;      % voxels within this distance of the surface carry the gradient
BRANCH_MODE         = 'branch';    % 'local' (voxelwise, own piece's wall only) | 'branch' (one axis per piece)

% speed
TENSOR_DOWNSAMPLE = true;     % integration scales >= 4 voxels are filtered on a block-averaged grid
                              % (2x at 80 um, 4x at 160 um); axes differ by < 0.1 deg from full resolution

% meshes and renders
ISO_SMOOTH_VOX   = 1;         % Gaussian sigma (voxels) on the mask before the isosurface
ISO_LEVEL        = 0.5;
MESH_DOWNSAMPLE  = 1;         % PLY mesh resolution: 1 = full, 2 = half, ...
RENDER_MAX_FACES = 1.5e6;     % PNG renders use a coarser mesh above this face count
RENDER_VIEWS     = {[0 -90], [-35 30], [0 0]};   % en-face, oblique, side
RENDER_ROTATE_UPRIGHT = true; % renders rotated in-plane so the gyrus is on top (same rot90 as the TIFs)
WRITE_PLY    = true;
WRITE_PNG    = true;
WRITE_LABELS = true;          % pieces.mat
WRITE_NII    = true;          % compressed NIfTI for Freeview
WRITE_TENSOR = true;          % voxelwise axes: axis_voxel.nii.gz + tensor_voxel.mat
WRITE_VOXEL_VIS = true;       % visualisation 1 meshes / stacks (its axes are always computed for tensor_voxel.mat)

% RGB TIF stacks (full volume, slices along dim3)
WRITE_TIF      = true;
TIF_BACKGROUND = 'tissue';                % 'tissue' (GM / WM in dark grays) | 'black'
TIF_GM_COLOR   = uint8([70 70 70]);
TIF_WM_COLOR   = uint8([35 35 35]);
ROTATE_UPRIGHT = true;                    % same per-volume rot90 as export_orient_rgb_tif.m
BAR_UM         = 5000;                    % 0 = no scale bar
BAR_THICK_PX   = 6;
BAR_MARGIN_PX  = 20;
BAR_COLOR      = uint8([255 255 255]);
COMPRESSION    = Tiff.Compression.LZW;

% Optic-axis overlay TIF stacks: fibers coloured from D.orient on the shared upright wheel (same
% mapping as export_orient_rgb_tif.m COMMON_WHEEL: vertical / toward the gyrus = red, horizontal =
% cyan), vessel / EPVS voxels painted with the hue of their structure-tensor en-face angle.
% Three stacks per volume: _overlay_vessel, _overlay_epvs, _overlay_combined.
WRITE_OVERLAY       = true;
OVERLAY_AXIS        = 'voxel';               % 'voxel' (visualisation 1) | 'branch' (visualisation 2)
ORIENT_FIELD        = 'orient';
ORIENT_UNITS        = 'deg';                 % 'deg' | 'rad'
FIBER_VALUE         = 'orient_rgb';          % fiber brightness: 'orient_rgb' (its max channel) | 'flat'
OVERLAY_FIBER_SCOPE = 'tissue';              % fibers shown in: 'tissue' (mask) | 'wm' | 'all'
FIBER_DIM           = 0.8;                   % fiber brightness factor (structures at full brightness)
MAX_INCL_DEG        = 45;                    % axes steeper than this out of the en-face plane -> INCL_COLOR
INCL_COLOR          = uint8([220 220 220]);
OVL_LOWCOH_COLOR    = uint8([70 70 70]);     % tube coherence < MIN_TUBE_COH
DRAW_EDGES          = true;                  % 1-px ring around each structure in every slice
VESSEL_EDGE_COLOR   = uint8([0 0 0]);
EPVS_EDGE_COLOR     = uint8([255 255 255]);

ROOT    = '/projectnb/npbssmic/ns/CAA/';
OUT_DIR = fullfile(ROOT, 'figures/orientation/vessel_isosurface', datestr(now, 'yyyymmdd_HHMMSS'));
if TEST_MODE
    SUBJECTS = {TEST_SUBJECT}; REGIONS = {TEST_REGION}; OUT_DIR = [OUT_DIR '_TEST'];
    fprintf('TEST MODE: %s %s, block %s voxels\n', TEST_SUBJECT, TEST_REGION, mat2str(TEST_BLOCK_VOX));
end
if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end

prm = struct('vox', VOX_UM, 'sigmaD', SIGMA_D_UM, 'sigmaI', SIGMA_I_UM, 'minCoh', MIN_TUBE_COH, ...
    'lowCol', LOWCOH_COLOR, 'gamma', RGB_GAMMA, 'skelMinBranch', SKEL_MIN_BRANCH_VOX, ...
    'bpRadius', BRANCHPT_RADIUS_VOX, 'minMarker', MIN_MARKER_VOX, 'wallVox', WALL_VOX, ...
    'zeroAxis', ORIENT_ZERO_AXIS, 'ccw', ORIENT_CCW, 'junction', JUNCTION_UM, 'ds', TENSOR_DOWNSAMPLE, ...
    'epvsAlpha', EPVS_ALPHA, 'epvsCore', EPVS_CORE_FRAC, ...
    'sheet', EPVS_SHEET, 'sheetPlan', SHEET_MIN_PLANARITY, 'sheetElong', SHEET_MIN_ELONG, ...
    'epvsBank', unique([SIGMA_I_UM(1) * sqrt(2) .^ (0:floor(2 * log2(EPVS_SIGMA_MAX_UM / SIGMA_I_UM(1)))), ...
                        EPVS_SIGMA_MAX_UM]));
tp = struct('vox', VOX_UM, 'comp', COMPRESSION, 'gmCol', TIF_GM_COLOR, 'wmCol', TIF_WM_COLOR, ...
    'barPx', round(BAR_UM / VOX_UM), 'barThick', BAR_THICK_PX, 'barMargin', BAR_MARGIN_PX, 'barCol', BAR_COLOR);
op = struct('units', ORIENT_UNITS, 'dim', FIBER_DIM, 'maxIncl', MAX_INCL_DEG, 'inclCol', INCL_COLOR, ...
    'lowCol', OVL_LOWCOH_COLOR, 'ring', DRAW_EDGES);
OVL_EDGE = [VESSEL_EDGE_COLOR; EPVS_EDGE_COLOR];
CLASS_NAME  = {'vessel', 'epvs'};
CLASS_LABEL = {'vessel', 'EPVS'};

%% 1. Data: use caa if present; load only missing control subjects --------------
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
for s = 1:numel(SUBJECTS)
    key = regexprep(lower(SUBJECTS{s}), '[^a-z0-9]', '');
    have = ~isempty(fieldnames(caa)) && ...
           any(strcmp(regexprep(lower(fieldnames(caa)), '[^a-z0-9]', ''), key));
    if ~have
        if exist(key, 'var') && isstruct(eval(key))          % e.g. a separate caa26 variable
            fprintf('Using %s from workspace.\n', key); caa.(key) = eval(key);
        else
            fprintf('Loading %s\n', upper(key));
            tmp = load(fullfile(ROOT, MAT_PATH.(key)), key);
            caa.(key) = tmp.(key); clear tmp
        end
    end
end

if COLOR_UPRIGHT && ~(ROTATE_UPRIGHT && RENDER_ROTATE_UPRIGHT)
    warning(['COLOR_UPRIGHT assumes upright TIFs and renders; with ROTATE_UPRIGHT or RENDER_ROTATE_UPRIGHT ' ...
        'off, R/G of turned volumes will not match their unrotated display.']);
end
write_color_key(fullfile(OUT_DIR, 'direction_color_key.png'), prm, 0, COLOR_UPRIGHT);   % one key for all volumes
if WRITE_OVERLAY, write_common_wheel(fullfile(OUT_DIR, 'colorwheel_common.png'), 501, 0.35); end

%% 2. Per subject x region -------------------------------------------------------
SUMMARY = table(); CLEAN = table();
pad = ceil(3 * max([SIGMA_I_UM, EPVS_AXIAL * EPVS_SIGMA_MAX_UM]) / VOX_UM) + 2;
for s = 1:numel(SUBJECTS)
    for r = 1:numel(REGIONS)
        sub = SUBJECTS{s}; reg = REGIONS{r}; base = sprintf('%s_%s', sub, reg);
        VOL_DIR = fullfile(OUT_DIR, base);                  % one subfolder per subject x region
        if ~exist(VOL_DIR, 'dir'), mkdir(VOL_DIR); end
        fprintf('\n%s %s\n', sub, reg); tV = tic;

        % ---- combined white-matter mask and class labels ----
        Vd = get_vol(caa, sub, reg);
        if TEST_MODE
            [Vd, tb] = crop_test_block(Vd, VESSEL_FIELD, TEST_BLOCK_VOX, TEST_CENTER_VOX);
            fprintf('  TEST block: dim1 %d-%d, dim2 %d-%d, dim3 %d-%d of the full volume\n', ...
                tb{1}([1 end]), tb{2}([1 end]), tb{3}([1 end]));
            fid = fopen(fullfile(VOL_DIR, 'TEST_BLOCK.txt'), 'w');
            fprintf(fid, 'Test block (full-volume voxel ranges): dim1 %d-%d, dim2 %d-%d, dim3 %d-%d\n', ...
                tb{1}([1 end]), tb{2}([1 end]), tb{3}([1 end]));
            fclose(fid);
        end
        szFull = size(Vd.(VESSEL_FIELD)); if numel(szFull) < 3, szFull(3) = 1; end
        scope = scope_mask(Vd, SCOPE, szFull);
        Mt = []; WMt = [];
        if WRITE_TIF && strcmp(TIF_BACKGROUND, 'tissue')
            if isfield(Vd, 'mask'), Mt = logical(Vd.mask); else, Mt = true(szFull); end
            WMt = logical(Vd.mask_wm) & Mt;
        end
        ORf = []; VALf = []; Mfib = [];                     % optic-axis overlay inputs
        if WRITE_OVERLAY
            if isfield(Vd, ORIENT_FIELD) && isequal(size3(Vd.(ORIENT_FIELD)), szFull)
                ORf = Vd.(ORIENT_FIELD);                    % no copy (copy-on-write)
                if strcmp(FIBER_VALUE, 'orient_rgb') && isfield(Vd, 'orient_rgb')
                    VALf = rgb_value(Vd.orient_rgb, szFull);
                end
                switch OVERLAY_FIBER_SCOPE
                    case 'wm'
                        Mfib = logical(Vd.mask_wm); if isfield(Vd, 'mask'), Mfib = Mfib & logical(Vd.mask); end
                    case 'tissue'
                        if isfield(Vd, 'mask'), Mfib = logical(Vd.mask); end
                end
            else
                warning('%s: no %s field matching the volume size; overlays skipped.', base, ORIENT_FIELD);
            end
        end
        ves = logical(Vd.(VESSEL_FIELD)) & scope;
        if isfield(Vd, 'epvs')
            epv = logical(Vd.epvs) & scope;
        else
            warning('%s: no epvs field; all structures are vessel.', base); epv = false(szFull);
        end
        clear Vd scope
        comb = bwareaopen(ves | epv, MIN_OBJ_VOX, 26);
        if ~any(comb(:)), warning('%s: no vessel or EPVS voxels in scope, skipped.', base); continue; end
        k_rot = 0; if ROTATE_UPRIGHT, k_rot = rot_k(sub, reg); end
        k_ren = 0; if RENDER_ROTATE_UPRIGHT, k_ren = rot_k(sub, reg); end
        swapRG = COLOR_UPRIGHT && mod(rot_k(sub, reg), 2) == 1;   % colours in the upright display frame
        if WRITE_PNG
            if COLOR_UPRIGHT    % same key for every volume
                write_color_key(fullfile(VOL_DIR, [base '_direction_color_key.png']), prm, 0, true);
            else
                write_color_key(fullfile(VOL_DIR, [base '_direction_color_key.png']), prm, k_ren, false);
            end
        end

        [r1, r2, r3] = bbox_ranges(comb, pad);
        combC = comb(r1, r2, r3); epvC = epv(r1, r2, r3) & combC; segC = ves(r1, r2, r3) & combC;
        clear comb epv ves
        off   = [r1(1) r2(1) r3(1)] - 1;
        szC   = size(combC); if numel(szC) < 3, szC(3) = 1; end

        % ---- remove EPVS mislabelled as vessel in the automatic segmentation ----
        nSegInE = nnz(segC & epvC);
        fprintf('  seg voxels inside the EPVS annotation (EPVS): %d\n', nSegInE);
        if EPVS_CLEAN && any(epvC(:)) && any(segC(:) & ~epvC(:))
            cpar = struct('band', CLEAN_BAND_VOX, 'openR', CLEAN_OPEN_R, 'minVox', MIN_OBJ_VOX, ...
                'fatR', CLEAN_FAT_R, 'fatCap', CLEAN_FAT_CAP_VOX, 'unannotR', CLEAN_UNANNOT_R);
            [vesK, remC, cst] = clean_vessel_seg(segC, epvC, cpar);
            fprintf(['  EPVS cleanup: seg outside EPVS %d voxels; removed %d (%.1f%%): wide spillover %d, ' ...
                'unannotated wide bodies %d, thin in band %d, components inside band %d, small at band %d -> %s\n'], ...
                cst.resid, cst.removed, 100 * cst.removed / max(cst.resid, 1), cst.fat, cst.unannot, ...
                cst.open, cst.band, cst.small, CLEAN_REMOVED);
            fprintf('  vessel radius (voxels, away from EPVS): median %.1f, 95th %.1f, 99th %.1f, max %.1f\n', cst.vesR);
            if CLEAN_FAT_R > 0 && cst.vesR(3) >= CLEAN_FAT_R
                warning(['%s: 1%% of vessels are at least as wide as CLEAN_FAT_R = %d voxels; where they meet an ' ...
                    'EPVS up to %d voxels of them are removed. Consider a larger CLEAN_FAT_R.'], base, ...
                    CLEAN_FAT_R, CLEAN_FAT_CAP_VOX);
            end
            if WRITE_CLEAN_QC
                write_clean_hist(fullfile(VOL_DIR, [base '_clean_distance_hist.png']), cst, CLEAN_BAND_VOX, ...
                    VOX_UM, sprintf('%s %s', sub, reg));
                if WRITE_NII
                    rIdx = find(remC);
                    write_nifti_sparse(fullfile(VOL_DIR, [base '_clean_removed.nii.gz']), szFull, off, szC, ...
                        rIdx, cst.why(rIdx), 'uint8', VOX_UM);
                    clear rIdx
                end
            end
            if strcmp(CLEAN_REMOVED, 'drop')
                combC = bwareaopen(vesK | epvC, MIN_OBJ_VOX, 26); epvC = epvC & combC;
            else
                epvC = (epvC | remC) & combC;
            end
            CLEAN = [CLEAN; table(string(sub), string(reg), nSegInE, cst.resid, cst.removed, cst.fat, ...
                cst.unannot, cst.open, cst.band, cst.small, cst.vesR(1), cst.vesR(2), cst.vesR(3), cst.vesR(4), ...
                'VariableNames', {'subject','region','seg_in_epvs','seg_outside_epvs','removed', ...
                'removed_wide_spillover','removed_unannotated_wide','removed_thin_in_band', ...
                'removed_components_in_band','removed_small_at_band','vessel_radius_median_vox', ...
                'vessel_radius_p95_vox','vessel_radius_p99_vox','vessel_radius_max_vox'})]; %#ok<AGROW>
            clear vesK remC cst
        end
        clear segC
        vesC  = combC & ~epvC;
        vIdx  = find(combC); nVx = numel(vIdx);
        cls   = 1 + double(epvC(vIdx));                     % 1 = vessel, 2 = EPVS
        rowOf = zeros(szC, 'uint32'); rowOf(vIdx) = 1:nVx;
        [~, nIdx] = bwdist(combC);                          % nearest combined voxel (wall assignment)
        fprintf('  combined mask: %d voxels (%d vessel, %d EPVS), crop %s\n', nVx, nnz(cls == 1), ...
            nnz(cls == 2), mat2str(szC));

        % ---- junction distance: each voxel to the nearest voxel of the other class (um) ----
        dJ = inf(nVx, 1);
        if any(epvC(:)) && any(vesC(:))
            dE = bwdist(epvC); dJ(cls == 1) = double(dE(vIdx(cls == 1))) * VOX_UM; clear dE
            dV = bwdist(vesC); dJ(cls == 2) = double(dV(vIdx(cls == 2))) * VOX_UM; clear dV
        end
        clear epvC vesC

        % ---- Visualisation 1: voxelwise tensor on the combined mask ----
        fprintf('  [%5.0f s] voxelwise structure tensor (combined mask) ...\n', toc(tV));
        vt = vessel_tensor(combC, vIdx, prm);
        axT = single(vt.t); axCoh = single(vt.coh); axSig = single(vt.sigma);
        clear vt

        % ---- Visualisation 2: watershed on the combined mask, pieces = branch x class ----
        fprintf('  [%5.0f s] watershed branch separation (combined mask) ...\n', toc(tV));
        [L0, nB0, sk] = branch_watershed(combC, prm);
        [~, ~, pid] = unique((double(L0(vIdx)) - 1) * 2 + cls);
        nP = max(pid);
        pClass  = accumarray(pid, cls, [nP 1], @max);
        pParent = accumarray(pid, double(L0(vIdx)), [nP 1], @max);
        clear L0
        L = zeros(szC, 'uint32'); L(vIdx) = pid;
        fprintf('  %d branches -> %d pieces (%d vessel, %d EPVS)\n', nB0, nP, nnz(pClass == 1), nnz(pClass == 2));
        isLocal = strcmp(BRANCH_MODE, 'local');
        E = [];
        if EPVS_AXIAL && any(cls == 2)
            fprintf('  [%5.0f s] EPVS centerline tensor (radius-adaptive sigma_i) ...\n', toc(tV));
            E = epvs_centerline_axis(combC, L, pParent, sk, nIdx, vIdx, cls, pid, prm, isLocal);
            axT(E.rows, :) = single(E.t); axCoh(E.rows) = single(E.coh); axSig(E.rows) = single(E.sigma);
            fprintf('  EPVS sigma_i (um): median %.0f, range %.0f-%.0f\n', median(E.sigma, 'omitnan'), ...
                min(E.sigma), max(E.sigma));
        end
        Bt = branch_tensor(combC, L, nP, nIdx, prm);
        Bt = piece_shape_axes(Bt, vIdx, pid, pClass, szC, prm);       % flat EPVS -> in-plane long axis
        fprintf('  EPVS pieces: %d tube, %d sheet (%d with a long axis), %d irregular\n', ...
            nnz(pClass == 2 & Bt.shape == "tube"), nnz(pClass == 2 & Bt.shape == "sheet"), ...
            nnz(pClass == 2 & Bt.shape == "sheet" & Bt.valid), nnz(pClass == 2 & Bt.shape == "irregular"));
        okV  = axCoh >= MIN_TUBE_COH;                                 % axis shown / valid (vis 1)
        fillS = false(nVx, 1);
        if EPVS_SHEET && EPVS_SHEET_FILL_VOXEL                         % low-coherence voxels of valid sheets
            fillS = cls == 2 & Bt.shape(pid) == "sheet" & Bt.valid(pid);
            fV = fillS & ~okV; axT(fV, :) = single(Bt.t(pid(fV), :)); okV(fV) = true;
            fprintf('  visualisation 1: %d low-coherence EPVS voxels take their sheet''s long axis\n', nnz(fV));
        end
        col1 = single(dir_rgb(axT, axCoh, prm, okV));
        if isLocal
            fprintf('  [%5.0f s] local tensor within each piece ...\n', toc(tV));
            skipP = false(nP, 1); if ~isempty(E), skipP = pClass == 2; end   % EPVS handled above
            vl = branch_local_tensor(combC, L, nP, nIdx, prm, vIdx, skipP);
            axB = single(vl.t); cohB = single(vl.coh); clear vl
            if ~isempty(E), axB(E.rows, :) = single(E.tOwn); cohB(E.rows) = single(E.cohOwn); end
            okB = cohB >= MIN_TUBE_COH;
            fB = fillS & ~okB; axB(fB, :) = single(Bt.t(pid(fB), :)); okB(fB) = true;
        else
            axB = single(Bt.t(pid, :)); cohB = single(Bt.coh(pid)); okB = Bt.valid(pid);
        end
        clear E fillS fV fB
        col2 = single(dir_rgb(axB, cohB, prm, okB));
        if swapRG   % |dim1| <-> |dim2|: R = vertical, G = horizontal on the upright (rot90) display
            col1 = col1(:, [2 1 3]); col2 = col2(:, [2 1 3]);
            fprintf('  colours in the upright display frame (R/G swapped, rot90 k = %d)\n', rot_k(sub, reg));
        end
        fprintf('  [%5.0f s] tensors done\n', toc(tV));
        clear nIdx

        T = branch_table(L, nP, sk, Bt, off, prm, pClass, pParent, pid, dJ, vIdx, CLASS_NAME);
        writetable(T, fullfile(VOL_DIR, [base '_pieces.csv']));
        clear sk
        if WRITE_NII
            write_nifti_sparse(fullfile(VOL_DIR, [base '_piece_labels.nii.gz']), szFull, off, szC, vIdx, pid, 'int32', VOX_UM);
            write_nifti_sparse(fullfile(VOL_DIR, [base '_class.nii.gz']), szFull, off, szC, vIdx, cls, 'uint8', VOX_UM);
            dJw = dJ; dJw(~isfinite(dJw)) = -1;
            write_nifti_sparse(fullfile(VOL_DIR, [base '_junction_dist.nii.gz']), szFull, off, szC, vIdx, dJw, 'single', VOX_UM);
            clear dJw
        end
        if WRITE_LABELS
            save(fullfile(VOL_DIR, [base '_pieces.mat']), 'L', 'pClass', 'pParent', 'off', 'szFull', 'VOX_UM', '-v7.3');
        end
        clear L
        if WRITE_TENSOR
            axW = axT; axW(~isfinite(axW)) = 0;
            write_nifti_sparse(fullfile(VOL_DIR, [base '_axis_voxel.nii.gz']), szFull, off, szC, vIdx, axW, 'single', VOX_UM);
            clear axW
            TV = tensor_struct(vIdx, szC, off, szFull, cls, axT, axCoh, axSig, axB, cohB, BRANCH_MODE, dJ, pid, prm, ...
                CLASS_NAME, okV, okB, Bt);
            TV.meta.subject = sub; TV.meta.region = reg; TV.meta.scope = SCOPE;
            TV.meta.epvs_axial = EPVS_AXIAL; TV.meta.epvs_alpha = EPVS_ALPHA;
            TV.meta.epvs_sigma_max_um = EPVS_SIGMA_MAX_UM; TV.meta.epvs_core_frac = EPVS_CORE_FRAC;
            TV.meta.vessel_field = VESSEL_FIELD; TV.meta.epvs_clean = EPVS_CLEAN;
            TV.meta.clean_band_vox = CLEAN_BAND_VOX; TV.meta.clean_open_r = CLEAN_OPEN_R;
            TV.meta.clean_fat_r = CLEAN_FAT_R; TV.meta.clean_fat_cap_vox = CLEAN_FAT_CAP_VOX;
            TV.meta.clean_unannot_r = CLEAN_UNANNOT_R;
            TV.meta.epvs_sheet = EPVS_SHEET; TV.meta.sheet_min_planarity = SHEET_MIN_PLANARITY;
            TV.meta.sheet_min_elong = SHEET_MIN_ELONG; TV.meta.epvs_sheet_fill_voxel = EPVS_SHEET_FILL_VOXEL;
            TV.meta.clean_removed = CLEAN_REMOVED;
            save(fullfile(VOL_DIR, [base '_tensor_voxel.mat']), 'TV', '-v7.3');
            fprintf('  wrote %s\n', fullfile(VOL_DIR, [base '_tensor_voxel.mat']));
            clear TV
        end
        if WRITE_OVERLAY && ~isempty(ORf)
            fprintf('  [%5.0f s] optic-axis overlays (%s axis) ...\n', toc(tV), OVERLAY_AXIS);
            if strcmp(OVERLAY_AXIS, 'branch'), axO = axB; okO = okB; else, axO = axT; okO = okV; end
            hueMap = common_hue_map(k_rot, ORIENT_ZERO_AXIS, ORIENT_CCW);
            C8o = overlay_colors(axO, okO, hueMap, prm, op); clear axO okO
            Lc = cell(1, 2);
            for c = 1:2
                rws = find(cls == c);
                Lc{c} = struct('vIdx', vIdx(rws), 'C', C8o(rws, :), 'edge', OVL_EDGE(c, :));
            end
            clear C8o rws
            OSF = {'_overlay_vessel', '_overlay_epvs', '_overlay_combined'}; SEL = {1, 2, [1 2]};
            for o = 1:3
                if all(cellfun(@(x) isempty(x.vIdx), Lc(SEL{o}))), continue; end
                write_overlay_stack(fullfile(VOL_DIR, [base OSF{o} '.tif']), szFull, off, szC, Lc(SEL{o}), ...
                    ORf, VALf, Mfib, hueMap, k_rot, tp, op);
            end
            clear Lc
        end
        clear axT axCoh axSig axB cohB okB ORf VALf Mfib

        % ---- split by class: meshes, stacks, renders ----
        for c = 1:2
            st = CLASS_NAME{c}; stl = CLASS_LABEL{c}; tag = sprintf('%s_%s', base, st);
            rows = find(cls == c);
            if isempty(rows), warning('%s: no %s voxels, skipped.', base, stl); continue; end
            fprintf(' %s: %d voxels\n', stl, numel(rows));
            vIdxC = vIdx(rows);
            segMC = false(szC); segMC(vIdxC) = true;
            [~, nIdxC] = bwdist(segMC);

            Ism = smooth_mask(segMC, ISO_SMOOTH_VOX); clear segMC
            [F, P] = mask_mesh(Ism, ISO_LEVEL, MESH_DOWNSAMPLE);
            Fr = F; Pr = P;
            if WRITE_PNG && size(F, 1) > RENDER_MAX_FACES
                dsR = MESH_DOWNSAMPLE * ceil(sqrt(size(F, 1) / RENDER_MAX_FACES));
                [Fr, Pr] = mask_mesh(Ism, ISO_LEVEL, dsR);
            end
            clear Ism
            vRow  = vertex_voxel(P,  nIdxC, rowOf);            % rows into the combined voxel list
            vRowR = vertex_voxel(Pr, nIdxC, rowOf); clear nIdxC
            Pum = (P + off - 1) * VOX_UM;
            fprintf('  mesh: %d faces (render mesh %d)\n', size(F, 1), size(Fr, 1));

            COL = {col1, col2}; SFX = {'_dir_voxel', '_dir_branch'};
            TTL = {'voxelwise structure tensor', sprintf('per watershed piece (%s)', BRANCH_MODE)};
            for v = 1 + ~WRITE_VOXEL_VIS : 2
                out = fullfile(VOL_DIR, [tag SFX{v}]); Cv = COL{v};
                if WRITE_PLY, write_ply([out '.ply'], Pum, F, Cv(vRow, :), COLOR_UPRIGHT, rot_k(sub, reg)); end
                if WRITE_TIF, write_rgb_stack([out '.tif'], szFull, off, szC, vIdxC, Cv(rows, :), Mt, WMt, k_rot, tp); end
                if WRITE_NII, write_nifti_rgb([out '.nii.gz'], szFull, off, szC, vIdxC, Cv(rows, :), VOX_UM); end
                if WRITE_PNG
                    render_views(Fr, Pr, Cv(vRowR, :), out, RENDER_VIEWS, VOX_UM, k_ren, szC, ...
                        sprintf('%s %s: %s axis, %s (combined vessel + EPVS tensor)', sub, reg, stl, TTL{v}));
                end
            end

            Tc = T(T.class == st, :);
            SUMMARY = [SUMMARY; table(string(sub), string(reg), string(st), numel(rows), mean(okV(rows)), ...
                mean(dJ(rows) <= JUNCTION_UM), height(Tc), median(Tc.nvox), median(Tc.skel_length_um), ...
                mean(Tc.valid_axis), mean(Tc.shape == "sheet"), size(F, 1), ...
                'VariableNames', {'subject','region','structure','n_vox','frac_voxel_axis_valid', ...
                'frac_vox_near_junction','n_pieces','median_piece_vox','median_piece_length_um', ...
                'frac_piece_axis_valid','frac_piece_sheet','n_faces'})]; %#ok<AGROW>
            clear F P Fr Pr Pum vRow vRowR vIdxC rows
        end
        clear combC rowOf vIdx cls dJ col1 col2 okV pid T Mt WMt
    end
end

disp(SUMMARY);
writetable(SUMMARY, fullfile(OUT_DIR, 'summary.csv'));
if ~isempty(CLEAN), disp(CLEAN); writetable(CLEAN, fullfile(OUT_DIR, 'clean_summary.csv')); end
fid = fopen(fullfile(OUT_DIR, 'README.txt'), 'w');
fprintf(fid, ['Vessel segmentation field: %s. EPVS cleanup: %d (removed voxels -> %s). (a) wide spillover: seg in ' ...
    'bodies of seg | epvs wider than a ball of radius %d voxels, connected to the annotation, within %d voxels of it; ' ...
    '(b) unannotated wide bodies: radius %d voxels (0 = off); (c) thin remnants: within %d voxels of the EPVS ' ...
    '(extended by a, b), seg not surviving an opening of radius %d, components inside the band and small ones ' ...
    'touching it. Counts and vessel radii in clean_summary.csv; removed voxels in <sub>_<reg>_clean_removed.nii.gz ' ...
    '(1 = a, 2 = b, 3 = c).\n'], VESSEL_FIELD, EPVS_CLEAN, CLEAN_REMOVED, CLEAN_FAT_R, CLEAN_FAT_CAP_VOX, ...
    CLEAN_UNANNOT_R, CLEAN_BAND_VOX, CLEAN_OPEN_R);
fprintf(fid, ['Combined mask = (seg | epvs) & %s, fragments < %d voxels removed. Structure tensor (sigma_d %g um, ' ...
    'sigma_i %s um), skeleton and watershed computed once on the combined mask; classes from the manual EPVS ' ...
    'annotation (EPVS = epvs; vessel = combined & ~epvs).\n' ...
    'Axis direction colour: R = |t.dim1|, G = |t.dim2|, B = |t.dim3| (dim3 = through-plane); gray = tube ' ...
    'coherence < %g. With COLOR_UPRIGHT (%d), colours are in the upright display frame for all volumes: ' ...
    'R = vertical (toward the gyrus), G = horizontal, B = through-plane, i.e. R/G swapped for volumes turned ' ...
    '90 deg for display; one key (direction_color_key.png) applies to every PLY, TIF, NIfTI RGB and PNG, ' ...
    'while geometry and axis vectors stay in the native voxel frame.\nPieces: marker-controlled watershed branches (markers = bwskel, MinBranchLength %d, minus ' ...
    'branch points dilated by %d voxel(s), pieces >= %d voxels) split at the EPVS boundary. Piece tensor = sum ' ...
    'of combined-mask gradient outer products over the piece''s wall voxels (<= %d voxels from the surface); ' ...
    'mode %s.\nJunction distance dJ = distance to the nearest voxel of the other class; near junction = ' ...
    'dJ <= %g um.\nPLY: binary, per-vertex RGB, um, x = dim1, y = dim2, z = dim3, voxel (1,1,1) at the origin. ' ...
    'TIF: full volume, slices along dim3, rot90 upright = %d, background %s. NIfTI: native grid, voxel (0,0,0) ' ...
    'at the origin, mm. pieces.mat: L occupies off(1)+(1:size(L,1)), off(2)+(1:size(L,2)), ' ...
    'off(3)+(1:size(L,3)) of a volume of size szFull; pClass 1 = vessel, 2 = EPVS.\n'], ...
    SCOPE, MIN_OBJ_VOX, SIGMA_D_UM, mat2str(SIGMA_I_UM), MIN_TUBE_COH, COLOR_UPRIGHT, SKEL_MIN_BRANCH_VOX, ...
    BRANCHPT_RADIUS_VOX, MIN_MARKER_VOX, WALL_VOX, BRANCH_MODE, JUNCTION_UM, ROTATE_UPRIGHT, TIF_BACKGROUND);
if WRITE_OVERLAY
    fprintf(fid, ['Overlays (<sub>_<reg>_overlay_{vessel,epvs,combined}.tif): fibers coloured from %s on the ' ...
        'shared upright wheel colorwheel_common.png (same as export_orient_rgb_tif.m COMMON_WHEEL; ' ...
        'brightness %s x %g, shown in %s); vessel / EPVS voxels coloured on the same wheel by the en-face ' ...
        'angle of the %s structure-tensor axis; light gray = inclined >= %g deg from the en-face plane, ' ...
        'dark gray = tube coherence < %g; rings: vessel = [%s], EPVS = [%s]. Same rot90 and scale bar as ' ...
        'the other TIFs.\n'], ORIENT_FIELD, FIBER_VALUE, FIBER_DIM, OVERLAY_FIBER_SCOPE, OVERLAY_AXIS, ...
        MAX_INCL_DEG, MIN_TUBE_COH, num2str(VESSEL_EDGE_COLOR), num2str(EPVS_EDGE_COLOR));
end
if EPVS_SHEET
    fprintf(fid, ['Flat EPVS: EPVS pieces with tube coherence < %g and planarity (mu3 - mu2)/(mu3 + mu2) >= %g are ' ...
        'sheets; their axis is the long axis of the piece within the sheet plane (PCA of voxel coordinates ' ...
        'projected onto the plane normal to the largest-eigenvalue direction), valid if in-plane elongation >= %g. ' ...
        'pieces.csv: shape, planarity, elongation, normal_dim1..3 (sheet normal). Voxel fill (vis 1 / local): %d.\n'], ...
        MIN_TUBE_COH, SHEET_MIN_PLANARITY, SHEET_MIN_ELONG, EPVS_SHEET_FILL_VOXEL);
end
if EPVS_AXIAL
    fprintf(fid, ['EPVS axes: tensor evaluated on core centerline voxels (skeleton radius >= %g x local ' ...
        'thickness) with sigma_i = alpha x local radius, alpha in %s chosen by max tube coherence, sigma_i ' ...
        'capped at %g um; each EPVS voxel takes the axis of the nearest centerline voxel of its watershed ' ...
        'branch (one axis per cross section). sigma_i_um in tensor_voxel.mat holds the EPVS scale used.\n'], ...
        EPVS_CORE_FRAC, mat2str(EPVS_ALPHA), EPVS_SIGMA_MAX_UM);
end
fclose(fid);
fprintf('\nDone. Output: %s\n', OUT_DIR);

%% ========================= Local functions ==================================

function [V, rg] = crop_test_block(V, refField, blk, ctr)
    % crop every volume field of V (same size as V.(refField); orient_rgb-style 4-D fields too) to a
    % block of size blk centred at ctr ([] = densest EPVS, else densest vessel segmentation)
    sz = size3(V.(refField));
    blk = min(blk, sz);
    if isempty(ctr)
        m = []; if isfield(V, 'epvs'), m = logical(V.epvs); end
        if isempty(m) || ~any(m(:)), m = logical(V.(refField)); end
        f  = max(1, floor(min(blk) / 2));               % density on a grid of f-voxel cubes
        Bc = block_mean(single(m), f); clear m
        k  = max(1, 2 * floor(blk / f / 2) + 1);         % ~block-sized box filter on that grid
        Bc = imboxfilt3(Bc, k, 'Padding', 0);
        [~, i] = max(Bc(:)); [c1, c2, c3] = ind2sub(size3(Bc), i);
        ctr = ([c1 c2 c3] - 0.5) * f;
    end
    lo = max(1, min(round(ctr - blk / 2), sz - blk + 1)); hi = lo + blk - 1;
    rg = {lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)};
    fn = fieldnames(V);
    for i = 1:numel(fn)
        x = V.(fn{i});
        if ~(isnumeric(x) || islogical(x)), continue; end
        s = size(x); s(end+1:4) = 1;
        if isequal(s(1:3), sz)                           % [X Y Z] or [X Y Z C]
            V.(fn{i}) = x(rg{1}, rg{2}, rg{3}, :);
        elseif s(3) == 3 && s(4) == sz(3) && isequal(s(1:2), sz(1:2))   % [X Y 3 Z]
            V.(fn{i}) = x(rg{1}, rg{2}, :, rg{3});
        end
    end
end

function m = scope_mask(Vd, sc, szFull)
    switch sc
        case 'wm',     m = logical(Vd.mask_wm); if isfield(Vd, 'mask'), m = m & logical(Vd.mask); end
        case 'tissue', if isfield(Vd, 'mask'), m = logical(Vd.mask); else, m = true(szFull); end
        otherwise,     m = true(szFull);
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

function [V, removed, st] = clean_vessel_seg(seg, E, c)
    % Vessel class from the automatic seg with EPVS remnants removed (R = seg & ~E is what plain
    % subtraction would call vessel). c: band, openR, minVox, fatR, fatCap, unannotR (voxels).
    %  a. wide spillover: R inside bodies of seg | E wider than a ball of radius fatR that are connected
    %     to the annotation, within fatCap of it;
    %  b. (unannotR > 0) R inside seg bodies wider than unannotR that touch no annotation;
    %  c. thin remnants: within 'band' of E | a | b, R not surviving an opening (sphere radius openR);
    %     components entirely inside the band and components < minVox touching it.
    % st.why: 1 = a, 2 = b, 3 = c for removed voxels (uint8 volume).
    R  = seg & ~E;
    dE = bwdist(E);
    fat = false(size(R));
    if c.fatR > 0
        O   = ball_open(seg | E, c.fatR);
        OE  = imreconstruct(E & O, O);                % wide bodies connected to the annotation
        fat = R & OE & dE <= c.fatCap;
        clear O OE
    end
    un = false(size(R));
    if c.unannotR > 0
        O2 = ball_open(seg, c.unannotR);
        O2 = O2 & ~imreconstruct(E & O2, O2);          % wide seg bodies touching no annotation
        un = R & O2 & ~fat;
        clear O2
    end
    R2   = R & ~fat & ~un;
    near = bwdist(E | fat | un) <= c.band;
    if c.openR > 0, thick = imopen(R2, strel('sphere', c.openR)); else, thick = R2; end
    V = (R2 & ~near) | (thick & near);
    st.open = nnz(R2 & near & ~thick);
    clear thick
    CC = bwconncomp(V, 26);
    nv    = cellfun(@numel, CC.PixelIdxList);
    allIn = cellfun(@(ix) all(near(ix)), CC.PixelIdxList);
    anyIn = cellfun(@(ix) any(near(ix)), CC.PixelIdxList);
    dropB = allIn; dropS = ~allIn & anyIn & nv < c.minVox;
    st.band  = sum(nv(dropB)); st.small = sum(nv(dropS));
    V(vertcat(CC.PixelIdxList{dropB | dropS})) = false;
    removed = R & ~V;
    st.fat = nnz(fat); st.unannot = nnz(un);
    st.resid = nnz(R); st.removed = nnz(removed);
    st.why = zeros(size(R), 'uint8');
    st.why(removed) = 3; st.why(un) = 2; st.why(fat) = 1;
    d = double(dE(R)); dk = double(dE(V));          % distance histograms (voxels), before / after
    st.hist = accumarray(min(ceil(d), 30), 1, [30 1]);
    st.histKept = accumarray(min(ceil(dk), 30), 1, [30 1]);
    % vessel radius: inscribed radius on the ridge (local maxima) of kept vessels > 10 voxels from EPVS
    Dv = bwdist(~V);
    rr = sort(double(Dv(V & dE > 10 & Dv >= imdilate(Dv, true(3, 3, 3)))));
    if isempty(rr), st.vesR = nan(1, 4);
    else, q = @(p) rr(max(1, ceil(p * numel(rr)))); st.vesR = [q(0.5) q(0.95) q(0.99) rr(end)];
    end
end

function O = ball_open(M, r)
    % Euclidean opening of M with a ball of radius r (voxels): union of all balls of radius r that fit in M
    O = bwdist(bwdist(~M) > r) <= r;
end

function write_clean_hist(fname, st, band, vox, ttl)
    % distance of vessel-segmentation voxels outside the EPVS to the nearest EPVS voxel
    f = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 900 500]); ax = axes(f);
    x = (1:30)';
    bar(ax, x, [st.hist, st.histKept], 1, 'grouped'); hold(ax, 'on');
    xline(ax, band + 0.5, 'k--', sprintf('band = %d vox (%g um)', band, band * vox), 'LabelVerticalAlignment', 'top');
    set(ax, 'YScale', 'log'); xlim(ax, [0.5 30.5]);
    xlabel(ax, sprintf('distance to nearest EPVS voxel (voxels of %g um; 30 = 30 or more)', vox));
    ylabel(ax, 'seg voxels outside EPVS'); legend(ax, {'before cleanup', 'kept as vessel'}, 'Location', 'northeast');
    title(ax, sprintf('%s: EPVS cleanup of the vessel segmentation', ttl), 'Interpreter', 'none');
    exportgraphics(f, fname, 'Resolution', 150); close(f);
end

function [r1, r2, r3] = bbox_ranges(m, pad)
    sz = size(m); if numel(sz) < 3, sz(3) = 1; end
    a1 = find(any(any(m, 2), 3)); a2 = find(any(any(m, 1), 3)); a3 = find(any(any(m, 1), 2));
    r1 = max(1, a1(1)-pad):min(sz(1), a1(end)+pad);
    r2 = max(1, a2(1)-pad):min(sz(2), a2(end)+pad);
    r3 = max(1, a3(1)-pad):min(sz(3), a3(end)+pad);
end

% ---- direction colour ----

function C = dir_rgb(t, coh, prm, ok)
    % RGB = |unit axis| components (dim1, dim2, dim3); axes not ok (default: coherence < minCoh) in prm.lowCol
    if nargin < 4, ok = coh >= prm.minCoh; end
    C = abs(t) ./ max(vecnorm(t, 2, 2), eps);
    if prm.gamma ~= 1, C = C .^ prm.gamma; end
    bad = ~ok | any(~isfinite(t), 2);
    C(bad, :) = repmat(prm.lowCol, nnz(bad), 1);
end

function write_color_key(fname, prm, k, upright)
    % colour sphere drawn in the same display frame as the renders (rot90 k in-plane); upright = true:
    % colours defined in the upright display frame (COLOR_UPRIGHT), drawn with k = 0, valid for all volumes
    if nargin < 4, upright = false; end
    if upright, k = 0; end
    [x, y, z] = sphere(200);                          % x = dim1, y = dim2, z = dim3 component
    C = reshape(dir_rgb([x(:) y(:) z(:)], ones(numel(x), 1), prm), [size(x) 3]);
    RC = [x(:) y(:)];                                 % [row col] components, rotated about the centre like rot90
    for s = 1:abs(k)
        if k > 0, RC = [-RC(:, 2), RC(:, 1)]; else, RC = [RC(:, 2), -RC(:, 1)]; end
    end
    rr = reshape(RC(:, 1), size(x)); cc = reshape(RC(:, 2), size(x));
    f = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 900 800]); ax = axes(f);
    surf(ax, cc, rr, z, C, 'EdgeColor', 'none'); set(ax, 'YDir', 'reverse');
    axis(ax, 'equal'); view(ax, [-35 30]); lighting(ax, 'gouraud'); camlight(ax, 'headlight');
    if upright        % colours already in the display frame: one key for every (upright) volume
        xlabel(ax, 'horizontal on screen (G)'); ylabel(ax, 'vertical on screen, toward gyrus (R)');
        zlabel(ax, 'through-plane (B)');
        title(ax, 'Axis direction (upright display frame): RGB = |vertical|, |horizontal|, |through-plane|');
    else
        if mod(k, 2) == 0
            xl = 'horizontal = dim2 (G)'; yl = 'vertical = dim1 (R)';
        else
            xl = 'horizontal = dim1 (R)'; yl = 'vertical = dim2 (G)';
        end
        xlabel(ax, xl); ylabel(ax, yl); zlabel(ax, 'dim3: through-plane (B)');
        title(ax, sprintf('Axis direction: RGB = |dim1|, |dim2|, |dim3| component (display rot90 k = %d)', k));
    end
    exportgraphics(f, fname, 'Resolution', 200); close(f);
end

% ---- meshes ----

function I = smooth_mask(seg, sm)
    if sm > 0, I = imgaussfilt3(single(seg), sm); else, I = single(seg); end
end

function [F, P] = mask_mesh(Ism, level, ds)
    % isosurface of the smoothed mask; P = vertex positions in voxel units (dim1, dim2, dim3)
    I = Ism;
    if ds > 1, I = imresize3(I, max(1, ceil(size(Ism) / ds)), 'linear'); end
    szD = size(I); if numel(szD) < 3, szD(3) = 1; end
    I = padarray(I, [1 1 1], 0);                      % closes surfaces at the crop edge
    [F, Q] = isosurface(I, level);                    % Q = [x y z] = [dim2 dim1 dim3], padded
    clear I
    P = Q(:, [2 1 3]) - 1;
    szO = size(Ism); if numel(szO) < 3, szO(3) = 1; end
    if ds > 1, P = (P - 0.5) .* (szO ./ szD) + 0.5; end
    F = F(:, [1 3 2]);                                % keep outward winding after the x/y swap
end

function row = vertex_voxel(P, nIdx, rowOf)
    % row (into the vessel-voxel list) of the vessel voxel nearest to each vertex
    sz = size(nIdx); if numel(sz) < 3, sz(3) = 1; end
    s  = min(max(round(P), 1), sz);
    li = sub2ind(sz, s(:,1), s(:,2), s(:,3));
    row = double(rowOf(nIdx(li)));
end

function write_ply(fname, P, F, C, colorUpright, k)
    % binary little-endian PLY with per-vertex RGB. Header comments record the colour frame for
    % render_orientation_spin.py: "color_upright 1" = colours in the upright display frame
    % (COLOR_UPRIGHT: R = vertical, G = horizontal, B = through-plane), 0 = voxel axes
    % (R = |dim1|, G = |dim2|, B = |dim3|); "rot90_k" = in-plane display turn of this volume.
    nVt = size(P, 1); nF = size(F, 1);
    fid = fopen(fname, 'w'); assert(fid > 0, 'Cannot write %s', fname);
    fprintf(fid, ['ply\nformat binary_little_endian 1.0\n' ...
        'comment vessel axis direction colour; units um; x = dim1, y = dim2, z = dim3\n' ...
        'comment color_upright %d\ncomment rot90_k %d\n' ...
        'element vertex %d\nproperty float x\nproperty float y\nproperty float z\n' ...
        'property uchar red\nproperty uchar green\nproperty uchar blue\n' ...
        'element face %d\nproperty list uchar int vertex_indices\nend_header\n'], ...
        double(logical(colorUpright)), k, nVt, nF);
    xyz = single(P)';
    fwrite(fid, [reshape(typecast(xyz(:), 'uint8'), 12, nVt); uint8(round(255 * min(max(C, 0), 1)))'], 'uint8');
    fi = int32(F - 1)';
    fwrite(fid, [repmat(uint8(3), 1, nF); reshape(typecast(fi(:), 'uint8'), 12, nF)], 'uint8');
    fclose(fid);
end

function render_views(F, P, C, base, views, vox, k, szC, ttl)
    % plot X = image columns, Y = image rows (reversed), Z = dim3, after rotating the in-plane
    % coordinates exactly like rot90(slice, k): the en-face view matches the rotated TIF stacks
    RC = rot_rc(P(:, 1:2), k, szC(1:2));
    f = figure('Visible', 'off', 'Color', 'k', 'Position', [50 50 1400 1100]);
    ax = axes(f, 'Color', 'k');
    patch(ax, 'Faces', F, 'Vertices', [RC(:, 2), RC(:, 1), P(:, 3)] * vox, 'FaceVertexCData', C, ...
        'FaceColor', 'interp', 'EdgeColor', 'none', 'FaceLighting', 'gouraud', 'BackFaceLighting', 'lit', ...
        'AmbientStrength', 0.45, 'DiffuseStrength', 0.7, 'SpecularStrength', 0.1);
    set(ax, 'YDir', 'reverse'); axis(ax, 'equal'); axis(ax, 'tight'); axis(ax, 'off');
    if k ~= 0, ttl = sprintf('%s | rot90 k = %d', ttl, k); end
    title(ax, ttl, 'Color', 'w', 'Interpreter', 'none');
    lt = camlight(ax, 'headlight');
    for i = 1:numel(views)
        view(ax, views{i}); camlight(lt, 'headlight');
        exportgraphics(f, sprintf('%s_view%d.png', base, i), 'Resolution', 200, 'BackgroundColor', 'k');
    end
    close(f);
end

function RC = rot_rc(RC, k, sz)
    % [row col] of a point after rot90(image of size sz, k)
    for s = 1:abs(k)
        if k > 0, RC = [sz(2) + 1 - RC(:, 2), RC(:, 1)];
        else,     RC = [RC(:, 2), sz(1) + 1 - RC(:, 1)];
        end
        sz = sz([2 1]);
    end
end

% ---- structure tensor ----

function vt = vessel_tensor(seg, aIdx, prm)
    % voxelwise tensor of the smoothed mask at aIdx; scale chosen per voxel by max tube coherence
    G = mask_gradient(seg, prm);
    A = idx2sub3(size(seg), aIdx);
    pairs = [1 1; 1 2; 1 3; 2 2; 2 3; 3 3];
    nA = numel(aIdx);
    vt = struct('t', nan(nA, 3), 'coh', -inf(nA, 1), 'sigma', nan(nA, 1));
    for k = 1:numel(prm.sigmaI)
        Jv = zeros(nA, 6);
        for p = 1:6
            Jv(:, p) = smooth_sample(G{pairs(p,1)} .* G{pairs(p,2)}, prm.sigmaI(k) / prm.vox, aIdx, A, prm.ds);
        end
        [t, coh] = tensor_axis(Jv);
        upd = coh > vt.coh;
        vt.t(upd, :) = t(upd, :); vt.coh(upd) = coh(upd); vt.sigma(upd) = prm.sigmaI(k);
    end
    vt.coh(~isfinite(vt.coh)) = NaN;
end

function A = idx2sub3(sz, idx)
    if numel(sz) < 3, sz(3) = 1; end
    [a1, a2, a3] = ind2sub(sz, idx); A = [a1 a2 a3];
end

function v = smooth_sample(X, sv, idx, A, useDS)
    % Gaussian (sigma sv voxels) of X sampled at idx / subscripts A. For sv >= 4 voxels (useDS), X is
    % block-averaged by f = 2^floor(log2(sv/2)), filtered with the matching sigma and interpolated.
    f = 1; if useDS, f = 2 ^ floor(log2(max(sv, 1) / 2)); end
    if f <= 1 || any(size(X) < 2 * f)
        Y = imgaussfilt3(X, sv); v = double(Y(idx)); return
    end
    B = imgaussfilt3(block_mean(X, f), sqrt(max(sv^2 - (f^2 - 1) / 12, 0.25)) / f);
    u = (A - 0.5) / f + 0.5;                        % voxel subscript -> block coordinate
    F = griddedInterpolant(B, 'linear', 'nearest');
    v = double(F(u(:,1), u(:,2), u(:,3)));
end

function B = block_mean(A, f)
    sz = size(A); if numel(sz) < 3, sz(3) = 1; end
    n = ceil(sz / f);
    if any(n * f ~= sz), A(n(1)*f, n(2)*f, n(3)*f) = 0; end
    A = reshape(A, f, n(1), f, n(2), f, n(3));
    B = reshape(sum(sum(sum(A, 1), 3), 5), n) / f^3;
end

function [t, coh, mu, nrm] = tensor_axis(Jv)
    % Jv: n x 6 [J11 J12 J13 J22 J23 J33]; smallest-eigenvalue eigenvector (axis), tube coherence,
    % sorted eigenvalues mu (ascending) and the largest-eigenvalue eigenvector nrm (sheet normal)
    n = size(Jv, 1);
    J = zeros(3, 3, n);
    J(1,1,:) = Jv(:,1); J(1,2,:) = Jv(:,2); J(1,3,:) = Jv(:,3);
    J(2,1,:) = Jv(:,2); J(2,2,:) = Jv(:,4); J(2,3,:) = Jv(:,5);
    J(3,1,:) = Jv(:,3); J(3,2,:) = Jv(:,5); J(3,3,:) = Jv(:,6);
    if exist('pageeig', 'builtin') || exist('pageeig', 'file')
        [Vp, Lp] = pageeig(J);
        mu = [squeeze(Lp(1,1,:)), squeeze(Lp(2,2,:)), squeeze(Lp(3,3,:))];
        if n == 1, mu = mu(:)'; end
        [mu, o] = sort(real(mu), 2, 'ascend');
        base = (0:n-1)' * 9 + (o(:,1) - 1) * 3;
        t = real(Vp(base + [1 2 3]));
        base = (0:n-1)' * 9 + (o(:,3) - 1) * 3;
        nrm = real(Vp(base + [1 2 3]));
    else
        t = nan(n, 3); mu = nan(n, 3); nrm = nan(n, 3);
        for i = 1:n
            [Ve, L] = eig(J(:,:,i));
            [mi, o] = sort(diag(L), 'ascend');
            mu(i,:) = mi'; t(i,:) = Ve(:, o(1))'; nrm(i,:) = Ve(:, o(3))';
        end
    end
    coh = (mu(:,2) - mu(:,1)) ./ (mu(:,2) + mu(:,1) + eps);
    coh(all(Jv == 0, 2)) = NaN;
end

function G = mask_gradient(seg, prm)
    Is = imgaussfilt3(single(seg), prm.sigmaD / prm.vox);
    [g2, g1, g3] = gradient(Is);
    G = {g1, g2, g3};
end

% ---- branches ----

function [L, nB, sk] = branch_watershed(seg, prm)
    % marker-controlled watershed on -(distance to wall); markers = skeleton minus branch points
    sk = bwskel(seg, 'MinBranchLength', prm.skelMinBranch);
    bp = bwmorph3(sk, 'branchpoints');
    r  = prm.bpRadius;
    if r > 0, bp = imdilate(bp, true(2*r + 1, 2*r + 1, 2*r + 1)); end
    M  = bwareaopen(sk & ~bp, prm.minMarker, 26); clear bp
    D  = bwdist(~seg);
    % every connected vessel component needs a marker: add its deepest voxel where missing
    CC = bwlabeln(seg, 26); nCC = max(CC(:));
    has = false(nCC, 1); has(unique(CC(M))) = true;
    if ~all(has)
        idx = find(seg); [~, o] = sort(D(idx), 'descend'); idx = idx(o);
        [cc, first] = unique(CC(idx), 'stable');
        M(idx(first(~has(cc)))) = true;
    end
    clear CC
    W = imimposemin(-D, M); clear D M
    W(~seg) = max(W(isfinite(W))) + 1;
    Lw = watershed(W, 26); clear W
    Lw(~seg) = 0;
    gap = seg & Lw == 0;                              % watershed lines inside vessels
    if any(gap(:))
        [~, ni] = bwdist(Lw > 0);
        Lw(gap) = Lw(ni(gap)); clear ni
    end
    [~, ~, j] = unique(double(Lw(seg))); clear Lw
    L = zeros(size(seg), 'uint32'); L(seg) = j;
    nB = max([j; 0]);
end

function [wIdx, wLab] = wall_voxels(seg, L, nIdx, wv)
    % voxels within wv of the vessel surface (both sides), labelled by the nearest vessel voxel's branch
    wall = (~seg & bwdist(seg) <= wv) | (seg & bwdist(~seg) <= wv);
    wIdx = find(wall); clear wall
    src = double(wIdx); outside = ~seg(wIdx);
    src(outside) = double(nIdx(wIdx(outside)));
    wLab = double(L(src));
    ok = wLab > 0; wIdx = wIdx(ok); wLab = wLab(ok);
end

function B = branch_tensor(seg, L, nB, nIdx, prm)
    % one structure tensor per branch: gradient outer products summed over the branch's wall voxels
    [wIdx, wLab] = wall_voxels(seg, L, nIdx, prm.wallVox);
    G = mask_gradient(seg, prm);
    pairs = [1 1; 1 2; 1 3; 2 2; 2 3; 3 3];
    Jv = zeros(nB, 6);
    for p = 1:6
        Jv(:, p) = accumarray(wLab, double(G{pairs(p,1)}(wIdx)) .* double(G{pairs(p,2)}(wIdx)), [nB 1]);
    end
    [B.t, B.coh, B.mu, B.n] = tensor_axis(Jv);
    B.nWall = accumarray(wLab, 1, [nB 1]);
end

function B = piece_shape_axes(B, vIdx, pid, pClass, sz, prm)
    % Shape class per piece and, for flat EPVS pieces, the long axis within the sheet plane.
    % tube: tube coherence >= minCoh (tensor axis); sheet: EPVS with coherence < minCoh and planarity
    % (mu3 - mu2)/(mu3 + mu2) >= sheetPlan -> axis = first principal direction of the piece's voxel
    % coordinates projected onto the plane normal to B.n, valid if elongation >= sheetElong;
    % irregular: everything else with low coherence (gray).
    nP = numel(B.coh);
    B.tTensor = B.t;
    B.planarity = (B.mu(:,3) - B.mu(:,2)) ./ (B.mu(:,3) + B.mu(:,2) + eps);
    B.elong = nan(nP, 1);
    B.valid = B.coh >= prm.minCoh;
    B.shape = repmat("irregular", nP, 1); B.shape(B.valid) = "tube";
    if ~prm.sheet, return; end
    cand = find(pClass == 2 & ~B.valid & B.planarity >= prm.sheetPlan & all(isfinite(B.n), 2));
    if isempty(cand), return; end
    A = idx2sub3(sz, vIdx);
    rowsP = accumarray(pid, (1:numel(pid))', [nP 1], @(x) {x});
    for k = cand'
        r = rowsP{k}; if numel(r) < 4, continue; end
        nk = B.n(k, :)' / norm(B.n(k, :));
        Q  = null(nk');                               % 3 x 2 orthonormal basis of the sheet plane
        Y  = (A(r, :) - mean(A(r, :), 1)) * Q;
        [W, Lm] = eig((Y' * Y) / size(Y, 1));
        [lam, o] = sort(diag(Lm), 'descend');
        l = Q * W(:, o(1));
        B.t(k, :) = l' / norm(l);
        B.elong(k) = sqrt(lam(1) / max(lam(2), eps));
        B.shape(k) = "sheet";
        B.valid(k) = B.elong(k) >= prm.sheetElong;
    end
end

function vt = branch_local_tensor(seg, L, nB, nIdx, prm, vIdx, skip)
    % voxelwise tensor using only the wall gradients of the voxel's own branch; pieces with skip = true
    % are left NaN (filled by the caller, e.g. the EPVS centerline tensor)
    if nargin < 7 || isempty(skip), skip = false(nB, 1); end
    sz = size(seg); if numel(sz) < 3, sz(3) = 1; end
    [wIdx, wLab] = wall_voxels(seg, L, nIdx, prm.wallVox);
    G = mask_gradient(seg, prm);
    wallLab = zeros(sz, 'uint32'); wallLab(wIdx) = wLab; clear wIdx wLab
    labV = double(L(vIdx)); nV = numel(vIdx);
    rowsB = accumarray(labV, (1:nV)', [nB 1], @(x) {x});
    vt = struct('t', nan(nV, 3), 'coh', -inf(nV, 1));
    pad = ceil(3 * max(prm.sigmaI) / prm.vox) + 1;
    pairs = [1 1; 1 2; 1 3; 2 2; 2 3; 3 3];
    for k = 1:nB
        rows = rowsB{k}; if isempty(rows) || skip(k), continue; end
        [a1, a2, a3] = ind2sub(sz, vIdx(rows));
        lo = max([min(a1) min(a2) min(a3)] - pad, 1); hi = min([max(a1) max(a2) max(a3)] + pad, sz);
        rg = {lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)};
        w  = single(wallLab(rg{:}) == k);
        gc = {G{1}(rg{:}), G{2}(rg{:}), G{3}(rg{:})};   % w restricts the products to this branch's wall
        Al = [a1 - lo(1) + 1, a2 - lo(2) + 1, a3 - lo(3) + 1];
        ci = sub2ind(hi - lo + 1, Al(:,1), Al(:,2), Al(:,3));
        Pp = cell(1, 6);
        for p = 1:6, Pp{p} = w .* gc{pairs(p,1)} .* gc{pairs(p,2)}; end   % products once, all scales
        for q = 1:numel(prm.sigmaI)
            Jv = zeros(numel(rows), 6);
            for p = 1:6
                Jv(:, p) = smooth_sample(Pp{p}, prm.sigmaI(q) / prm.vox, ci, Al, prm.ds);
            end
            [t, coh] = tensor_axis(Jv);
            upd = coh > vt.coh(rows);
            vt.t(rows(upd), :) = t(upd, :); vt.coh(rows(upd)) = coh(upd);
        end
    end
    vt.coh(~isfinite(vt.coh)) = NaN;
end

% ---- EPVS: centerline-anchored, radius-adaptive tensor ----

function E = epvs_centerline_axis(seg, L, pParent, sk, nIdx, vIdx, cls, pid, prm, doOwn)
    % Every EPVS voxel takes the structure-tensor axis of its nearest core centerline voxel of the
    % same watershed branch, so each cross section shares one axis and the axis changes only along
    % the centerline. At each centerline voxel sigma_i = alpha x local radius (prm.epvsAlpha, max
    % tube coherence). t/coh/sigma: gradients of all walls (visualisation 1); tOwn/cohOwn (doOwn):
    % gradients of the EPVS piece's own wall only (visualisation 2, 'local').
    sz = size(seg); if numel(sz) < 3, sz(3) = 1; end
    eRows = find(cls == 2); nE = numel(eRows);
    E = struct('rows', eRows, 't', nan(nE, 3), 'coh', nan(nE, 1), 'sigma', nan(nE, 1), ...
        'tOwn', nan(nE, 3), 'cohOwn', nan(nE, 1));
    if nE == 0, return; end
    D = bwdist(~seg);                                   % inscribed radius (voxels)
    G = mask_gradient(seg, prm);
    wallLab = [];
    if doOwn
        [wIdx, wLab] = wall_voxels(seg, L, nIdx, prm.wallVox);
        wallLab = zeros(sz, 'uint32'); wallLab(wIdx) = wLab; clear wIdx wLab
    end
    pairs = [1 1; 1 2; 1 3; 2 2; 2 3; 3 3];
    nB = max(pParent);
    eIdx = vIdx(eRows); ePar = pParent(pid(eRows));
    eByB = accumarray(ePar(:), (1:nE)', [nB 1], @(x) {x});
    skIdx = find(sk & L > 0);
    if isempty(skIdx)
        sByB = cell(nB, 1);
    else
        sByB = accumarray(pParent(double(L(skIdx))), (1:numel(skIdx))', [nB 1], @(x) {x});
    end
    for b = find(~cellfun(@isempty, eByB))'
        er = eByB{b};
        Ae = idx2sub3(sz, eIdx(er));
        s = skIdx(sByB{b}); As = zeros(0, 3); lt = zeros(0, 1);
        if ~isempty(s)                                  % centerline of this branch near its EPVS part
            As = idx2sub3(sz, s);
            m  = ceil(double(max(D(eIdx(er))))) + 1;
            keep = all(As >= min(Ae, [], 1) - m & As <= max(Ae, [], 1) + m, 2);
            As = As(keep, :); s = s(keep);
        end
        if ~isempty(s)                                  % drop spurs: keep core centerline voxels
            r  = double(D(s));
            lt = sphere_cover_thickness(As, r);
            core = r >= prm.epvsCore * lt;
            As = As(core, :); lt = lt(core);
        end
        if isempty(lt)                                  % no centerline: deepest EPVS voxel of the branch
            [rmax, i] = max(D(eIdx(er))); As = Ae(i, :); lt = double(rmax);
        end
        near = nearest_point(Ae, As);
        [u, ~, j] = unique(near);                       % evaluate only the centerline voxels in use
        As = As(u, :); Rum = max(lt(u) - 0.5, 0.5) * prm.vox;
        sMax = min(max(Rum) * max(prm.epvsAlpha), prm.epvsBank(end));
        pd = ceil(3 * sMax / prm.vox) + 1;
        lo = max(min(As, [], 1) - pd, 1); hi = min(max(As, [], 1) + pd, sz);
        rg = {lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)};
        Al = As - lo + 1; szb = hi - lo + 1;
        Pp = cell(1, 6);
        for p = 1:6, Pp{p} = G{pairs(p,1)}(rg{:}) .* G{pairs(p,2)}(rg{:}); end
        [t, coh, sg] = centerline_tensor(Pp, Al, szb, Rum, prm);
        E.t(er, :) = t(j, :); E.coh(er) = coh(j); E.sigma(er) = sg(j);
        if doOwn
            w = single(wallLab(rg{:}) == pid(eRows(er(1))));   % the branch's EPVS piece wall
            for p = 1:6, Pp{p} = w .* Pp{p}; end
            [t, coh] = centerline_tensor(Pp, Al, szb, Rum, prm);
            E.tOwn(er, :) = t(j, :); E.cohOwn(er) = coh(j);
        end
    end
end

function [t, coh, sig] = centerline_tensor(Pp, A, szb, Rum, prm)
    % tensor at points A with sigma = alpha x Rum for each alpha in prm.epvsAlpha; J interpolated
    % linearly in log(sigma) between the bracketing scales of prm.epvsBank; max tube coherence kept
    n = size(A, 1);
    bank = prm.epvsBank;
    S = min(max(Rum(:) * prm.epvsAlpha(:)', bank(1)), bank(end));    % n x nAlpha (um)
    q1 = find(bank <= min(S(:)), 1, 'last'); q2 = find(bank >= max(S(:)), 1, 'first');
    bank = bank(q1:q2); nq = numel(bank);
    idx = sub2ind(szb, A(:,1), A(:,2), A(:,3));
    Jb = zeros(n, 6, nq);
    for q = 1:nq
        for p = 1:6
            Jb(:, p, q) = smooth_sample(Pp{p}, bank(q) / prm.vox, idx, A, prm.ds);
        end
    end
    t = nan(n, 3); coh = -inf(n, 1); sig = nan(n, 1);
    for a = 1:size(S, 2)
        if nq == 1
            J = Jb(:, :, 1);
        else
            fi = interp1(log(bank), 1:nq, log(S(:, a)));
            j0 = min(max(floor(fi), 1), nq - 1); w = fi - j0;
            J = zeros(n, 6);
            for p = 1:6
                J(:, p) = (1 - w) .* Jb(sub2ind(size(Jb), (1:n)', repmat(p, n, 1), j0)) + ...
                               w .* Jb(sub2ind(size(Jb), (1:n)', repmat(p, n, 1), j0 + 1));
            end
        end
        [ta, ca] = tensor_axis(J);
        upd = ca > coh;
        t(upd, :) = ta(upd, :); coh(upd) = ca(upd); sig(upd) = S(upd, a);
    end
    coh(~isfinite(coh)) = NaN;
end

function LT = sphere_cover_thickness(S, r)
    % local thickness on the skeleton: LT(i) = largest inscribed radius r(j) whose sphere (centre
    % S(j,:)) contains S(i,:). Spur voxels near the wall inherit the radius of the main centerline.
    n = numel(r); LT = r(:); rr = r(:)';
    blk = max(1, floor(4e6 / n));
    for a = 1:blk:n
        b = min(n, a + blk - 1);
        d2 = (S(a:b,1) - S(:,1)').^2 + (S(a:b,2) - S(:,2)').^2 + (S(a:b,3) - S(:,3)').^2;
        LT(a:b) = max(rr .* (d2 <= rr.^2), [], 2);
    end
end

function near = nearest_point(A, S)
    % index into S of the nearest point to each row of A (chunked, no toolbox)
    n = size(A, 1); near = ones(n, 1);
    if size(S, 1) == 1, return; end
    blk = max(1, floor(4e6 / size(S, 1)));
    for a = 1:blk:n
        b = min(n, a + blk - 1);
        d2 = (A(a:b,1) - S(:,1)').^2 + (A(a:b,2) - S(:,2)').^2 + (A(a:b,3) - S(:,3)').^2;
        [~, near(a:b)] = min(d2, [], 2);
    end
end

function T = branch_table(L, nP, sk, Bt, off, prm, pClass, pParent, pid, dJ, vIdx, names)
    % one row per piece (watershed branch x class)
    [a1, a2, a3] = ind2sub(size(L), vIdx);
    n = accumarray(pid, 1, [nP 1]);
    c = [accumarray(pid, a1, [nP 1]), accumarray(pid, a2, [nP 1]), accumarray(pid, a3, [nP 1])] ./ n;
    c = (c + off - 1) * prm.vox;
    skl  = accumarray(double(L(sk & L > 0)), 1, [nP 1]) * prm.vox;
    minJ = accumarray(pid, dJ, [nP 1], @min);
    nearJ = accumarray(pid, double(dJ <= prm.junction), [nP 1]) ./ n;
    t = Bt.t;                                         % tube: tensor axis; sheet: in-plane long axis
    thE  = rad2deg(display_to_conv(atan2(-t(:,1), t(:,2)), prm.zeroAxis, prm.ccw));
    incl = asind(min(1, abs(t(:,3)))); incl(any(~isfinite(t), 2)) = NaN;
    nr = Bt.n; nr(Bt.shape ~= "sheet", :) = NaN;      % sheet normal (sheets only)
    cn = names(pClass); cn = string(cn(:));
    T = table((1:nP)', pParent, cn, n, n * prm.vox^3, skl, c(:,1), c(:,2), c(:,3), t(:,1), t(:,2), t(:,3), ...
        thE, incl, Bt.coh, Bt.valid, Bt.shape, Bt.planarity, Bt.elong, nr(:,1), nr(:,2), nr(:,3), ...
        Bt.nWall, minJ, nearJ, ...
        'VariableNames', {'piece_id','parent_branch_id','class','nvox','vol_um3','skel_length_um', ...
        'centroid_dim1_um','centroid_dim2_um','centroid_dim3_um','t_dim1','t_dim2','t_dim3', ...
        'enface_angle_deg','incl_deg','tube_coh','valid_axis','shape','planarity','elongation', ...
        'normal_dim1','normal_dim2','normal_dim3','n_wall_vox','min_junction_dist_um', ...
        'frac_vox_near_junction'});
end

function TV = tensor_struct(vIdx, szC, off, szFull, cls, axT, axCoh, axSig, axB, cohB, mode, dJ, pid, prm, names, ...
        okT, okB, Bt)
    % voxelwise tensor results split by class; subscripts and indices refer to the full volume
    [a1, a2, a3] = ind2sub(szC, vIdx);
    sub3 = int32([a1 + off(1), a2 + off(2), a3 + off(3)]); clear a1 a2 a3
    idx  = uint64(sub2ind(szFull, double(sub3(:,1)), double(sub3(:,2)), double(sub3(:,3))));
    thE  = single(rad2deg(display_to_conv(atan2(-double(axT(:,1)), double(axT(:,2))), prm.zeroAxis, prm.ccw)));
    incl = single(asind(min(1, abs(double(axT(:,3))))));
    bad  = any(~isfinite(axT), 2); thE(bad) = NaN; incl(bad) = NaN;
    thB  = single(rad2deg(display_to_conv(atan2(-double(axB(:,1)), double(axB(:,2))), prm.zeroAxis, prm.ccw)));
    inclB = single(asind(min(1, abs(double(axB(:,3))))));
    bad  = any(~isfinite(axB), 2); thB(bad) = NaN; inclB(bad) = NaN;
    for c = 1:numel(names)
        m = cls == c;
        TV.(names{c}) = struct('idx', idx(m), 'sub', sub3(m, :), 'axis', axT(m, :), ...
            'enface_angle_deg', thE(m), 'incl_deg', incl(m), 'tube_coh', axCoh(m), ...
            'valid', okT(m), 'sigma_i_um', axSig(m), ...
            'junction_dist_um', single(dJ(m)), 'piece_id', uint32(pid(m)), ...
            'axis_piece', axB(m, :), 'enface_angle_piece_deg', thB(m), 'incl_piece_deg', inclB(m), ...
            'tube_coh_piece', cohB(m), 'valid_piece', okB(m), ...
            'piece_shape', uint8(1 * (Bt.shape(pid(m)) == "tube") + 2 * (Bt.shape(pid(m)) == "sheet") + ...
                                 3 * (Bt.shape(pid(m)) == "irregular")));
    end
    TV.meta = struct('size', szFull, 'vox_um', prm.vox, 'sigma_d_um', prm.sigmaD, 'sigma_i_um', prm.sigmaI, ...
        'min_tube_coh', prm.minCoh, 'orient_zero_axis', prm.zeroAxis, 'orient_ccw', prm.ccw, 'piece_mode', mode, ...
        'notes', ['axis = smallest-eigenvalue eigenvector of the structure tensor of the combined ' ...
        '(seg | epvs) & WM mask, columns (dim1, dim2, dim3), sign arbitrary; enface_angle_deg in the ' ...
        'D.orient convention; incl_deg = angle from the en-face plane; junction_dist_um = distance to ' ...
        'the other class (Inf if absent); piece_id matches <sub>_<reg>_pieces.csv. *_piece fields = visualisation 2 ' ...
        '(piece_mode local: voxelwise axis from the voxel''s own piece wall only; branch: the piece axis). ' ...
        'valid / valid_piece: axis shown (coherence >= min_tube_coh, or the long axis of a valid flat-EPVS sheet); ' ...
        'piece_shape: 1 = tube, 2 = sheet, 3 = irregular.']);
end

% ---- NIfTI (written directly, then gzipped; no toolbox needed) ----

function write_nifti_rgb(fname, szFull, off, szC, vIdx, C, voxUm)
    % uint8 [dim1 dim2 dim3 3]: frame c = colour channel c of the shown voxels, 0 elsewhere
    [a1, a2, a3] = ind2sub(szC, vIdx);
    li2 = sub2ind(szFull(1:2), a1 + off(1), a2 + off(2)); a3 = a3 + off(3); clear a1 a2
    C8  = uint8(round(255 * min(max(C, 0), 1)));
    cnt = accumarray(a3, 1, [szFull(3) 1]); st = [0; cumsum(cnt)];
    raw = fname(1:end-3);
    fid = nifti_open(raw, [szFull 3], 2, 8, voxUm / 1000);
    for c = 1:3
        for z = 1:szFull(3)
            sl = zeros(szFull(1), szFull(2), 'uint8');
            ii = st(z)+1 : st(z+1); sl(li2(ii)) = C8(ii, c);
            fwrite(fid, sl, 'uint8');
        end
    end
    fclose(fid); gzip_replace(raw);
    fprintf('  wrote %s\n', fname);
end

function write_nifti_sparse(fname, szFull, off, szC, vIdx, vals, cls, voxUm)
    % values at the cropped voxels vIdx placed into a full-size volume; cls: 'uint8' | 'int32' | 'single'
    switch cls
        case 'uint8',  code = [2 8];   prec = 'uint8';
        case 'int32',  code = [8 32];  prec = 'int32';
        case 'single', code = [16 32]; prec = 'float32';
    end
    [a1, a2, a3] = ind2sub(szC, vIdx);
    li2 = sub2ind(szFull(1:2), a1 + off(1), a2 + off(2)); a3 = a3 + off(3); clear a1 a2
    cnt = accumarray(a3, 1, [szFull(3) 1]); st = [0; cumsum(cnt)];
    vals = cast(vals, cls);
    raw = fname(1:end-3);
    nFr = size(vals, 2); dims = szFull; if nFr > 1, dims = [szFull nFr]; end   % columns = frames
    fid = nifti_open(raw, dims, code(1), code(2), voxUm / 1000);
    for f = 1:nFr
        for z = 1:szFull(3)
            sl = zeros(szFull(1), szFull(2), cls);
            ii = st(z)+1 : st(z+1); sl(li2(ii)) = vals(ii, f);
            fwrite(fid, sl, prec);
        end
    end
    fclose(fid); gzip_replace(raw);
    fprintf('  wrote %s\n', fname);
end

function fid = nifti_open(raw, dims, dtype, bitpix, voxMm)
    % NIfTI-1 single file: 348-byte header + 4-byte extension flag; sform/qform = diag(voxMm),
    % voxel (0,0,0) at the origin (consistent with the PLY coordinates); units mm
    fid = fopen(raw, 'w', 'ieee-le'); assert(fid > 0, 'Cannot write %s', raw);
    dim = ones(1, 8); dim(1) = numel(dims); dim(2:numel(dims)+1) = dims;
    fwrite(fid, 348, 'int32');
    fwrite(fid, zeros(1, 28), 'uint8');                 % data_type, db_name
    fwrite(fid, 0, 'int32'); fwrite(fid, 0, 'int16');   % extents, session_error
    fwrite(fid, [double('r') 0], 'uint8');              % regular, dim_info
    fwrite(fid, dim, 'int16');
    fwrite(fid, [0 0 0], 'float32');                    % intent_p1..3
    fwrite(fid, [0 dtype bitpix 0], 'int16');           % intent_code, datatype, bitpix, slice_start
    fwrite(fid, [1 voxMm voxMm voxMm 1 1 1 1], 'float32');   % pixdim (qfac = 1)
    fwrite(fid, [352 1 0], 'float32');                  % vox_offset, scl_slope, scl_inter
    fwrite(fid, 0, 'int16'); fwrite(fid, [0 2], 'uint8');    % slice_end, slice_code, xyzt_units = mm
    fwrite(fid, [0 0 0 0], 'float32');                  % cal_max, cal_min, slice_duration, toffset
    fwrite(fid, [0 0], 'int32');                        % glmax, glmin
    d = zeros(1, 80); t = double('as-PSOCT structure-tensor axis'); d(1:numel(t)) = t;
    fwrite(fid, d, 'uint8'); fwrite(fid, zeros(1, 24), 'uint8');   % descrip, aux_file
    fwrite(fid, [1 1], 'int16');                        % qform_code, sform_code (scanner)
    fwrite(fid, zeros(1, 6), 'float32');                % quatern_b/c/d, qoffset_x/y/z
    fwrite(fid, [voxMm 0 0 0, 0 voxMm 0 0, 0 0 voxMm 0], 'float32');   % srow_x/y/z
    fwrite(fid, zeros(1, 16), 'uint8');                 % intent_name
    fwrite(fid, [double('n+1') 0], 'uint8');            % magic
    fwrite(fid, [0 0 0 0], 'uint8');                    % no extensions
end

function gzip_replace(raw)
    % pigz (parallel gzip) when available, else MATLAB gzip
    persistent usePigz
    if isempty(usePigz), [st, ~] = system('command -v pigz'); usePigz = st == 0; end
    if usePigz && system(sprintf('pigz -f "%s"', raw)) == 0, return; end
    gzip(raw); delete(raw);
end

% ---- TIF stacks ----

function write_rgb_stack(fname, szFull, off, szC, vIdx, C, M, WM, k_rot, tp)
    % full-size RGB stack: coloured voxels on black or GM/WM background, slices along dim3
    [a1, a2, a3] = ind2sub(szC, vIdx);
    a1 = a1 + off(1); a2 = a2 + off(2); a3 = a3 + off(3);   % vIdx sorted => a3 ascending
    li2 = sub2ind(szFull(1:2), a1, a2); clear a1 a2
    C8  = uint8(round(255 * min(max(C, 0), 1)));
    cnt = accumarray(a3, 1, [szFull(3) 1]); st = [0; cumsum(cnt)];
    nz = szFull(3); n12 = szFull(1) * szFull(2);
    if 3 * prod(szFull) > 3.5e9, mode = 'w8'; else, mode = 'w'; end
    t = Tiff(fname, mode); cl = onCleanup(@() close(t));
    for z = 1:nz
        img = zeros(szFull(1), szFull(2), 3, 'uint8');
        if ~isempty(M)
            img = paint(img, M(:,:,z) & ~WM(:,:,z), tp.gmCol);
            img = paint(img, WM(:,:,z), tp.wmCol);
        end
        ii = st(z)+1 : st(z+1);
        for c = 1:3, img(li2(ii) + (c-1) * n12) = C8(ii, c); end
        if k_rot ~= 0, img = rot90(img, k_rot); end
        if tp.barPx > 0, img = burn_scale_bar(img, tp.barPx, tp.barThick, tp.barMargin, tp.barCol); end
        write_slice(t, img, z, nz, tp.vox, tp.comp);
    end
    clear cl
    fprintf('  wrote %s\n', fname);
end

function img = paint(img, m, color)
    for c = 1:3
        ch = img(:,:,c); ch(m) = color(c); img(:,:,c) = ch;
    end
end

function img = burn_scale_bar(img, len_px, thick_px, margin_px, color)
    [h, w, ~] = size(img);
    r2 = h - margin_px;  r1 = max(1, r2 - thick_px + 1);
    c2 = w - margin_px;  c1 = max(1, c2 - len_px + 1);
    if r2 < 1 || c2 < 1, return; end
    for c = 1:3, img(r1:r2, c1:c2, c) = color(c); end
end

function k = rot_k(sub, reg)
    % rot90 k making the dim-3 slices upright (top = superior), as in export_orient_rgb_tif.m
    s = lower(strrep(sub, '_', '')); isOcc = contains(lower(reg), 'occ'); k = 0;
    if isOcc && (strcmp(s, 'caa6') || strcmp(s, 'caa22')), k = -1;
    elseif isOcc && strcmp(s, 'caa26'), k = 1; end
end

function write_slice(t, img, z, nz, vox, comp)
    tag.ImageLength         = size(img,1);
    tag.ImageWidth          = size(img,2);
    tag.Photometric         = Tiff.Photometric.RGB;
    tag.BitsPerSample       = 8;
    tag.SamplesPerPixel     = 3;
    tag.PlanarConfiguration = Tiff.PlanarConfiguration.Chunky;
    tag.Compression         = comp;
    tag.XResolution         = 1 / vox;
    tag.YResolution         = 1 / vox;
    tag.ResolutionUnit      = Tiff.ResolutionUnit.None;
    tag.Software            = 'MATLAB';
    if z == 1
        tag.ImageDescription = sprintf( ...
            'ImageJ=1.53t\nimages=%d\nslices=%d\nunit=micron\nspacing=%g\nloop=false\n', nz, nz, vox);
    end
    setTag(t, tag);
    write(t, img);
    if z < nz, writeDirectory(t); end
end

% ---- optic-axis overlays (shared upright wheel, as export_orient_rgb_tif.m COMMON_WHEEL) ----

function map = common_hue_map(k, zeroAxis, ccw)
    % [sign offset] such that hue = mod(sign*theta/180 + offset, 1) depends only on the direction on
    % the displayed (rot90 k) image: hue = mod(phi/pi + 0.5, 1), phi CCW from the image +x axis
    % (vertical = red, horizontal = cyan). Inverse of display_to_conv: phi0 = sgn*theta + th0.
    th0 = 0; if strcmp(zeroAxis, 'dim1'), th0 = -pi/2; end
    sgn = 1; if ~ccw, sgn = -1; end
    map = [sgn, mod(th0 / pi + k / 2 + 0.5, 1)];
end

function C8 = overlay_colors(t, okIn, hueMap, prm, op)
    % structure-tensor axis -> uint8 RGB on the fiber wheel (en-face angle in the orient convention);
    % okIn: axis valid (shown in colour), else op.lowCol
    t = double(t); n = size(t, 1);
    th   = rad2deg(display_to_conv(atan2(-t(:,1), t(:,2)), prm.zeroAxis, prm.ccw));
    incl = asind(min(1, abs(t(:,3))));
    hue  = mod(hueMap(1) * th / 180 + hueMap(2), 1);
    ok   = all(isfinite(t), 2) & logical(okIn(:));
    hue(~ok) = 0;
    C8 = uint8(round(255 * hsv2rgb([hue, ones(n, 2)])));
    hiI = ok & incl >= op.maxIncl;
    C8(hiI, :) = repmat(op.inclCol, nnz(hiI), 1);
    C8(~ok, :) = repmat(op.lowCol, nnz(~ok), 1);
end

function img = fiber_slice(o, val, m, hueMap, op)
    % fiber orientation slice -> uint8 RGB; val = uint8 brightness, m = display mask
    th = double(o); if strcmp(op.units, 'rad'), th = rad2deg(th); end
    ok = isfinite(th); if ~isempty(m), ok = ok & m; end
    hue = mod(hueMap(1) * mod(th, 180) / 180 + hueMap(2), 1); hue(~ok) = 0;
    v = op.dim * double(val) / 255; v(~ok) = 0;
    img = uint8(round(255 * hsv2rgb(cat(3, hue, double(ok), v))));
end

function write_overlay_stack(fname, szFull, off, szC, layers, ORf, VALf, Mfib, hueMap, k_rot, tp, op)
    % full-size RGB stack: fiber orientation background, structure voxels (layers) painted on top
    nz = szFull(3); n12 = szFull(1) * szFull(2); nL = numel(layers); Ls = cell(1, nL);
    for i = 1:nL
        [a1, a2, a3] = ind2sub(szC, layers{i}.vIdx);         % vIdx sorted => a3 ascending
        li2 = sub2ind(szFull(1:2), a1 + off(1), a2 + off(2)); a3 = a3 + off(3);
        Ls{i} = struct('li2', li2, 'st', [0; cumsum(accumarray(a3, 1, [nz 1]))], ...
            'C', layers{i}.C, 'edge', layers{i}.edge);
    end
    clear a1 a2 a3 li2
    if 3 * prod(szFull) > 3.5e9, mode = 'w8'; else, mode = 'w'; end
    t = Tiff(fname, mode); cl = onCleanup(@() close(t));
    for z = 1:nz
        if isempty(VALf), val = repmat(uint8(255), szFull(1), szFull(2)); else, val = VALf(:,:,z); end
        m = []; if ~isempty(Mfib), m = Mfib(:,:,z); end
        img = fiber_slice(ORf(:,:,z), val, m, hueMap, op);
        if op.ring                                          % rings first, structures drawn over them
            for i = 1:nL
                ii = Ls{i}.st(z)+1 : Ls{i}.st(z+1); if isempty(ii), continue; end
                bw = false(szFull(1), szFull(2)); bw(Ls{i}.li2(ii)) = true;
                rg = find(imdilate(bw, true(3)) & ~bw);
                for c = 1:3, img(rg + (c-1) * n12) = Ls{i}.edge(c); end
            end
        end
        for i = 1:nL
            ii = Ls{i}.st(z)+1 : Ls{i}.st(z+1);
            for c = 1:3, img(Ls{i}.li2(ii) + (c-1) * n12) = Ls{i}.C(ii, c); end
        end
        if k_rot ~= 0, img = rot90(img, k_rot); end
        if tp.barPx > 0, img = burn_scale_bar(img, tp.barPx, tp.barThick, tp.barMargin, tp.barCol); end
        write_slice(t, img, z, nz, tp.vox, tp.comp);
    end
    clear cl
    fprintf('  wrote %s\n', fname);
end

function VAL = rgb_value(V, szFull)
    % uint8 brightness volume = max channel of orient_rgb ([X Y Z 3] or [X Y 3 Z]), slice by slice
    s = size(V); s(end+1:4) = 1;
    if s(4) == 3 && isequal(s(1:3), szFull), cd = 4;
    elseif s(3) == 3 && s(4) == szFull(3) && isequal(s(1:2), szFull(1:2)), cd = 3;
    else, warning('orient_rgb size %s not recognised; flat fiber brightness.', mat2str(s)); VAL = []; return
    end
    if isinteger(V)
        vn = double(intmax(class(V)));
    else
        mx = double(max(V(:))); vn = 1; if mx > 1, vn = 255; end; if mx > 255, vn = mx; end
    end
    VAL = zeros(szFull, 'uint8');
    for z = 1:szFull(3)
        if cd == 4, sl = V(:,:,z,:); else, sl = V(:,:,:,z); end
        sl = double(max(sl, [], cd)) / vn; sl(~isfinite(sl)) = 0;
        VAL(:,:,z) = uint8(round(255 * min(max(sl, 0), 1)));
    end
end

function s = size3(x)
    s = size(x); if numel(s) < 3, s(3) = 1; end
    if numel(s) > 3, s = [s(1:2) -1]; end                  % 4-D never matches a volume size
end

function write_common_wheel(fname, n, inner)
    % shared upright wheel: hue = mod(phi/pi + 0.5, 1), phi CCW from image +x (vertical = red,
    % horizontal = cyan); valid for every overlay stack (and export_orient_rgb_tif.m COMMON_WHEEL)
    [cc, rr] = meshgrid(1:n, 1:n); c0 = (n + 1) / 2;
    x = (cc - c0) / (n / 2); y = -(rr - c0) / (n / 2); rad = hypot(x, y);
    hue = mod(atan2(y, x) / pi + 0.5, 1);
    img = hsv2rgb(cat(3, hue, ones(n), ones(n)));
    imwrite(img, fname, 'Alpha', double(rad <= 1 & rad >= inner));
end

function th = display_to_conv(thDisp, zeroAxis, ccw)
    th0 = 0; if strcmp(zeroAxis, 'dim1'), th0 = -pi/2; end
    sgn = 1; if ~ccw, sgn = -1; end
    th = mod(sgn * (thDisp - th0), pi);
end