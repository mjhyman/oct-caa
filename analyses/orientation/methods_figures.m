%% methods_figures.m
% Methods figures for vessel_epvs_fiber_angles.m. No data needed: every figure is drawn on synthetic structures
% with the settings of the analysis (keep the settings below equal to vessel_epvs_fiber_angles.m and
% vessel_orientation_isosurface.m).
%
%   FigM1_theta_dphi_methods          schematic: theta, the shell optic axis of one sample, dphi
%   FigM2_structure_tensor_methods    vessel structure-tensor axis (synthetic curved vessel):
%                                     (a) mask, (b) tensor ellipsoids, (c) recovered axis
%   FigSM2_structure_tensor_details   the same vessel: (a) tensor ellipsoids, (b) smoothed mask and gradient,
%                                     (c) choice of the integration scale, (d) accuracy against the true tangent
%   FigM3_epvs_axis_methods           EPVS axis (synthetic S-shaped EPVS, irregular wall): (a) EPVS, (b) centreline
%                                     tensors (sigma_I = EPVS_SIGMA_ALPHA x local radius), (c) axis with the vessel
%                                     settings, (d) axis from the centreline
%   FigSM3_epvs_axis_details          the same EPVS: (a) cross-section with the per-voxel error, (b) accuracy along the path
%   FigQC1_example_pieces             the sampling on a synthetic S-shaped vessel in a nearly uniform optic-axis
%                                     field: structure-tensor direction, 100 um samples and their axes, shell optic
%                                     axis, cos 2 dphi per glyph
% Direction colours as vessel_orientation_isosurface.m: x = green, y = red, z = blue.
% Each figure: PNG (300 dpi), SVG and .fig; FigM3 also writes a CSV of its accuracy numbers.

clearvars -except caa*
close all; clc

%% Selection and output -----------------------------------------------------
FIGS = struct('M1', true, 'M2', true, 'M3', true, 'QC1', true);
ROOT    = '/projectnb/npbssmic/ns/CAA/';
OUT_DIR = fullfile(ROOT, 'figures/orientation/methods_figures', datestr(now, 'yyyymmdd_HHMMSS'));

%% Settings (as vessel_epvs_fiber_angles.m) ---------------------------------
VOX_UM           = 20;
ORIENT_ZERO_AXIS = 'dim2';
ORIENT_CCW       = false;
SAMPLE_UM        = 100;           % sample length along the path
MIN_LAST_UM      = 50;            % remainder >= this is its own sample
INTERIOR_VOX     = 2;             % axis voxels at least this deep
MIN_AXIS_VOX     = 3;
MIN_AXIS_COH     = 0.5;
SHELL_MAX_UM     = 100;
MIN_OA_VOX       = 10;
THETA_SHADE_DEG  = 45;
% EPVS (as vessel_orientation_isosurface.m)
EPVS_SIGMA_ALPHA = 2;             % FigM3: sigma_I = this x local radius. Set to the value of vessel_orientation_isosurface.m
EPVS_RADIUS_UM   = [60 110];      % FigM3 synthetic EPVS: radius at the start and the end of the path (one end thicker)
EPVS_ROUGHNESS   = 0.2;           % FigM3 synthetic EPVS: wall irregularity (SD of the radius, fraction)
EPVS_BULGE_UM    = 80;            % FigM3 synthetic EPVS: one-sided bulge at mid-path (0 = none)
% FigQC1 drawing
QC_GLYPH_UM      = 60;            % one optic-axis glyph per cube of this size
QC_TILT_DEG      = 30;            % camera: down through the section, tilted by this angle
QC_COLOR_UPRIGHT = true;
QC_FIBER_DEG     = 45;            % FigQC1 optic axis: mean en-face angle from x, counter-clockwise on the display
                                  % (deg; 45 = diagonal, bottom left to top right)
QC_FIBER_JITTER_DEG = [5 3];      % FigQC1 optic-axis non-uniformity: SD of a smooth field (~100 um) and per-voxel noise SD
FONT             = 11;

if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end
set(groot, 'defaultAxesFontSize', FONT, 'defaultTextFontSize', FONT);
prm = struct('vox', VOX_UM, 'zeroAxis', ORIENT_ZERO_AXIS, 'ccw', ORIENT_CCW, 'sampleUm', SAMPLE_UM, ...
    'minLastUm', MIN_LAST_UM, 'interiorVox', INTERIOR_VOX, 'minAxisVox', MIN_AXIS_VOX, 'minAxisCoh', MIN_AXIS_COH, ...
    'shellMaxUm', SHELL_MAX_UM, 'minOAVox', MIN_OA_VOX, 'thetaShade', THETA_SHADE_DEG);
G = struct('prm', prm, 'outDir', OUT_DIR, 'font', FONT, 'clsLab', {{'Vessel', 'EPVS'}}, ...
    'clsCol', [0.80 0.20 0.15; 0.15 0.45 0.80], 'shade', THETA_SHADE_DEG, 'qcGlyphUm', QC_GLYPH_UM, ...
    'qcTilt', QC_TILT_DEG, 'qcUpright', QC_COLOR_UPRIGHT, 'qcFiber', QC_FIBER_DEG, 'qcJitter', QC_FIBER_JITTER_DEG, ...
    'epvsAlpha', EPVS_SIGMA_ALPHA, 'epvsRough', EPVS_ROUGHNESS, 'epvsRad', EPVS_RADIUS_UM, 'epvsBulge', EPVS_BULGE_UM, ...
    'VOL', struct('sub', 'synthetic', 'reg', 'synthetic', 'name', 'Synthetic vessel'));

ran = {};
if FIGS.M1,  ran{end+1} = run_step('FigM1', true, '', @() an_methods(G)); end
if FIGS.M2,  ran{end+1} = run_step('FigM2 + FigSM2', true, '', @() an_methods_tensor(G)); end
if FIGS.M3,  ran{end+1} = run_step('FigM3', true, '', @() an_methods_epvs(G)); end
if FIGS.QC1, ran{end+1} = run_step('FigQC1', true, '', @() an_qc_synthetic(G)); end
fprintf('\n%s\n', strjoin(ran, newline));
fprintf('Done. Output: %s\n', OUT_DIR);

%% ========================= Local functions ==================================

function an_qc_synthetic(G)
    % FigQC1: the sampling of vessel_epvs_fiber_angles.m on a synthetic vessel: an S running up the display (y),
    % lying in the section with a slight rise through it, radius 40 um, one piece. The optic axis is nearly uniform
    % (QC_FIBER_DEG plus a weak smooth field and voxel noise, QC_FIBER_JITTER_DEG), so the agreement on the right
    % changes mainly with the direction of the samples along the S.
    % As the analysis: voxel axes from the structure tensor (sigma_D 20 um, sigma_I 40 / 80 / 160 um, largest
    % coherence kept); SAMPLE_UM samples along the path (remainder >= MIN_LAST_UM is its own sample); sample axis =
    % principal axis of the coherence-weighted voxel axes over interior voxels; shell = voxels <= SHELL_MAX_UM from
    % the vessel whose nearest vessel voxel is in the sample; phi_oa = their doubled-angle mean.
    p = G.prm; vox = p.vox; SU = p.sampleUm; sD = 20; sI = [40 80 160];
    Ly = 70; Ax = 12; Az = 2; rV = 2; pad = 9;                                % voxels
    n = [Ly + 2 * pad, 2 * (Ax + pad) + 1, 2 * pad + Az + 1];
    tt = linspace(0, 1, 6000)';                                                % display: up = -dim1, right = +dim2
    C = [pad + (1 - tt) * Ly + 0.5, (n(2) + 1) / 2 + Ax * sin(2 * pi * tt), pad + 1 + Az * sin(pi * tt)];
    S = [0; cumsum(vecnorm(diff(C), 2, 2))] * vox;                             % arc length (um)
    li = sub2ind(n, round(C(:, 1)), round(C(:, 2)), round(C(:, 3)));
    Lr = false(n); Lr(li) = true; ptOf = zeros(n, 'uint32'); ptOf(li) = 1:numel(li);
    [Dd, I] = bwdist(Lr); M = Dd <= rV; clear Dd
    vI = find(M); nv = numel(vI); rowOf = zeros(n, 'uint32'); rowOf(vI) = 1:nv;
    sv = S(ptOf(I(vI))); clear I

    % voxel structure tensors
    Is = imgaussfilt3(single(M), sD / vox); [g2, g1, g3] = gradient(Is); Gc = {g1, g2, g3}; clear Is g1 g2 g3
    pairs = [1 1; 1 2; 1 3; 2 2; 2 3; 3 3]; cV = -inf(nv, 1); tV = nan(nv, 3);
    for q = 1:numel(sI)
        Jv = zeros(nv, 6);
        for k = 1:6, Jp = imgaussfilt3(Gc{pairs(k, 1)} .* Gc{pairs(k, 2)}, sI(q) / vox); Jv(:, k) = Jp(vI); end
        [tq, cq] = eig_small(Jv); m = cq > cV; tV(m, :) = tq(m, :); cV(m) = cq(m);
    end
    clear Gc Jp

    % samples along the path, sample axes
    len = S(end) + vox; nFull = max(1, floor(len / SU)); nB = nFull + (len - nFull * SU >= p.minLastUm);
    samp = min(floor(sv / SU), nB - 1) + 1;
    dIn = bwdist(~M); dv = double(dIn(vI)); mx = accumarray(samp, dv, [nB 1], @max, 0);
    intS = dv >= min(p.interiorVox, mx(samp));
    [e1, coh, nAx] = weighted_axis(samp, tV, min(max(cV, 0), 1), intS, nB, p.minAxisVox);
    bad = any(~isfinite(e1), 2);
    theta = acosd(min(1, abs(e1(:, 3)))); theta(bad) = NaN;
    phiS = rad2deg(display_to_conv(atan2(-e1(:, 1), e1(:, 2)), p.zeroAxis, p.ccw)); phiS(bad) = NaN;
    [s1, s2, s3] = ind2sub(n, vI); sub = [s1 s2 s3];
    cen = [accumarray(samp, s1, [nB 1]), accumarray(samp, s2, [nB 1]), accumarray(samp, s3, [nB 1])] ./ accumarray(samp, 1, [nB 1]);

    % nearly uniform optic axis (en-face angle from x on the display -> orient convention, deg) and the shells
    rs = RandStream('mt19937ar', 'Seed', 11);
    Zs = imgaussfilt3(randn(rs, n), 5); Zs = Zs / std(Zs(:));                 % smooth field, ~100 um
    phiD = G.qcFiber + G.qcJitter(1) * Zs + G.qcJitter(2) * randn(rs, n); clear Zs
    th = rad2deg(display_to_conv(deg2rad(phiD), p.zeroAxis, p.ccw)); clear phiD
    [Dv, Iv] = bwdist(M);
    L = find(Dv > 0 & Dv <= p.shellMaxUm / vox); sh = samp(rowOf(Iv(L))); clear Dv Iv
    thL = double(th(L)); t2 = 2 * deg2rad(thL);
    Cs = accumarray(sh, cos(t2), [nB 1]); Ss = accumarray(sh, sin(t2), [nB 1]); Ns = accumarray(sh, 1, [nB 1]);
    phiOA = mod(0.5 * atan2d(Ss, Cs), 180); phiOA(Ns == 0) = NaN;
    dphi = axial_diff_deg(phiOA, phiS);
    validAxis = nAx >= p.minAxisVox & coh >= p.minAxisCoh & isfinite(theta);
    validDphi = validAxis & Ns >= p.minOAVox & isfinite(dphi);
    Y = table((1:nB)', (1:nB)', e1(:, 1), e1(:, 2), e1(:, 3), cen(:, 1), cen(:, 2), cen(:, 3), validAxis, theta, ...
        phiS, phiOA, dphi, theta >= p.thetaShade, validDphi, 'VariableNames', {'row_in_vol','sample','ax1','ax2','ax3', ...
        'cen_dim1','cen_dim2','cen_dim3','valid_axis','theta','phi_struct','phi_oa','dphi','inplane_ok','valid_dphi'});
    [l1, l2, l3] = ind2sub(n, L);
    FQ = struct('piece_id', 1, 'cls', 1, 'sub', sub, 'axis', tV, 'valid', cV >= 0.5, 'sample_row', samp, ...
        'samples', (1:nB)', 'shell', [l1 l2 l3 thL sh]);
    QC = struct('forced', FQ, 'vol', 1);
    ok_ = validDphi;
    ttl = {sprintf(['Sampling on a synthetic S-shaped vessel (radius %g \\mum; %d samples of %g \\mum), viewed down ' ...
        'through the section, tilted %g°'], rV * vox, nB, SU, G.qcTilt), sprintf(['Nearly uniform optic axis: %g° from x ' ...
        '(smooth variation SD %g°, voxel noise SD %g°); the agreement changes with the direction of the samples along ' ...
        'the S. \\Delta\\phi per sample: %.0f-%.0f°'], G.qcFiber, G.qcJitter(1), G.qcJitter(2), min(dphi(ok_)), max(dphi(ok_)))};
    qc_pieces_figure(Y, QC, G, ttl);
    fprintf('  FigQC1: %d samples, %d valid dphi, dphi %s\n', nB, nnz(ok_), mat2str(round(dphi(ok_))'));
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
    phi_arc(ax, zb, pu, 0.5, blue, fs);                             % phi: azimuth of the projection, from x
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
    title(ax, {'(a) Sample axis: \theta = angle from z', '0° = through the en-face plane, 90° = in it', ...
        'dashed: its projection onto the en-face plane (grey)', '\phi: azimuth of the projection from x'}, 'FontSize', fs);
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
    phi_arc(ax, zb, pu, 0.5, blue, fs);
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
    title(ax, {'(b) The shell of one sample (grey: its projection)', 'WM voxels \leq 100 \mum from the vessel whose nearest', ...
        'vessel voxel is in this sample, above the retardance floor', 'optic axis in-plane (glyphs lie flat), at every depth'}, ...
        'FontSize', fs);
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
    title(ax, {'(c) The same sample en face (all depths pooled)', 'grey: shell footprint; red: vessel; glyphs: optic axis', ...
        'green: \phi_{oa}, their doubled-angle mean', 'black: sample axis projection; \Delta\phi folded to 0-90°'}, ...
        'FontSize', fs);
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
        'g3', g3, 'vw', [-38 24]);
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
    % smoothed mask and gradient in the cross-section perpendicular to the vessel on its straightest stretch
    hold(ax, 'on'); vox = D.vox; C = D.C; T = D.T;
    mid = round(numel(D.S) * 0.2):round(numel(D.S) * 0.8); [~, k0] = max(D.Rc(mid)); k0 = mid(k0);
    Nb = null(T(k0, :)); if Nb(3, 2) < 0, Nb(:, 2) = -Nb(:, 2); end           % second in-plane direction: toward +z
    w = 7; [aa, bb] = ndgrid(-w:0.25:w); P = C(k0, :) + aa(:) * Nb(:, 1)' + bb(:) * Nb(:, 2)';
    smp = @(V, meth) reshape(interp3(double(V), P(:, 2), P(:, 1), P(:, 3), meth, 0), size(aa));
    Iss = smp(D.Is, 'linear'); Ms = smp(D.M, 'nearest');
    gx = smp(D.g1, 'linear'); gy = smp(D.g2, 'linear'); gz = smp(D.g3, 'linear');
    ga = gx * Nb(1, 1) + gy * Nb(2, 1) + gz * Nb(3, 1); gb = gx * Nb(1, 2) + gy * Nb(2, 2) + gz * Nb(3, 2);
    gt = abs(gx * T(k0, 1) + gy * T(k0, 2) + gz * T(k0, 3));
    xa = aa(:, 1) * vox; yb = bb(1, :) * vox;
    imagesc(ax, xa, yb, Iss'); colormap(ax, gray); set(ax, 'YDir', 'normal'); axis(ax, 'image');
    contour(ax, xa, yb, Ms', [0.5 0.5], 'r-', 'LineWidth', 1.2);
    ks = 1:4:numel(xa); [ia, ib] = ndgrid(ks, ks); li = sub2ind(size(aa), ia(:), ib(:));
    gm = hypot(ga(li), gb(li)); keep = gm > 0.1 * max(gm);
    quiver(ax, aa(li(keep)) * vox, bb(li(keep)) * vox, ga(li(keep)), gb(li(keep)), 1.2, 'Color', [0.1 0.6 0.95], 'LineWidth', 1);
    plot(ax, 0, 0, 'kx', 'MarkerSize', 10, 'LineWidth', 2);
    xlabel(ax, 'in the section (\mum)'); ylabel(ax, 'toward +z (\mum)');
    title(ax, {sprintf('%s Smoothed mask (\\sigma_D = %g \\mum) and gradient g', lbl, D.sD), sprintf(['cross-section ' ...
        'perpendicular to the vessel at %.0f \\mum along it; red: mask edge'], D.S(k0)), sprintf(['g points across ' ...
        'the wall, never along the axis (\\times); along-axis part \\leq %.0f%% of the largest |g|'], ...
        100 * max(gt(:)) / max(hypot(ga(:), gb(:))))}, 'FontSize', fs);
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
    title(ax, {[lbl ' Recovered axis at every voxel'], 'colour: x = green, y = red, z = blue (as the isosurface renders)', ...
        sprintf('grey: c < %g', D.minCoh)}, 'FontSize', fs);
    rgb_key(nexttile(te), D.vw, fs);
end

function rgb_key(ax, vw, fs)
    [x, y, z] = sphere(60); surf(ax, x, y, z, cat(3, abs(y), abs(x), abs(z)), 'EdgeColor', 'none'); hold(ax, 'on');
    E = 1.45 * eye(3); Lb = {'x', 'y', 'z'}; KC = key_colors(); HA = {'left', 'left', 'center'}; VA = {'top', 'bottom', 'bottom'};
    for i = 1:3
        plot3(ax, [0 E(i, 1)], [0 E(i, 2)], [0 E(i, 3)], '-', 'Color', KC(i, :), 'LineWidth', 1.8);
        text(ax, 1.08 * E(i, 1), 1.08 * E(i, 2), 1.08 * E(i, 3), Lb{i}, 'FontSize', fs, 'FontWeight', 'bold', ...
            'Color', KC(i, :), 'HorizontalAlignment', HA{i}, 'VerticalAlignment', VA{i});
    end
    axis(ax, 'equal'); axis(ax, 'off'); xlim(ax, [-1.9 1.9]); ylim(ax, [-1.9 1.9]); zlim(ax, [-1.9 1.9]);
    view(ax, vw); camlight(ax, 'headlight'); lighting(ax, 'gouraud');
    title(ax, {'x = green, y = red,', 'z = blue'}, 'FontSize', fs - 1, 'FontWeight', 'normal');
end

function KC = key_colors()
    % axis colours of the direction sphere (as vessel_orientation_isosurface.m): x green, y red, z blue
    KC = [0.10 0.60 0.10; 0.85 0.10 0.10; 0.10 0.25 0.90];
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
    % FigM3: the EPVS axis. The EPVS annotation is a filled tube (vessel lumen + enlarged space). Synthetic EPVS on
    % a gentle S-shaped path (a different shape from the FigM2 vessel), radius
    % EPVS_RADIUS_UM, optional one-sided bulge (EPVS_BULGE_UM) and wall irregularity (EPVS_ROUGHNESS, smooth random
    % field), around a 25 um vessel.
    % Compared: (1) vessel settings: voxelwise tensor at sigma_I = 40, 80, 160 um, largest coherence kept;
    % (2) centreline: skeleton of the mask, local radius r = distance to the wall at each skeleton voxel,
    % J = G_{alpha r} * (g g') evaluated there (sigma_I quantised to 20 um, at least 40 um), and every EPVS voxel
    % takes the axis of its nearest skeleton voxel, so each cross-section shares one axis.
    vox = G.prm.vox; fs = G.font; sD = 20; sI = [40 80 160]; minCoh = 0.5; alpha = G.epvsAlpha; rough = G.epvsRough;
    rVes = 25; n = [112 112 112]; sigStep = 20; vw = [-38 24];
    Pc = [14 40 16; 32 52 26; 50 64 40; 62 66 56; 74 58 72; 88 48 86; 98 46 98];      % S-shaped path (voxels)
    np = size(Pc, 1); s = linspace(1, np, 5000);
    C = [spline(1:np, Pc(:, 1)', s)', spline(1:np, Pc(:, 2)', s)', spline(1:np, Pc(:, 3)', s)'];
    T = [gradient(C(:, 1)), gradient(C(:, 2)), gradient(C(:, 3))]; T = T ./ vecnorm(T, 2, 2);
    S = [0; cumsum(vecnorm(diff(C), 2, 2))] * vox; u = S / S(end);
    bulge = G.epvsBulge / 2 * exp(-((u - 0.45) / 0.08) .^ 2);      % peak G.epvsBulge on one side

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
    rr = G.epvsRad; if isscalar(rr), rr = [rr rr]; end
    R = rr(1) + (rr(2) - rr(1)) * u(p) + 2 * bulge(p) .* max(cos(ang), 0) .^ 2; clear ang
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
    f = figure('Color', 'w', 'Position', [30 30 1500 1250]);
    tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    % (a) synthetic EPVS
    ax = nexttile(tl); hold(ax, 'on');
    patch(ax, 'Faces', Fs, 'Vertices', Vum, 'FaceColor', [0.55 0.70 0.90], 'EdgeColor', 'none', 'FaceAlpha', 0.35, ...
        'FaceLighting', 'gouraud');
    patch(ax, 'Faces', Fv, 'Vertices', Vv, 'FaceColor', [0.80 0.20 0.15], 'EdgeColor', 'none', 'FaceLighting', 'gouraud');
    plot3(ax, C(:, 1) * vox, C(:, 2) * vox, C(:, 3) * vox, 'k-', 'LineWidth', 1.2);
    frame3(ax, vw, n * vox, fs); camlight(ax, 'headlight');
    title(ax, {'(a) Synthetic EPVS (blue) around a vessel (red)', sprintf(['filled tube as the annotation (lumen + ' ...
        'enlarged space); radius %g \\rightarrow %g \\mum, irregular wall (SD %.0f%%)%s'], rr(1), rr(2), 100 * rough, ...
        repmat(sprintf(', bulge +%g \\mum', G.epvsBulge), 1, G.epvsBulge > 0)), ...
        'black: true centreline; its tangent = true axis'}, 'FontSize', fs);

    % (b) centreline tensors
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
    title(ax, {'(b) Centreline tensor: one per skeleton voxel (dots)', sprintf(['\\sigma_I = %g \\times local radius ' ...
        '(distance to the wall), so the window spans the whole cross-section'], alpha), ...
        'ellipsoid size \propto local radius; black: axis'}, 'FontSize', fs);

    % (c) vessel settings on the surface; (d) centreline axis on the surface
    ax = nexttile(tl); hold(ax, 'on');
    patch(ax, 'Faces', Fs, 'Vertices', Vum, 'FaceVertexCData', mt_rgb(tV(vr, :), okV(vr)), 'FaceColor', 'interp', ...
        'EdgeColor', 'none', 'FaceLighting', 'gouraud', 'AmbientStrength', 0.5, 'DiffuseStrength', 0.6);
    frame3(ax, vw, n * vox, fs); camlight(ax, 'headlight');
    title(ax, {'(c) Vessel settings: axis at every voxel', sprintf(['\\sigma_I = %s \\mum, largest c kept; ' ...
        'grey: c < %g'], strjoin(arrayfun(@num2str, sI, 'UniformOutput', false), ', '), minCoh), ...
        'colour: x = green, y = red, z = blue'}, 'FontSize', fs);
    te = tiledlayout(tl, 1, 4, 'TileSpacing', 'none', 'Padding', 'none'); te.Layout.Tile = 4;
    ax = nexttile(te, [1 3]); hold(ax, 'on');
    patch(ax, 'Faces', Fs, 'Vertices', Vum, 'FaceVertexCData', mt_rgb(tC(vr, :), okC(vr)), 'FaceColor', 'interp', ...
        'EdgeColor', 'none', 'FaceLighting', 'gouraud', 'AmbientStrength', 0.5, 'DiffuseStrength', 0.6);
    frame3(ax, vw, n * vox, fs); camlight(ax, 'headlight');
    title(ax, {'(d) Centreline: each voxel takes the axis', 'of its nearest skeleton voxel', ...
        sprintf('grey: c < %g at that skeleton voxel', minCoh)}, 'FontSize', fs);
    rgb_key(nexttile(te), vw, fs);

    title(tl, {'Axis of an EPVS (synthetic example; cross-section and accuracy: FigSM3)', sprintf(['Vessel settings vs the centreline tensor ' ...
        '(\\sigma_I = %g \\times local radius; set EPVS\\_SIGMA\\_ALPHA to the value of vessel\\_orientation\\_isosurface.m)'], alpha)}, ...
        'FontSize', fs + 1);
    save_fig(f, G.outDir, 'FigM3_epvs_axis_methods');

    % FigSM3: (a) cross-section, (b) accuracy along the path
    f = figure('Color', 'w', 'Position', [30 30 1450 600]);
    tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    % FigSM3 (a) cross-section: per-voxel error of the vessel settings
    ax = nexttile(tl); hold(ax, 'on');
    if G.epvsBulge > 0, [~, k0] = max(bulge); secLab = 'at the bulge'; else, k0 = round(numel(S) / 2); secLab = 'at mid-path'; end
    t0 = T(k0, :); Nb = null(t0); c0 = C(k0, :); w = 11;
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
    title(ax, {sprintf('(a) Cross-section %s, perpendicular to the true axis', secLab), sprintf(['vessel settings: ' ...
        'median error %.0f° (grey: c < %g, %.0f%% of the section)'], median(errV(inSec & okV)), minCoh, ...
        100 * mean(~okV(inSec))), sprintf('centreline: one axis for the whole section, error %.0f°', median(errC(inSec)))}, ...
        'FontSize', fs);

    % FigSM3 (b) accuracy along the path (top) and the local radius (bottom); one shared x axis
    eb = 0:50:ceil(S(end) / 50) * 50; bc = (eb(1:end-1) + eb(2:end))' / 2; bi = discretize(Sv, eb);
    mV = accumarray(bi(okV), errV(okV), [numel(bc) 1], @median, NaN);
    mC = accumarray(bi(okC), errC(okC), [numel(bc) 1], @median, NaN);
    fprintf('  FigSM3 accuracy: path %.0f um, %d bins, %d with vessel-settings data, %d with centreline data\n', ...
        S(end), numel(bc), nnz(isfinite(mV)), nnz(isfinite(mC)));
    tf = tiledlayout(tl, 3, 1, 'TileSpacing', 'tight', 'Padding', 'none'); tf.Layout.Tile = 2;
    ax = nexttile(tf, [2 1]); hold(ax, 'on'); box(ax, 'off');
    h1 = plot(ax, bc, mV, '-o', 'Color', [0.85 0.45 0.10], 'MarkerFaceColor', [0.85 0.45 0.10], 'MarkerSize', 3, 'LineWidth', 1.4);
    h2 = plot(ax, bc, mC, '-o', 'Color', [0.10 0.35 0.75], 'MarkerFaceColor', [0.10 0.35 0.75], 'MarkerSize', 3, 'LineWidth', 1.4);
    ylabel(ax, {'median angle to the', 'true tangent (deg)'}); ylim(ax, [0 max(15, ceil(max([mV; mC; 0]) / 5) * 5)]);
    xlim(ax, [0 S(end)]); set(ax, 'XTickLabel', []);
    legend(ax, [h1 h2], {'vessel settings', 'centreline'}, 'Location', 'northwest', 'Box', 'off', 'FontSize', fs - 2);
    title(ax, {'(b) Accuracy against the known tangent (50 \mum bins, valid voxels)', ...
        sprintf('vessel settings: median %.1f°, 95th pct %.1f°, %.0f%% with c \\geq %g', median(errV(okV)), ...
        prctile(errV(okV), 95), 100 * mean(okV), minCoh), sprintf('centreline: median %.1f°, 95th pct %.1f°, %.0f%% with c \\geq %g', ...
        median(errC(okC)), prctile(errC(okC), 95), 100 * mean(okC), minCoh)}, 'FontSize', fs);
    ax = nexttile(tf); hold(ax, 'on'); box(ax, 'off');
    plot(ax, sK, rK, '.', 'Color', [0.45 0.45 0.45], 'MarkerSize', 7);
    xlim(ax, [0 S(end)]); xlabel(ax, 'distance along the centreline (\mum)'); ylabel(ax, {'local radius', '(\mum)'});

    title(tl, {'Axis of an EPVS: cross-section and accuracy (synthetic example of FigM3)', sprintf(['Vessel settings ' ...
        '(\\sigma_I = 40, 80, 160 \\mum per voxel) vs the centreline tensor (\\sigma_I = %g \\times local radius)'], alpha)}, ...
        'FontSize', fs + 1);
    save_fig(f, G.outDir, 'FigSM3_epvs_axis_details');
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
    % drawn slightly above the plane so the plane and footprint patches cannot cover it
    % one line only: a halo line at the same 3-D position z-fights with it and breaks it up
    zl = zb + 0.03; A = arc3([0 0 zl], [1 0 0], pu, r, 60);
    plot3(ax, A(:, 1), A(:, 2), A(:, 3), '-', 'Color', col, 'LineWidth', 3);
    m = A(30, :) - [0 0 zl]; m = m / norm(m);
    text(ax, 1.35 * r * m(1), 1.35 * r * m(2), zb + 0.08, '\phi', 'Color', col, 'FontSize', fs + 3, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center');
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

function wheel_key(ax, fs, ttl, ylab)
    % shared upright wheel (colorwheel_common): hue = mod(phi / 180 + 0.5, 1), phi CCW from x; y (gyrus) = red
    n = 241; [cc, rr] = meshgrid(1:n, 1:n); c0 = (n + 1) / 2;
    xx = (cc - c0) / (n / 2); yy = (rr - c0) / (n / 2); rad = hypot(xx, yy);
    img = hsv2rgb(cat(3, mod(atan2(yy, xx) / pi + 0.5, 1), ones(n), ones(n)));
    image(ax, 'XData', [-1 1], 'YData', [-1 1], 'CData', img, 'AlphaData', double(rad <= 1 & rad >= 0.4));
    hold(ax, 'on'); axis(ax, 'image'); axis(ax, 'off'); set(ax, 'YDir', 'normal');
    if nargin < 4, ylab = 'y (gyrus)'; end
    text(ax, 0, 1.08, ylab, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', fs - 2);
    text(ax, 1.08, 0, 'x', 'HorizontalAlignment', 'left', 'FontSize', fs - 2);
    xlim(ax, [-1.35 1.35]); ylim(ax, [-1.1 1.35]);
    if nargin > 2, title(ax, ttl, 'FontSize', fs - 1); end
end

function keys_row(tl, t1, k, d, G)
    % colour keys under the three columns: RGB direction sphere (same camera), optic-axis wheel, cos 2 dphi bar
    ax = nexttile(tl, t1); [x, y, z] = sphere(80); hold(ax, 'on');
    if G.qcUpright || mod(k, 2) == 0, C = cat(3, abs(y), abs(x), abs(z)); else, C = cat(3, abs(x), abs(y), abs(z)); end
    surf(ax, x, y, z, C, 'EdgeColor', 'none'); axis(ax, 'equal'); axis(ax, 'off');
    E = 1.45 * eye(3); L = {'x', 'y', 'z'}; KC = key_colors();
    for i = 1:3
        plot3(ax, [0 E(i, 1)], [0 E(i, 2)], [0 E(i, 3)], '-', 'Color', KC(i, :), 'LineWidth', 1.8);
        text(ax, 1.1 * E(i, 1), 1.1 * E(i, 2), 1.1 * E(i, 3), L{i}, 'FontSize', G.font, 'FontWeight', 'bold', 'Color', KC(i, :));
    end
    set_cam(ax, d, [0 1 0], [-1.6 -1.6 -1.6; 1.6 1.6 1.6]); camlight(ax, 'headlight'); lighting(ax, 'gouraud');
    title(ax, {'Structure direction: x = green, y = red, z = blue', 'grey: tube coherence < 0.5'}, 'FontSize', G.font - 1);
    ax = nexttile(tl, t1 + 1);
    wheel_key(ax, G.font, {'Optic axis (en-face) on the shared wheel', 'y = red, x = cyan'}, 'y');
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

function qc_pieces_figure(Y, QC, G, ttl)
    % FigQC1: one row per QC piece, camera down through the section (gyrus at the top) tilted QC_TILT_DEG.
    % Left: isosurface coloured by the voxel structure-tensor direction (RGB, upright frame). Middle: sample axes
    % (black), dashed outline, optic-axis glyphs on the colour wheel. Right: translucent 100 um sample sleeves,
    % sample axes, glyphs coloured by cos 2 dphi to their sample.
    FQ = QC.forced; nF = numel(FQ); vox = G.prm.vox; SU = G.prm.sampleUm; VOLq = G.VOL(QC.vol);
    k = rot_k_disp(VOLq.sub, VOLq.reg); cellUm = G.qcGlyphUm; bar = 200; d = cam_dir_tilt(G.qcTilt);
    if mod(k, 2) == 1, dl = {'dim 1', 'dim 2'}; else, dl = {'dim 2', 'dim 1'}; end
    lab = {sprintf('x (%s)', dl{1}), sprintf('y (%s)', dl{2}), 'z (dim 3)'};
    f = figure('Color', 'w', 'Position', [30 30 1750 680 * nF + 260]);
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
        title(ax, {'(a) Structure-tensor direction', sprintf('%d voxels, %d samples', size(P.sub, 1), ...
            height(Ys))}, 'FontSize', G.font);

        % middle: sample axes, dashed outline, optic axis on the colour wheel
        ax = nexttile(tl, tile(4 * (q - 1) + 1, 2), [4 1]); hold(ax, 'on');
        draw_glyphs3(ax, GL, glyph_wheel_rgb(GL.th, k, G.prm), hl, 1.3);
        draw_sample_axes(ax, Ys, k, vox, SU, 2.2);
        finish3(ax, d, Vall, bar, lab);
        SL = silhouette3(M.V, d, [0 1 0], 2 * vox);
        for i = 1:numel(SL), plot3(ax, SL{i}(:, 1), SL{i}(:, 2), SL{i}(:, 3), '--', 'Color', 'k', 'LineWidth', 1); end
        title(ax, {'(b) Sample axes, outline (dashed)', sprintf('optic axis in the shell, one glyph per %g \\mum cube', ...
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
        title(ax, {sprintf('(c) %g \\mum sample sleeves (alternating)', SU), sprintf(['glyphs: cos 2\\Delta\\phi to their ' ...
            'sample; median \\Delta\\phi %.0f° (%d samples with \\theta \\geq %g°)'], median(Ys.dphi(nv), 'omitnan'), nnz(nv), G.shade)}, ...
            'FontSize', G.font);
    end
    keys_row(tl, tile(4 * nF + 1, 1), k, d, G);
    title(tl, ttl{1}, 'FontSize', G.font + 1); xlabel(tl, ttl(2:end), 'FontSize', G.font - 1);
    save_fig(f, G.outDir, 'FigQC1_example_pieces');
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
        plot3(ax, p0(1) + L * 2.8 + [0 barUm], p0(2) * [1 1], p0(3) * [1 1], 'k-', 'LineWidth', 3);
        text(ax, p0(1) + L * 2.8 + barUm / 2, p0(2), p0(3), sprintf('%g \\mum', barUm), 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'top', 'FontSize', 8);
    end
end

function cm = agreement_cmap()
    % rows 1-6: outside, GM, WM, this class, other class, steep-sample shell; rows 7-256: cos(2 dphi) -1 (red,
    % perpendicular) ... +1 (blue, parallel)
    d = flipud(div_map(501)); d = d(round(linspace(1, size(d, 1), 250)), :);
    cm = [1 1 1; 0.78 0.78 0.78; 0.93 0.93 0.93; 0.10 0.10 0.10; 0.45 0.45 0.45; 0.65 0.65 0.65; d];
end

function cm = div_map(n)
    % blue (below expected) - white - red (above expected)
    h = floor(n / 2); a = linspace(0, 1, h)';
    blue = [0.13 0.40 0.75]; red = [0.75 0.15 0.15];
    cm = [blue + (1 - blue) .* a; 1 - (1 - red) .* a(2:end)];
end

% ---- 1. sampling QC ----

function d = axial_diff_deg(a, b)
    d = abs(mod(a - b + 90, 180) - 90);
end

function thDisp = conv_to_display(conv, zeroAxis, ccw)
    % inverse of display_to_conv (rad): image direction (row, col) = (-sin thDisp, cos thDisp)
    th0 = 0; if strcmp(zeroAxis, 'dim1'), th0 = -pi/2; end
    sgn = 1; if ~ccw, sgn = -1; end
    thDisp = sgn * conv + th0;
end

function th = display_to_conv(thDisp, zeroAxis, ccw)
    th0 = 0; if strcmp(zeroAxis, 'dim1'), th0 = -pi/2; end
    sgn = 1; if ~ccw, sgn = -1; end
    th = mod(sgn * (thDisp - th0), pi);
end

function save_fig(f, outDir, name)
    exportgraphics(f, fullfile(outDir, [name '.png']), 'Resolution', 300);
    exportgraphics(f, fullfile(outDir, [name '.svg']), 'ContentType', 'vector');
    savefig(f, fullfile(outDir, [name '.fig']));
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