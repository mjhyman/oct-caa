#!/usr/bin/env python3
"""render_orientation_spin.py

360-degree turntable videos (MP4) of the as-PSOCT white-matter structures, with the gyrus on top:

  1. <sub>_<reg>_vessel_spin.mp4   vessel isosurface (<sub>_<reg>_vessel_dir_branch.ply), coloured by
                                   the structure-tensor axis direction, with the 3-D colour key (ball)
  2. <sub>_<reg>_epvs_spin.mp4     the same for EPVS (<sub>_<reg>_epvs_dir_branch.ply)
  3. <sub>_<reg>_optic_axis_glyphs_spin.mp4
                                   optic-axis orientation of the white matter as line glyphs on a
                                   regular grid, coloured with the shared en-face hue wheel
                                   (vertical / toward the gyrus = red, horizontal = cyan), with the
                                   wheel as the key
  4. <sub>_<reg>_optic_axis_glyphs_surfaces_spin.mp4
                                   the glyphs near vessels / EPVS together with both surfaces
                                   (vessels opaque light gray, EPVS translucent white by default)

Each video also gets two stills (start view and after a quarter turn) as PNG.

Frames and colours
  * PLY vertices (um; x = dim1, y = dim2, z = dim3; written by vessel_orientation_isosurface.m) are
    mapped to the display frame used by the TIFs: screen right = image column (dim2), screen up =
    -image row (-dim1), then turned in-plane by the same rot90 k as the TIFs (gyrus on top), and
    Z = dim3 (through-plane, toward the viewer in the en-face view).
  * The turntable spins about the screen-vertical axis, so the gyrus stays on top throughout. The
    3-D ball key sits in a corner and spins with the tissue; the 2-D wheel key stays still, facing
    the viewer (it gives the en-face direction on the upright section, as in the TIF overlays).
  * Each video is one full turn of DURATION_S seconds (default 10); --test keeps the duration and
    uses fewer frames (TEST_FPS) and a smaller window.
  * PLY colours: the ball key uses the upright display frame (R = |vertical|, G = |horizontal|,
    B = |through-plane|), the same for every volume. The colour frame of each PLY is read from its
    header ("comment color_upright 0/1", written by vessel_orientation_isosurface.m); PLYs without
    that line predate COLOR_UPRIGHT and have voxel-axis colours. Voxel-axis colours of the
    90-degree-turned volumes get R / G swapped here, so all videos match the ball.
  * Optic axis: D.orient is an en-face angle (ORIENT_* convention, as in the MATLAB scripts); each
    glyph is a segment in the en-face plane. The hue is that of the direction on the upright
    display, identical to colorwheel_common.png and the TIF overlays.

Usage
  conda activate psoct-render
  python render_orientation_spin.py /projectnb/.../vessel_isosurface/<timestamp>
  python render_orientation_spin.py <iso_dir> --subjects CAA26 --regions occip --jobs glyphs --test
  python render_orientation_spin.py <iso_dir> --format png     # PNG frames instead of MP4 (no ffmpeg)
  MP4 needs a working ffmpeg; if none works the script writes PNG frame sequences instead. Frames can
  be turned into a video later, e.g. Fiji (File > Import > Image Sequence, then save as AVI) or
  ffmpeg -framerate 30 -i <name>_frames/frame_%04d.png -c:v libx264 -pix_fmt yuv420p <name>.mp4

  Headless (no display): works directly with the OSMesa VTK build installed by
  setup_render_env.sh; otherwise run under a virtual display:  xvfb-run -a python ...
"""

import argparse
import os
import re
import sys
import time

import numpy as np

os.environ.setdefault("PYVISTA_OFF_SCREEN", "true")
import pyvista as pv  # noqa: E402
from vtkmodules.vtkRenderingCore import vtkActor, vtkPolyDataMapper, vtkRenderer  # noqa: E402

# =============================== Config =========================================================
ROOT = "/projectnb/npbssmic/ns/CAA/"
MAT_PATH = {"caa6": "caa6/caa6.mat", "caa17": "caa17/occip/caa17.mat", "caa22": "caa22/caa22.mat",
            "caa25": "caa25/caa25.mat", "caa26": "caa26/caa26.mat"}
SUBJECTS = ["CAA26", "CAA6"]
REGIONS = ["front", "occip"]
VOX_UM = 20.0

# surfaces
PLY_SUFFIX = "_dir_branch.ply"
PLY_COLORS_UPRIGHT = "auto"    # colour frame of the PLYs: 'auto' = read the "comment color_upright" header
                               # line written by vessel_orientation_isosurface.m (PLYs without it predate
                               # COLOR_UPRIGHT and are treated as voxel-axis colours); True / False forces it
SMOOTH_SHADING = True

# optic axis (D.orient convention, as in the MATLAB scripts; see orientation-convention.md)
ORIENT_FIELD = "orient"
ORIENT_UNITS = "deg"           # 'deg' | 'rad'
ORIENT_ZERO_AXIS = "dim2"
ORIENT_CCW = False
GLYPH_SCOPE = "wm"             # glyphs in: 'wm' (mask_wm & mask) | 'tissue' (mask) | 'all'
GLYPH_STEP_UM = 200.0          # in-plane grid spacing (dim1, dim2)
GLYPH_STEP_Z_UM = 200.0        # through-plane grid spacing (dim3)
GLYPH_LEN_UM = 160.0           # segment length
GLYPH_WIDTH_PX = 3
GLYPH_TUBES = True             # render lines as shaded tubes
RET_FIELD = None               # e.g. 'ret': drop glyphs with retardance < RET_MIN (None = keep all)
RET_MIN = 0.0

# glyphs + surfaces
NEAR_UM = 400.0                # glyphs within this distance of a vessel / EPVS surface (None = all)
SURFACE_STYLE = "solid"        # 'solid' (colours below) | 'ply' (axis colours; the ball key is added)
VESSEL_SOLID = (0.85, 0.85, 0.85)
VESSEL_OPACITY = 1.0
EPVS_SOLID = (1.0, 1.0, 1.0)
EPVS_OPACITY = 0.4
DEPTH_PEELING = False          # exact translucency; off by default (blanked translucent surfaces with Mesa in testing)

# video
DURATION_S = 10                # length of one full turn (seconds); --test keeps it, with fewer frames
FPS = 30                       # frames per second (--test: TEST_FPS)
TEST_FPS = 6
WINDOW = (1280, 720)           # multiples of 16 avoid resizing by the encoder
ELEVATION_DEG = 20.0           # camera above the en-face plane (0 = pure en-face start)
VIEW_ANGLE_DEG = 30.0
ZOOM_MARGIN = 1.05             # > 1 leaves more room around the specimen
BACKGROUND = "black"
KEY_VIEWPORT = (0.80, 0.02, 0.99, 0.36)       # x0 y0 x1 y1 (fractions of the window)
KEY2_VIEWPORT = (0.60, 0.02, 0.79, 0.36)      # second key (ball) when SURFACE_STYLE = 'ply'
CRF_X264 = 18                  # H.264 quality (libx264 CRF): 18 = visually lossless, lower = larger files

CLASS_LABEL = {"vessel": "vessels", "epvs": "EPVS"}


# =============================== Geometry =======================================================

def norm_key(s):
    return re.sub(r"[^a-z0-9]", "", s.lower())


def rot_k(sub, reg):
    """rot90 k making the dim-3 slices upright (top = gyrus), as in the MATLAB scripts."""
    s = norm_key(sub)
    occ = "occ" in reg.lower()
    if occ and s in ("caa6", "caa22"):
        return -1
    if occ and s == "caa26":
        return 1
    return 0


def to_display(P, k):
    """(dim1, dim2, dim3) -> world (X right, Y up, Z through-plane) after rot90(k) of the image."""
    P = np.asarray(P, dtype=float)
    X, Y, Z = P[:, 1], -P[:, 0], P[:, 2]
    a = k * np.pi / 2
    c, s = np.cos(a), np.sin(a)
    return np.column_stack([c * X - s * Y, s * X + c * Y, Z])


def hsv_to_rgb(h, s=1.0, v=1.0):
    h = np.mod(np.asarray(h, dtype=float), 1.0)
    s = np.broadcast_to(np.asarray(s, dtype=float), h.shape)
    v = np.broadcast_to(np.asarray(v, dtype=float), h.shape)
    h6 = h * 6.0
    i = np.floor(h6).astype(int) % 6
    f = h6 - np.floor(h6)
    p, q, t = v * (1 - s), v * (1 - s * f), v * (1 - s * (1 - f))
    r = np.choose(i, [v, q, p, p, t, v])
    g = np.choose(i, [t, v, v, q, p, p])
    b = np.choose(i, [p, p, t, v, v, q])
    return np.stack([r, g, b], axis=-1)


def wheel_hue(dx, dy):
    """Shared upright wheel: hue = mod(phi/pi + 0.5, 1), phi CCW from screen right (vertical = red)."""
    return np.mod(np.arctan2(dy, dx) / np.pi + 0.5, 1.0)


# =============================== Inputs =========================================================

def ply_header(path):
    """Header comments of a PLY file as {key: value} (e.g. color_upright, rot90_k)."""
    info = {}
    with open(path, "rb") as f:
        for _ in range(200):
            line = f.readline().decode("ascii", "replace").strip()
            if line == "end_header" or not line:
                break
            if line.startswith("comment "):
                parts = line.split()
                if len(parts) == 3:
                    info[parts[1]] = parts[2]
    return info


def ply_colors_upright(path, k):
    """True if the PLY colours are in the upright display frame (from the header, or the config)."""
    if PLY_COLORS_UPRIGHT in (True, False):
        return PLY_COLORS_UPRIGHT
    h = ply_header(path)
    if "rot90_k" in h and int(h["rot90_k"]) != k:
        print(f"    warning: {os.path.basename(path)} was written for rot90 k = {h['rot90_k']}, "
              f"this script uses k = {k} (check rot_k in both scripts)")
    if "color_upright" in h:
        return h["color_upright"] == "1"
    print(f"    {os.path.basename(path)}: no color_upright header (written before COLOR_UPRIGHT); "
          "treating colours as voxel-axis")
    return False


def load_ply(path, k):
    upright = ply_colors_upright(path, k)
    m = pv.read(path)
    name = None
    for n in m.point_data.keys():
        a = np.asarray(m.point_data[n])
        if a.ndim == 2 and a.shape[1] in (3, 4) and a.dtype == np.uint8:
            name = n
            break
    if name is None:
        raise ValueError(f"{path}: no per-vertex uint8 RGB")
    rgb = np.asarray(m.point_data[name])[:, :3].copy()
    swap = (not upright) and k % 2 != 0
    if swap:
        rgb = rgb[:, [1, 0, 2]]                     # |dim1| <-> |dim2|: R = vertical on screen
    m.point_data.clear()
    m.points = to_display(m.points, k).astype(np.float32)
    m.point_data["RGB"] = rgb
    m.field_data["colour_note"] = np.array([("upright in file" if upright else "voxel-axis in file")
                                            + ("; R/G swapped for display" if swap else "")])
    return m


def resolve(names, key, exact):
    nk = norm_key(key)
    nn = [norm_key(n) for n in names]
    hit = [n for n, m in zip(names, nn) if m == nk]
    if not hit and not exact:
        hit = [n for n, m in zip(names, nn) if m.startswith(nk)]
    if len(hit) != 1:
        raise KeyError(f'Could not uniquely resolve "{key}" among: {", ".join(names)}')
    return hit[0]


def load_volume_fields(sub, reg, fields, strides):
    """Strided read of struct fields caa<sub>.<reg>.<field> from the subject .mat file.
    Returns {field: array in MATLAB order (dim1, dim2, dim3)} (missing fields -> None) and the offsets."""
    key = norm_key(sub)
    path = os.path.join(ROOT, MAT_PATH[key])
    off = [s // 2 for s in strides]
    out = {}
    import h5py
    if h5py.is_hdf5(path):                            # MATLAB -v7.3
        with h5py.File(path, "r") as f:
            var = resolve([n for n in f.keys() if not n.startswith("#")], key, True)
            g = f[var]
            g = g[resolve(list(g.keys()), reg, False)]
            for fld in fields:
                if fld is None or fld not in g:
                    out[fld] = None
                    continue
                ds = g[fld]                           # HDF5 order (dim3, dim2, dim1)
                a = ds[off[2]::strides[2], off[1]::strides[1], off[0]::strides[0]]
                out[fld] = np.ascontiguousarray(np.transpose(a, (2, 1, 0)))
    else:                                             # older MAT versions
        from scipy.io import loadmat
        S = loadmat(path, variable_names=[key], simplify_cells=True)
        g = S[resolve(list(S.keys()), key, True)]
        g = g[resolve(list(g.keys()), reg, False)]
        for fld in fields:
            if fld is None or fld not in g:
                out[fld] = None
                continue
            a = np.asarray(g[fld])
            if a.ndim == 2:
                a = a[:, :, None]
            out[fld] = a[off[0]::strides[0], off[1]::strides[1], off[2]::strides[2]]
    return out, off


def load_glyphs(sub, reg, k):
    """Glyph centres (world um), unit directions (world) and RGB (uint8) on a regular grid."""
    s12 = max(1, int(round(GLYPH_STEP_UM / VOX_UM)))
    s3 = max(1, int(round(GLYPH_STEP_Z_UM / VOX_UM)))
    strides = [s12, s12, s3]
    flds = [ORIENT_FIELD, "mask_wm", "mask", RET_FIELD]
    V, off = load_volume_fields(sub, reg, [f for f in flds if f], strides)
    o = V[ORIENT_FIELD]
    if o is None:
        raise KeyError(f"{sub} {reg}: no field {ORIENT_FIELD}")
    o = o.astype(float)
    keep = np.isfinite(o)
    if GLYPH_SCOPE in ("wm", "tissue") and V.get("mask") is not None:
        keep &= V["mask"].astype(bool)
    if GLYPH_SCOPE == "wm":
        if V.get("mask_wm") is None:
            raise KeyError(f"{sub} {reg}: no mask_wm for GLYPH_SCOPE = 'wm'")
        keep &= V["mask_wm"].astype(bool)
    if RET_FIELD and V.get(RET_FIELD) is not None:
        keep &= V[RET_FIELD].astype(float) >= RET_MIN
    i1, i2, i3 = np.nonzero(keep)
    th = o[i1, i2, i3]
    if ORIENT_UNITS == "deg":
        th = np.deg2rad(th)
    # inverse of display_to_conv: thDisp = sgn*theta + th0; t = (-sin thDisp, cos thDisp) in (dim1, dim2)
    sgn = 1.0 if ORIENT_CCW else -1.0
    th0 = -np.pi / 2 if ORIENT_ZERO_AXIS == "dim1" else 0.0
    thd = sgn * th + th0
    T = np.column_stack([-np.sin(thd), np.cos(thd), np.zeros_like(thd)])
    D = to_display(T, k)
    C = to_display(np.column_stack([(off[0] + i1 * strides[0]), (off[1] + i2 * strides[1]),
                                    (off[2] + i3 * strides[2])]) * VOX_UM, k)
    rgb = (255 * hsv_to_rgb(wheel_hue(D[:, 0], D[:, 1]))).round().astype(np.uint8)
    return C, D, rgb


def glyph_polydata(C, D, rgb, length):
    n = len(C)
    P = np.empty((2 * n, 3), dtype=np.float32)
    P[0::2] = C - D * length / 2
    P[1::2] = C + D * length / 2
    lines = np.column_stack([np.full(n, 2), 2 * np.arange(n), 2 * np.arange(n) + 1]).ravel()
    pd = pv.PolyData(P, lines=lines)
    pd.point_data["RGB"] = np.repeat(rgb, 2, axis=0)
    return pd


# =============================== Keys ===========================================================

def ball_key():
    """3-D key: R = |vertical|, G = |horizontal|, B = |through-plane| (upright display frame)."""
    s = pv.Sphere(radius=1.0, theta_resolution=120, phi_resolution=120)
    n = np.asarray(s.points) / np.linalg.norm(s.points, axis=1, keepdims=True)
    s.point_data["RGB"] = (255 * np.abs(n[:, [1, 0, 2]])).round().astype(np.uint8)
    return s


def wheel_key():
    """En-face hue wheel lying in the en-face (X-Y) plane, same as colorwheel_common.png."""
    d = pv.Disc(inner=0.45, outer=1.0, r_res=4, c_res=360)
    p = np.asarray(d.points)
    d.point_data["RGB"] = (255 * hsv_to_rgb(wheel_hue(p[:, 0], p[:, 1]))).round().astype(np.uint8)
    return d


def add_key(pl, poly, viewport, spins=True):
    """Key in its own transparent layer in a corner; returns the actor. spins = True: viewed from the
    same elevation as the tissue and spun with it (3-D ball); False: stationary and facing the viewer,
    top = up on screen (2-D wheel)."""
    ren = vtkRenderer()
    ren.SetViewport(*viewport)
    ren.SetLayer(1)                                   # layer > 0: transparent background
    rw = getattr(pl, "render_window", None) or pl.ren_win
    rw.SetNumberOfLayers(2)
    rw.AddRenderer(ren)
    mp = vtkPolyDataMapper()
    mp.SetInputData(poly)
    mp.SetScalarModeToUsePointFieldData()
    mp.SelectColorArray("RGB")
    mp.SetColorModeToDirectScalars()
    mp.ScalarVisibilityOn()
    act = vtkActor()
    act.SetMapper(mp)
    ren.AddActor(act)
    cam = ren.GetActiveCamera()
    cam.SetFocalPoint(0, 0, 0)
    cam.SetPosition(0, 0, 6)
    cam.SetViewUp(0, 1, 0)
    cam.SetViewAngle(30)
    if spins:
        cam.Elevation(ELEVATION_DEG)
    cam.OrthogonalizeViewUp()
    ren.ResetCameraClippingRange()
    return act


# =============================== Rendering ======================================================

def render_spin(items, keys, title, key_text, out_mp4, n_frames, fps, window):
    """items: list of (mesh, add_mesh kwargs); keys: list of (polydata, viewport)."""
    pl = pv.Plotter(off_screen=True, window_size=list(window))
    pl.set_background(BACKGROUND)
    lo = np.min([m.bounds[0::2] for m, _ in items], axis=0)
    hi = np.max([m.bounds[1::2] for m, _ in items], axis=0)
    ctr = (lo + hi) / 2
    radius = 0.5 * np.linalg.norm(hi - lo) * ZOOM_MARGIN
    spin = []
    for m, kw in items:
        a = pl.add_mesh(m, **kw)
        a.SetOrigin(*ctr)
        spin.append(a)
    if DEPTH_PEELING and any(kw.get("opacity", 1.0) < 1.0 for _, kw in items):
        try:
            pl.enable_depth_peeling()
        except Exception:                             # noqa: BLE001
            pass
    for poly, vp, spins in keys:
        act = add_key(pl, poly, vp, spins)
        if spins:
            spin.append(act)
    pl.add_text(title, position="upper_left", font_size=11, color="white")
    if key_text:
        pl.add_text(key_text, position="upper_right", font_size=9, color="white")

    cam = pl.camera
    d = radius / np.sin(np.deg2rad(VIEW_ANGLE_DEG / 2))
    cam.SetFocalPoint(*ctr)
    cam.SetPosition(ctr[0], ctr[1], ctr[2] + d)
    cam.SetViewUp(0, 1, 0)
    cam.SetViewAngle(VIEW_ANGLE_DEG)
    cam.Elevation(ELEVATION_DEG)
    cam.OrthogonalizeViewUp()
    try:
        pl.renderer.camera_set = True                 # keep PyVista from resetting the camera
    except Exception:                                 # noqa: BLE001
        pass

    stem = out_mp4[:-4]
    os.makedirs(os.path.dirname(out_mp4), exist_ok=True)
    fdir = None
    if VIDEO_CODEC:
        pl.open_movie(out_mp4, framerate=fps, quality=None, codec=VIDEO_CODEC, pixelformat="yuv420p",
                  output_params=codec_params(VIDEO_CODEC))   # quality=None: rate control set explicitly
    else:                                             # PNG frame sequence (no ffmpeg needed)
        fdir = f"{stem}_frames"
        os.makedirs(fdir, exist_ok=True)
    t0 = time.time()
    for i in range(n_frames):
        ang = 360.0 * i / n_frames
        for a in spin:
            a.SetOrientation(0, ang, 0)               # turntable about the screen-vertical axis
        pl.renderer.ResetCameraClippingRange()
        if fdir:
            pl.screenshot(os.path.join(fdir, f"frame_{i:04d}.png"))
        else:
            pl.write_frame()
        if i == 0:
            pl.screenshot(f"{stem}_start.png")
        if i == n_frames // 4:
            pl.screenshot(f"{stem}_quarter.png")
    pl.close()
    print(f"    wrote {fdir or out_mp4} ({n_frames} frames, {time.time() - t0:.0f} s)")


def surface_kwargs(cls, style):
    if style == "ply":
        return dict(scalars="RGB", rgb=True, smooth_shading=SMOOTH_SHADING, specular=0.1)
    col, op = (VESSEL_SOLID, VESSEL_OPACITY) if cls == "vessel" else (EPVS_SOLID, EPVS_OPACITY)
    return dict(color=col, opacity=op, smooth_shading=SMOOTH_SHADING, specular=0.1)


def glyph_kwargs():
    return dict(scalars="RGB", rgb=True, line_width=GLYPH_WIDTH_PX,
                render_lines_as_tubes=GLYPH_TUBES, lighting=False)


BALL_TEXT = "Axis colour: R = vertical (toward gyrus)\nG = horizontal   B = through-plane"
WHEEL_TEXT = ("Optic axis: en-face direction on the upright section (wheel)\n"
              "red = vertical (toward gyrus), cyan = horizontal")


# =============================== Main ===========================================================

def check_ffmpeg():
    """Find an ffmpeg executable that actually runs (MP4 output) before any rendering; exit with the
    reason and instructions if none does."""
    import shutil
    import subprocess
    cands, errors = [], []
    if os.environ.get("IMAGEIO_FFMPEG_EXE"):
        cands.append(os.environ["IMAGEIO_FFMPEG_EXE"])
    try:                                              # binary bundled with pip's imageio-ffmpeg
        import imageio_ffmpeg
        b = os.path.join(os.path.dirname(imageio_ffmpeg.__file__), "binaries")
        if os.path.isdir(b):
            cands += [os.path.join(b, f) for f in sorted(os.listdir(b)) if f.startswith("ffmpeg")]
    except Exception:                                 # noqa: BLE001
        pass
    cands += [os.path.join(sys.prefix, "bin", "ffmpeg"), shutil.which("ffmpeg") or ""]
    seen = set()
    for exe in cands:
        if not exe or exe in seen or not os.path.isfile(exe):
            continue
        seen.add(exe)
        try:
            r = subprocess.run([exe, "-version"], capture_output=True, text=True, timeout=30)
            if r.returncode == 0:
                os.environ["IMAGEIO_FFMPEG_EXE"] = exe
                return exe
            errors.append(f"  {exe}: exit {r.returncode}: {(r.stderr or r.stdout).strip()[:300]}")
        except Exception as e:                        # noqa: BLE001
            errors.append(f"  {exe}: {e}")
    msg = "No working ffmpeg executable (needed for MP4).\n"
    msg += ("Found but failed to run:\n" + "\n".join(errors) + "\n") if errors else "None found.\n"
    msg += ("Fixes (in this environment):\n"
            "  pip install --force-reinstall --no-deps imageio-ffmpeg   # pip wheel ships a static ffmpeg\n"
            "  or: module load ffmpeg   (system ffmpeg, if available)")
    print(msg)
    return None


VIDEO_CODECS = ["libx264", "libopenh264", "mpeg4"]   # tried in this order (mpeg4 is built into every ffmpeg)
VIDEO_CODEC = None                                          # chosen at start-up by pick_codec()


def codec_params(codec):
    """ffmpeg output options for MP4s that play in Windows, PowerPoint, macOS and browsers: H.264 Main
    profile (libx264) at CRF_X264, 4:2:0 colour, index (moov atom) at the start of the file.
    imageio's 'quality' is not used: some imageio-ffmpeg versions map it to -crf 0 (lossless H.264,
    High 4:4:4 Predictive profile), which Windows players and PowerPoint cannot decode."""
    p = ["-movflags", "+faststart"]
    if codec == "libx264":
        p += ["-crf", str(CRF_X264), "-preset", "medium", "-profile:v", "main", "-level", "4.0"]
    elif codec == "libopenh264":
        p += ["-b:v", "8M"]
    elif codec == "mpeg4":
        p += ["-q:v", "3"]
    return p


def pick_codec(exe):
    """First codec in VIDEO_CODECS that this ffmpeg can actually encode an MP4 with (tested on a tiny
    clip), so imageio does not have to parse 'ffmpeg -encoders' (fails with some conda builds)."""
    import subprocess
    import tempfile
    frame = bytes(32 * 32 * 3)
    errors = []
    with tempfile.TemporaryDirectory() as d:
        for codec in VIDEO_CODECS:
            out = os.path.join(d, f"t_{codec}.mp4")
            cmd = [exe, "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", "32x32",
                   "-r", "10", "-i", "-", "-c:v", codec, "-pix_fmt", "yuv420p", out]
            try:
                r = subprocess.run(cmd, input=frame * 3, capture_output=True, timeout=60)
                if r.returncode == 0 and os.path.getsize(out) > 0:
                    return codec
                errors.append(f"  {codec}: {r.stderr.decode(errors='replace').strip()[:200]}")
            except Exception as e:                    # noqa: BLE001
                errors.append(f"  {codec}: {e}")
    print(f"{exe} cannot encode MP4 with any of {VIDEO_CODECS}:\n" + "\n".join(errors))
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("iso_dir", help="output folder of vessel_orientation_isosurface.m (contains <sub>_<reg>/)")
    ap.add_argument("--out", default=None, help="video folder (default <iso_dir>/videos)")
    ap.add_argument("--root", default=None, help="folder containing the subject .mat files (MAT_PATH)")
    ap.add_argument("--subjects", nargs="+", default=SUBJECTS)
    ap.add_argument("--regions", nargs="+", default=REGIONS)
    ap.add_argument("--jobs", nargs="+", default=["surfaces", "glyphs", "combined"],
                    choices=["surfaces", "glyphs", "combined"])
    ap.add_argument("--duration", type=float, default=DURATION_S, help="seconds per full turn")
    ap.add_argument("--fps", type=int, default=None, help=f"frames per second (default {FPS}; --test {TEST_FPS})")
    ap.add_argument("--format", choices=["mp4", "png"], default="mp4",
                    help="mp4 (needs ffmpeg; falls back to png if none works) or png frame sequence")
    ap.add_argument("--test", action="store_true", help="quick check: 24 frames, 640x368")
    args = ap.parse_args()
    global VIDEO_CODEC
    if args.format == "mp4":
        exe = check_ffmpeg()
        VIDEO_CODEC = pick_codec(exe) if exe else None
        if VIDEO_CODEC:
            print(f"ffmpeg: {exe} (codec {VIDEO_CODEC})")
        else:
            print("-> no usable MP4 encoder: writing PNG frame sequences instead (see --format png)")
    if not VIDEO_CODEC:
        print("Output: PNG frames, one folder per video (<name>_frames/frame_0000.png ...)")
    if args.root:
        globals()["ROOT"] = args.root
    fps = args.fps or (TEST_FPS if args.test else FPS)
    nf = max(4, int(round(args.duration * fps)))          # frames for one turn
    window = (640, 368) if args.test else WINDOW
    print(f"Video: {nf} frames at {fps} fps = {nf / fps:.1f} s per turn, {window[0]} x {window[1]} px")
    out_root = args.out or os.path.join(args.iso_dir, "videos")

    for sub in args.subjects:
        for reg in args.regions:
            base = f"{sub}_{reg}"
            vol_dir = os.path.join(args.iso_dir, base)
            out_dir = os.path.join(out_root, base)
            k = rot_k(sub, reg)
            print(f"\n{base} (rot90 k = {k})")

            meshes = {}
            if {"surfaces", "combined"} & set(args.jobs):
                for cls in ("vessel", "epvs"):
                    p = os.path.join(vol_dir, f"{base}_{cls}{PLY_SUFFIX}")
                    if os.path.exists(p):
                        meshes[cls] = load_ply(p, k)
                        print(f"  {cls}: {meshes[cls].n_points} vertices, {meshes[cls].n_cells} faces, "
                              f"colours {meshes[cls].field_data['colour_note'][0]}")
                    else:
                        print(f"  {cls}: {p} not found, skipped")

            if "surfaces" in args.jobs:
                for cls, m in meshes.items():
                    render_spin([(m, surface_kwargs(cls, "ply"))], [(ball_key(), KEY_VIEWPORT, True)],
                                f"{sub} {reg}: {CLASS_LABEL[cls]}, structure-tensor axis (branch)",
                                BALL_TEXT, os.path.join(out_dir, f"{base}_{cls}_spin.mp4"),
                                nf, fps, window)

            if {"glyphs", "combined"} & set(args.jobs):
                try:
                    C, D, rgb = load_glyphs(sub, reg, k)
                except (KeyError, OSError) as e:
                    print(f"  optic axis skipped: {e}")
                    continue
                print(f"  optic-axis glyphs: {len(C)} (grid {GLYPH_STEP_UM:g} x {GLYPH_STEP_Z_UM:g} um)")
                if "glyphs" in args.jobs and len(C):
                    render_spin([(glyph_polydata(C, D, rgb, GLYPH_LEN_UM), glyph_kwargs())],
                                [(wheel_key(), KEY_VIEWPORT, False)],
                                f"{sub} {reg}: white-matter optic axis", WHEEL_TEXT,
                                os.path.join(out_dir, f"{base}_optic_axis_glyphs_spin.mp4"),
                                nf, fps, window)
                if "combined" in args.jobs and meshes:
                    sel = np.ones(len(C), bool)
                    if NEAR_UM is not None and len(C):
                        from scipy.spatial import cKDTree
                        verts = np.vstack([np.asarray(m.points) for m in meshes.values()])
                        dist, _ = cKDTree(verts).query(C, distance_upper_bound=NEAR_UM)
                        sel = np.isfinite(dist)
                    print(f"  glyphs within {NEAR_UM} um of a surface: {sel.sum()}")
                    items = [(meshes[c], surface_kwargs(c, SURFACE_STYLE)) for c in ("vessel", "epvs")
                             if c in meshes]
                    if sel.any():
                        items.append((glyph_polydata(C[sel], D[sel], rgb[sel], GLYPH_LEN_UM), glyph_kwargs()))
                    keys = [(wheel_key(), KEY_VIEWPORT, False)]
                    txt = WHEEL_TEXT + "\nvessels: gray, EPVS: translucent white"
                    if SURFACE_STYLE == "ply":
                        keys.append((ball_key(), KEY2_VIEWPORT, True))
                        txt = WHEEL_TEXT + "\nsurfaces (ball): " + BALL_TEXT.replace("Axis colour: ", "")
                    render_spin(items, keys, f"{sub} {reg}: optic axis near vessels / EPVS", txt,
                                os.path.join(out_dir, f"{base}_optic_axis_glyphs_surfaces_spin.mp4"),
                                nf, fps, window)
    print("\nDone.")


if __name__ == "__main__":
    sys.exit(main())
