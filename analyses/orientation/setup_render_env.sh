#!/usr/bin/env bash
# setup_render_env.sh
# Creates the conda environment for render_orientation_spin.py (PyVista + headless VTK + MP4 output).
#
#   bash setup_render_env.sh                     # env "psoct-render" in the default conda envs folder
#   ENV_PREFIX=/projectnb/npbssmic/ns/conda/psoct-render bash setup_render_env.sh
#                                                # env at an explicit path (recommended on the SCC:
#                                                # home directories have a small quota)
#
# Conda: uses "module load miniconda" if available (BU SCC), else an existing conda in PATH or
# ~/miniconda3, else installs Miniconda to $MINICONDA_DIR (default ~/miniconda3).
# VTK: tries the conda-forge OSMesa build first (renders without a display, no xvfb needed);
# if that cannot be solved it falls back to the standard build, which needs a display or xvfb-run.
set -euo pipefail

ENV_NAME="${ENV_NAME:-psoct-render}"
ENV_PREFIX="${ENV_PREFIX:-}"
PY_VER="${PY_VER:-3.11}"
MINICONDA_DIR="${MINICONDA_DIR:-$HOME/miniconda3}"

# ---- conda ----
if ! command -v conda >/dev/null 2>&1; then
    if command -v module >/dev/null 2>&1 && module load miniconda >/dev/null 2>&1; then
        echo "Using: module load miniconda"
    elif [ -f "$MINICONDA_DIR/etc/profile.d/conda.sh" ]; then
        echo "Using Miniconda in $MINICONDA_DIR"
    else
        echo "Installing Miniconda to $MINICONDA_DIR"
        inst="$(mktemp -d)/miniconda.sh"
        curl -fsSL https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -o "$inst"
        bash "$inst" -b -p "$MINICONDA_DIR"
        rm -f "$inst"
    fi
fi
if ! command -v conda >/dev/null 2>&1 || ! type conda 2>/dev/null | grep -q function; then
    base="$(conda info --base 2>/dev/null || echo "$MINICONDA_DIR")"
    set +u   # conda's shell scripts reference unset variables
    # shellcheck disable=SC1091
    source "$base/etc/profile.d/conda.sh"
    set -u
fi

if [ -n "$ENV_PREFIX" ]; then TARGET=(-p "$ENV_PREFIX"); ACT="$ENV_PREFIX"; else TARGET=(-n "$ENV_NAME"); ACT="$ENV_NAME"; fi

PKGS=(python="$PY_VER" numpy scipy h5py imageio imageio-ffmpeg pyvista)

# ---- create (OSMesa VTK first) ----
echo "Creating environment $ACT (conda-forge, OSMesa VTK) ..."
if conda create -y "${TARGET[@]}" --override-channels -c conda-forge "${PKGS[@]}" "vtk-base=*=osmesa*"; then
    HEADLESS=osmesa
else
    echo "OSMesa VTK could not be installed; using the standard VTK build (needs a display or xvfb-run)."
    conda create -y "${TARGET[@]}" --override-channels -c conda-forge "${PKGS[@]}"
    HEADLESS=display
fi

set +u; conda activate "$ACT"; set -u

# ---- self-test: off-screen render + MP4 ----
echo "Self-test ..."
TEST_DIR="$(mktemp -d)"
cat > "$TEST_DIR/t.py" <<'EOF'
import os, sys
os.environ.setdefault("PYVISTA_OFF_SCREEN", "true")
import numpy as np, pyvista as pv, vtk
out = sys.argv[1]
pl = pv.Plotter(off_screen=True, window_size=[320, 240])
s = pv.Sphere()
s.point_data["RGB"] = (255 * np.abs(s.points / np.linalg.norm(s.points, axis=1, keepdims=True))).astype(np.uint8)
pl.add_mesh(s, scalars="RGB", rgb=True)
pl.open_movie(os.path.join(out, "t.mp4"), framerate=10)
for i in range(10):
    pl.camera.Azimuth(36); pl.write_frame()
pl.screenshot(os.path.join(out, "t.png")); pl.close()
print("VTK", vtk.vtkVersion.GetVTKVersion(), "| pyvista", pv.__version__, "| render + MP4 OK")
EOF
if python "$TEST_DIR/t.py" "$TEST_DIR"; then
    OK=1
elif command -v xvfb-run >/dev/null 2>&1 && xvfb-run -a python "$TEST_DIR/t.py" "$TEST_DIR"; then
    OK=1; echo "Works under xvfb-run: run the renderer as  xvfb-run -a python render_orientation_spin.py ..."
else
    OK=0
fi
rm -rf "$TEST_DIR"

echo
if [ "$OK" = 1 ]; then
    echo "Environment ready ($HEADLESS VTK). Use it with:"
else
    echo "Environment created, but the off-screen render test failed. Options: run inside an SCC OnDemand"
    echo "desktop session, use xvfb-run, or install the OSMesa wheel:"
    echo "  pip uninstall -y vtk && pip install --extra-index-url https://wheels.vtk.org vtk-osmesa"
    echo "Then use it with:"
fi
echo "  conda activate $ACT"
echo "  python render_orientation_spin.py /projectnb/npbssmic/ns/CAA/figures/orientation/vessel_isosurface/<timestamp>"
