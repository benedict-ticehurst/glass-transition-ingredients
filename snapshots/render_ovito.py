"""Headless OVITO renders of files 10-12 and 15-17 (Tachyon), so the report figures are reproducible without the GUI.
Needs the OVITO Python module 3.10 in its own environment (3.17 failed headless on Vulkan), e.g.
    mamba create -p ovenv -c conda-forge python=3.11 libopengl libegl libgl && ovenv/bin/pip install ovito==3.10.6
    QT_QPA_PLATFORM=offscreen LD_LIBRARY_PATH=ovenv/lib ovenv/bin/python snapshots/render_ovito.py
Colours are the particle types written by prepare_ovito.py: 1 red, 2 blue (crystal), 3 yellow, 4 purple.
Side views (Front, along y) use one fixed scale (PX_PER_SIGMA) so the thin and thick films compare to scale.
Reads and writes report/draft/ovito/ (the .dump files from prepare_ovito.py; a <name>.png next to each).
"""
import os, warnings
warnings.filterwarnings("ignore", message=".*OVITO.*PyPI")
from ovito.io import import_file
from ovito.vis import Viewport, TachyonRenderer
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "report", "draft", "ovito"))

COL = {1: (0.90, 0.25, 0.25), 2: (0.35, 0.40, 0.90), 3: (0.98, 0.85, 0.10), 4: (0.60, 0.30, 0.75)}
PX_PER_SIGMA = 30
REN = TachyonRenderer(ambient_occlusion=True, shadows=False, antialiasing_samples=12)

def load(name):
    p = import_file(f"{name}.dump")
    def style(frame, data):
        types = data.particles_.particle_types_
        for t in types.types:
            t_ = types.make_mutable(t); t_.color = COL.get(t.id, (0.6, 0.6, 0.6)); t_.radius = 0.5
    p.modifiers.append(style)
    data = p.compute(); data.cell.vis.enabled = False
    p.add_to_scene(); return p, data

def side(name):
    """Front orthographic view, fixed pixels per sigma; image sized to the film's extent."""
    p, data = load(name); pos = data.particles.positions
    x0, x1 = pos[:, 0].min() - 0.6, pos[:, 0].max() + 0.6; z0, z1 = pos[:, 2].min() - 0.6, pos[:, 2].max() + 0.6
    W, H = int((x1 - x0) * PX_PER_SIGMA), int((z1 - z0) * PX_PER_SIGMA)
    vp = Viewport(type=Viewport.Type.Ortho, camera_dir=(0, 1, 0), camera_up=(0, 0, 1),
                  camera_pos=((x0 + x1) / 2, -50, (z0 + z1) / 2), fov=(z1 - z0) / 2)
    vp.render_image(size=(W, H), filename=f"{name}.png", background=(1, 1, 1), renderer=REN)
    p.remove_from_scene(); print("rendered", name, W, "x", H)

def top(name, size=900):
    p, data = load(name)
    vp = Viewport(type=Viewport.Type.Top); vp.zoom_all(size=(size, size))
    vp.render_image(size=(size, size), filename=f"{name}.png", background=(1, 1, 1), renderer=REN)
    p.remove_from_scene(); print("rendered", name)

for n in ("17_film2.7sigma_eps1.3_slice", "10_film64sigma_eps1.3_glass_thick",
          "15_mobility_frame_eps0.5_T0.46_t50", "16_mobility_frame_eps1.3_T0.46_t50"):
    side(n)
for n in ("11_boundlayer_rough_eps2.0", "12_boundlayer_smooth_epsw6.36"):
    top(n)
