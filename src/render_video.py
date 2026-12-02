"""3D video of the bladeless fan CFD: cut-away body, rotating impeller (slowed down), tracer particles
advected along the computed streamlines (steady MRF solution). White background, Arial text.

usage: python3 render_video.py TRACKDIR OUTDIR [--test]
"""
import glob, json, os, sys
import numpy as np
import pyvista as pv

pv.OFF_SCREEN = True
TRK, OUT = sys.argv[1], sys.argv[2]
TEST = "--test" in sys.argv
os.makedirs(OUT, exist_ok=True)
cad = json.load(open("cad.json")); ZC, XB = cad["ZC"], cad["XB"]
FONT = "vid/arial.ttf"
W, H = 1920, 1080
FPS, DUR = 30, 20.0
NF = int(FPS * DUR)
VMAX = 6.0                      # colour scale [m/s]; faster particles saturate
T_SCALE = 0.35                  # physical seconds per video second (slow motion)
ROT_VIS = 0.6                   # visual impeller speed in video [rev/s] (real: thousands of rpm)

body = pv.read("constant/geometry/fan.stl")
imp = pv.read("constant/geometry/impeller.stl")
# cut-away of the base only (y > 0 half removed below z = 0.29) so the impeller and the inner path are visible;
# the loop stays whole
base_cut = body.clip_box((-1, 1, -1, 0.0, -0.01, 0.29), invert=True)
cut = base_cut


def load_tracks(path, stride=1, reverse=False):
    m = pv.read(path)
    out = []
    for i in range(m.n_cells):
        ids = m.get_cell(i).point_ids
        if len(ids) < 4: continue
        if reverse: ids = ids[::-1]
        P = m.points[ids]; U = m["U"][ids]
        sp = np.linalg.norm(U, axis=1)
        ds = np.linalg.norm(np.diff(P, axis=0), axis=1)
        dt = ds / np.maximum(0.5 * (sp[1:] + sp[:-1]), 0.05)
        t = np.r_[0, np.cumsum(dt)]
        out.append((P[::stride], sp[::stride], t[::stride], rng.uniform(0, 1)))
    return out


rng = np.random.default_rng(7)
fams = {}
for f in sorted(glob.glob(f"{TRK}/tracks_*.vtk")):
    name = os.path.basename(f)[7:-4]
    fams[name] = load_tracks(f, reverse=(name == "neckB"))
print({k: len(v) for k, v in fams.items()})

# particle emission: along every streamline, one particle every EMIT physical seconds (family dependent)
EMIT = {"inlet": 0.006, "neckF": 0.006, "neckB": 0.015, "behind": 0.05, "side": 0.2}


TAIL = 0.035   # tail length in physical seconds (streak)
NT = 6


def particles_at(tp):
    """Streaks: every particle drawn as a short polyline of its last TAIL seconds, coloured by speed."""
    segs, spds = [], []
    for fam, lines in fams.items():
        e = EMIT.get(fam, 0.05)
        for P, sp, t, ph in lines:
            T = t[-1]
            if T <= 0: continue
            k = np.arange(-1, int(tp / e) + 1)
            ages = tp - (k + ph) * e
            ages = ages[(ages >= 0) & (ages < T)]
            if len(ages) == 0: continue
            A = ages[:, None] - np.linspace(0, TAIL, NT)[None, :] * np.clip(ages[:, None] / TAIL, 0, 1)
            A = np.clip(A, 0, T)
            j = np.clip(np.searchsorted(t, A), 1, len(t) - 1)
            w = (A - t[j - 1]) / np.maximum(t[j] - t[j - 1], 1e-12)
            pts = P[j - 1] * (1 - w[..., None]) + P[j] * w[..., None]
            v = sp[j - 1] * (1 - w) + sp[j] * w
            segs.append(pts); spds.append(v)
    if not segs: return None
    pts = np.concatenate(segs); v = np.concatenate(spds)
    n = len(pts)
    flat = pts.reshape(-1, 3)
    cells = np.hstack([np.full((n, 1), NT), np.arange(n * NT).reshape(n, NT)]).ravel()
    poly = pv.PolyData(flat, lines=cells); poly["speed"] = v.ravel()
    return poly


def frame(k, pl):
    tv = k / FPS
    tp = 0.6 + tv * T_SCALE                       # start with the flow already established
    ang = 360.0 * ROT_VIS * tv
    im = imp.copy(); im.rotate_vector((0, 0, 1), ang, point=(XB, 0, 0), inplace=True)
    pl.clear_actors()
    pl.add_mesh(cut, color="#d7dade", smooth_shading=True, specular=0.25, name="body")
    pl.add_mesh(im, color="#a93226", smooth_shading=True, specular=0.4, name="imp")
    c = particles_at(tp)
    if c is not None:
        pl.add_mesh(c, scalars="speed", cmap="viridis", clim=(0, VMAX), line_width=2.5, show_scalar_bar=False,
                    name="parts")
    # camera: slow orbit around the fan, looking slightly downstream
    a = np.radians(-60 + 25 * np.sin(2 * np.pi * tv / DUR))
    R = 1.55
    pl.camera.position = (0.30 + R * np.cos(a), R * np.sin(a), 0.70)
    pl.camera.focal_point = (0.30, 0.0, 0.32)
    pl.camera.up = (0, 0, 1)
    pl.camera.view_angle = 30
    pl.screenshot(f"{OUT}/f{k:05d}.png")


pl = pv.Plotter(off_screen=True, window_size=(W, H))
pl.set_background("white")
pl.enable_anti_aliasing("ssaa")
ks = [int(NF * 0.4)] if TEST else range(NF)
for k in ks:
    frame(k, pl)
    if k % 50 == 0: print("frame", k, flush=True)
