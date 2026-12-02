"""Post-processing of the bladeless fan run: flow rates, velocities, figures (Arial, white background).

usage (inside WSL): python3 post_fan.py CASE TIME OUTDIR
Reads CASE/postProcessing/{primaryFlow,loopExitFlow,probes} and CASE/postProcessing/planes/TIME/*.vtk
"""
import glob, json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.tri import Triangulation
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vtkplane

for f in ["/mnt/c/Windows/Fonts/arial.ttf", "/mnt/c/Windows/Fonts/arialbd.ttf"]:
    if os.path.exists(f): font_manager.fontManager.addfont(f)
plt.rcParams.update({"font.family": "Arial", "font.size": 10, "axes.titlesize": 11, "savefig.dpi": 200,
                     "axes.labelsize": 10, "legend.fontsize": 9})

CASE, TIME, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUT, exist_ok=True)
cad = json.load(open(f"{CASE}/cad.json")); ZC, XB = cad["ZC"], cad["XB"]
res = {}


def series(name):
    fs = sorted(glob.glob(f"{CASE}/postProcessing/{name}/*/surfaceFieldValue.dat"), key=lambda p: float(p.split("/")[-2]))
    d = np.vstack([np.loadtxt(f, comments="#") for f in fs])
    d = d[np.unique(d[:, 0], return_index=True)[1]]
    return d[:, 0], np.abs(d[:, 1])


it, qp = series("primaryFlow"); it2, ql = series("loopExitFlow")
jT = int(np.argmin(abs(it - float(TIME)))); jT2 = int(np.argmin(abs(it2 - float(TIME))))
res["primary_Ls"] = 1e3 * qp[jT]; res["loop_exit_Ls"] = 1e3 * ql[jT2]; res["iterations"] = int(it[jT])
res["primary_Ls_last"] = 1e3 * qp[-1]; res["loop_exit_Ls_last"] = 1e3 * ql[-1]; res["iterations_last"] = int(it[-1])
fig, ax = plt.subplots(figsize=(7, 3.4))
ax.plot(it, 1e3 * qp, color="C0", lw=1.2, label="Primary flow (through the impeller and neck)")
ax.plot(it2, 1e3 * ql, color="C3", lw=1.2, label="Flow leaving the loop (exit plane)")
ax.set_xlabel("Iteration [-]"); ax.set_ylabel("Volumetric flow rate [L/s]"); ax.grid(True, ls=":", alpha=0.6)
ax.legend(loc="lower right"); ax.set_title("Convergence of the flow rates")
fig.tight_layout(); fig.savefig(f"{OUT}/fig_convergence.png"); plt.close(fig)

P = {os.path.basename(f)[:-4].split("_")[0]: vtkplane.read(f) for f in glob.glob(f"{CASE}/postProcessing/planes/{TIME}/*.vtk")}
print("planes", list(P))

# flow through the cross planes: positive axial flux only (the jet), and the full disc r < 0.5 m
for k in ["x009", "x030", "x060", "x100", "x150"]:
    if k not in P: continue
    s = P[k]; u = s["fields"]["U"]; A = s["area_vec"][:, 0]; A = np.abs(A); c = s["centre"]
    ux = u[:, 0]; rr = np.hypot(c[:, 1], c[:, 2] - ZC)
    pos = ux > 0
    if k == "x009":
        inside = rr < cad["R_S"] + (cad["C"] - cad["X_S"]) * np.tan(np.radians(9)) - 0.0005
        res["Q_" + k] = 1e3 * float((ux * A)[inside].sum())
    else:
        res["Q_" + k] = 1e3 * float((ux * A)[pos].sum())
    res["umax_" + k] = float(ux.max())
    print(k, "Q+ %.1f L/s  u_max %.2f m/s" % (res["Q_" + k], ux.max()))
res["multiplier_loop_exit"] = res["loop_exit_Ls"] / res["primary_Ls"]


def speed_plot(s, xr, zr, vmax, name, title, cmap="viridis", ax_labels=("x [m]", "z [m]"), plane="xz"):
    c = s["centre"]; u = s["fields"]["U"]; sp = np.linalg.norm(u, axis=1)
    pts = s["points"]; tri = s["tris"]
    X, Y = (pts[:, 0], pts[:, 2]) if plane == "xz" else ((pts[:, 1], pts[:, 2]) if plane == "yz" else (pts[:, 0], pts[:, 1]))
    keep = (c[:, 0 if plane != "yz" else 1] > xr[0] - 0.05) & (c[:, 0 if plane != "yz" else 1] < xr[1] + 0.05)
    T = Triangulation(X, Y, tri[keep])
    fig, ax = plt.subplots(figsize=(8, 8 * (zr[1] - zr[0]) / (xr[1] - xr[0]) + 0.8))
    ax.set_facecolor("#bfc3c9")
    im = ax.tripcolor(T, facecolors=np.clip(sp[keep], 0, vmax), cmap=cmap, vmin=0, vmax=vmax, rasterized=True)
    ax.set_xlim(*xr); ax.set_ylim(*zr); ax.set_aspect("equal")
    ax.set_xlabel(ax_labels[0]); ax.set_ylabel(ax_labels[1]); ax.set_title(title)
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02, extend="max"); cb.set_label("Velocity magnitude [m/s]")
    fig.tight_layout(); fig.savefig(f"{OUT}/{name}.png"); plt.close(fig)


if "midY" in P:
    s = P["midY"]
    speed_plot(s, (-0.25, 1.6), (0.0, 0.85), 4.0, "fig_midplane_speed", "Velocity magnitude, vertical mid-plane (y = 0)")
    speed_plot(s, (-0.01, 0.07), (ZC + 0.105, ZC + 0.158), 50.0, "fig_slit_jet", "Jet leaving the 1 mm slit, top of the loop (y = 0)")
    speed_plot(s, (-0.045, 0.125), (0.0, 0.29), 30.0, "fig_base_flow", "Flow path in the base: inlet windows, impeller, neck (y = 0)")
    # centreline velocity along the axis
    c = s["centre"]; u = s["fields"]["U"]
    line = (np.abs(c[:, 2] - ZC) < 0.004) & (c[:, 0] > 0.0) & (c[:, 0] < 2.4)
    o = np.argsort(c[line, 0]); xs, us = c[line, 0][o], u[line, 0][o]
    res["centreline"] = dict(x=xs[::3].tolist(), u=us[::3].tolist())
    for xq in [0.3, 0.5, 1.0, 1.5]:
        j = np.argmin(abs(xs - xq)); res[f"u_axis_{xq}"] = float(us[j])
    fig, ax = plt.subplots(figsize=(7, 3.4))
    ax.plot(xs, us, color="C0", lw=1.2)
    ax.set_xlabel("Distance from the loop nose along the axis, x [m]"); ax.set_ylabel("Axial velocity u [m/s]")
    ax.grid(True, ls=":", alpha=0.6); ax.set_title("Velocity on the loop axis")
    fig.tight_layout(); fig.savefig(f"{OUT}/fig_centreline.png"); plt.close(fig)

for k in ["x030", "x100"]:
    if k not in P: continue
    s = P[k]; pts = s["points"]; T = Triangulation(pts[:, 1], pts[:, 2], s["tris"])
    ux = s["fields"]["U"][:, 0]
    fig, ax = plt.subplots(figsize=(5.4, 4.6))
    im = ax.tripcolor(T, facecolors=np.clip(ux, -0.5, 4.0), cmap="viridis", vmin=-0.5, vmax=4.0, rasterized=True)
    ax.set_xlim(-0.45, 0.45); ax.set_ylim(0.0, 0.85); ax.set_aspect("equal")
    ax.set_xlabel("y [m]"); ax.set_ylabel("z [m]"); ax.set_title(f"Axial velocity at x = {float(k[1:]) / 100:.2f} m")
    cb = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.02, extend="both"); cb.set_label("u [m/s]")
    fig.tight_layout(); fig.savefig(f"{OUT}/fig_section_{k}.png"); plt.close(fig)

json.dump(res, open(f"{OUT}/summary.json", "w"), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != "centreline"}, indent=1))
