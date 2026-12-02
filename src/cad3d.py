"""3D CAD of a reconstructed 12-inch Air Multiplier style fan (gmsh / OpenCASCADE).

Frame: floor z = 0, loop axis along +x (air leaves towards +x), y lateral. Units: metres.
Parts
  fan       stationary body: hollow loop with 1 mm slit, neck, hollow base with 24 inlet windows,
            partition plate and impeller shroud
  impeller  mixed-flow impeller, 11 back-swept blades, hub and motor can (rotating)
  rotor     closed cylinder enclosing the impeller, used as the MRF cell zone
Writes STL files to constant/geometry and cad.json with the main dimensions.
"""
import json, os, sys
import numpy as np
import gmsh
import cad_section as cs

ZC = 0.552 - cs.R_OUT_MAX         # loop axis height: product height 552 mm
XB = 0.038                         # base / impeller axis position along x
R_BASE, T_BASE = 0.0735, 0.004     # base: 147 mm diameter, wall
Z_BASE_TOP, Z_CONE_TOP = 0.205, 0.235
R_NECK_O, R_NECK_I = 0.026, 0.022
Z_NECK_O_TOP, Z_NECK_I_TOP = 0.2605, 0.2650
N_WIN, Z_WIN, W_WIN = 24, (0.025, 0.095), 0.012
Z_PLATE, R_EYE = (0.110, 0.114), 0.028
SHROUD = ((0.028, 0.114), (0.055, 0.150))     # inner surface of the shroud cone (r, z)
T_SHROUD = 0.002
HUB = ((0.010, 0.112), (0.040, 0.146))
CAN = (0.040, 0.146, 0.180)                   # motor can radius, z0, z1
N_BLADE, T_BLADE, CLEAR, WRAP = 11, 0.0018, 0.0015, np.radians(70)
ROTOR = (0.058, 0.106, 0.184)                 # MRF zone radius, z0, z1


def poly_surface(pts):
    occ = gmsh.model.occ
    p = [occ.addPoint(*q) for q in pts]
    l = [occ.addLine(p[i], p[(i + 1) % len(p)]) for i in range(len(p))]
    return occ.addPlaneSurface([occ.addCurveLoop(l)])


def revolve_xr(poly_xr, axis_pt, axis_dir, plane):
    """Revolve a 2D polygon. plane='loop': (x, r) -> (x, 0, ZC + r) about the x axis.
    plane='base': (r, z) -> (XB + r, 0, z) about the vertical axis through XB."""
    if plane == "loop":
        pts = [(x, 0.0, ZC + r) for x, r in poly_xr]
    else:
        pts = [(XB + r, 0.0, z) for r, z in poly_xr]
    s = poly_surface(pts)
    out = gmsh.model.occ.revolve([(2, s)], *axis_pt, *axis_dir, 2 * np.pi)
    return [t for t in out if t[0] == 3]


def cone_shell(r0z0, r1z1, t):
    """Solid of revolution between a cone line and the same line offset outward by t."""
    (r0, z0), (r1, z1) = r0z0, r1z1
    d = np.array([r1 - r0, z1 - z0]); n = np.array([d[1], -d[0]]) / np.linalg.norm(d)   # outward normal
    poly = [(r0, z0), (r1, z1), (r1 + t * n[0], z1 + t * n[1]), (r0 + t * n[0], z0 + t * n[1])]
    return revolve_xr(poly, (XB, 0, 0), (0, 0, 1), "base")


def blade(k):
    """One back-swept blade as a ruled loft between a hub section and a tip section."""
    occ = gmsh.model.occ
    s = np.linspace(0.0, 1.0, 16)
    (rh0, zh0), (rh1, zh1) = HUB
    (rs0, zs0), (rs1, zs1) = SHROUD
    hub = np.c_[rh0 - 0.0015 + (rh1 - rh0) * s, zh0 + 0.0015 + (zh1 - zh0 - 0.002) * s]         # sunk into the hub
    d = np.array([rs1 - rs0, zs1 - zs0]); n = np.array([-d[1], d[0]]) / np.linalg.norm(d)     # inward normal
    tip = np.c_[rs0 + (rs1 - rs0) * s, zs0 + 0.001 + (zs1 - zs0 - 0.002) * s] + CLEAR * n
    phi0 = 2 * np.pi * k / N_BLADE
    wires = []
    for line in (hub, tip):
        r, z = line[:, 0], line[:, 1]
        th = phi0 - WRAP * s ** 1.4                        # wraps against the rotation (back swept)
        dth = 0.5 * T_BLADE / r
        side1 = [(XB + ri * np.cos(t + d_), ri * np.sin(t + d_), zi) for ri, zi, t, d_ in zip(r, z, th, dth)]
        side2 = [(XB + ri * np.cos(t - d_), ri * np.sin(t - d_), zi) for ri, zi, t, d_ in zip(r, z, th, dth)][::-1]
        pts = [occ.addPoint(*q) for q in side1 + side2]
        ln = [occ.addLine(pts[i], pts[(i + 1) % len(pts)]) for i in range(len(pts))]
        wires.append(occ.addWire(ln))
    return [t for t in occ.addThruSections(wires, makeSolid=True, makeRuled=True) if t[0] == 3]


def build():
    occ = gmsh.model.occ
    outer, plenum, solid, tmax = cs.section()
    ring = revolve_xr(list(solid.exterior.coords)[:-1], (0, 0, ZC), (1, 0, 0), "loop")
    # base, cone and neck: outer volume minus inner volume
    b_out = occ.addCylinder(XB, 0, 0, 0, 0, Z_BASE_TOP, R_BASE)
    c_out = occ.addCone(XB, 0, Z_BASE_TOP, 0, 0, Z_CONE_TOP - Z_BASE_TOP, R_BASE, R_NECK_O)
    n_out = occ.addCylinder(XB, 0, Z_CONE_TOP - 0.005, 0, 0, Z_NECK_O_TOP - Z_CONE_TOP + 0.005, R_NECK_O)
    body, _ = occ.fuse(ring, [(3, b_out), (3, c_out), (3, n_out)])
    ri = R_BASE - T_BASE
    b_in = occ.addCylinder(XB, 0, T_BASE, 0, 0, Z_BASE_TOP - T_BASE, ri)
    c_in = occ.addCone(XB, 0, Z_BASE_TOP, 0, 0, Z_CONE_TOP - Z_BASE_TOP - 0.002, ri, R_NECK_I)
    n_in = occ.addCylinder(XB, 0, Z_CONE_TOP - 0.010, 0, 0, Z_NECK_I_TOP - Z_CONE_TOP + 0.010, R_NECK_I)
    wins = []
    for k in range(N_WIN):
        a = 2 * np.pi * (k + 0.5) / N_WIN
        w = occ.addBox(-0.010, -W_WIN / 2, Z_WIN[0], 0.020, W_WIN, Z_WIN[1] - Z_WIN[0])
        occ.rotate([(3, w)], 0, 0, 0, 0, 0, 1, a)
        occ.translate([(3, w)], XB + R_BASE * np.cos(a), R_BASE * np.sin(a), 0)
        wins.append((3, w))
    body, _ = occ.cut(body, [(3, b_in), (3, c_in), (3, n_in)] + wins)
    # partition plate with the impeller eye, and the shroud cone
    plate = occ.addCylinder(XB, 0, Z_PLATE[0], 0, 0, Z_PLATE[1] - Z_PLATE[0], ri + 0.0005)
    eye = occ.addCylinder(XB, 0, Z_PLATE[0] - 0.001, 0, 0, Z_PLATE[1] - Z_PLATE[0] + 0.002, R_EYE)
    plate, _ = occ.cut([(3, plate)], [(3, eye)])
    shroud = cone_shell(SHROUD[0], SHROUD[1], T_SHROUD)
    body, _ = occ.fuse(body, plate + shroud)
    # impeller: hub cone + motor can + blades
    hub = revolve_xr([(0.0, HUB[0][1]), (HUB[0][0], HUB[0][1]), (HUB[1][0], HUB[1][1]), (0.0, HUB[1][1])],
                     (XB, 0, 0), (0, 0, 1), "base")
    can = occ.addCylinder(XB, 0, CAN[1] - 0.001, 0, 0, CAN[2] - CAN[1] + 0.001, CAN[0])
    blades = sum((blade(k) for k in range(N_BLADE)), [])
    # no boolean fuse (OCC fails on the blade/hub intersections): the impeller STL is the union of
    # overlapping closed surfaces, which snappyHexMesh handles directly
    imp = hub + [(3, can)] + blades
    rotor = occ.addCylinder(XB, 0, ROTOR[1], 0, 0, ROTOR[2] - ROTOR[1], ROTOR[0])
    occ.synchronize()
    return body, imp, [(3, rotor)], tmax


def export(tags, name, out, size):
    """Write the boundary of the given volumes as an STL with one solid named `name`."""
    gmsh.model.mesh.clear()
    m = gmsh.model
    for dim, tag in m.getEntities(3):
        pass
    surf = m.getBoundary(tags, oriented=False, combined=False)
    surf = list({abs(t[1]): t for t in surf}.items())
    surf = [(2, k) for k, _ in surf]
    pg = m.addPhysicalGroup(2, [s[1] for s in surf])
    m.setPhysicalName(2, pg, name)
    gmsh.option.setNumber("Mesh.MeshSizeMax", size)
    gmsh.option.setNumber("Mesh.MeshSizeMin", 1e-4)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 24)
    gmsh.option.setNumber("Mesh.SaveAll", 0)
    gmsh.model.mesh.generate(2)
    gmsh.write(f"{out}/constant/geometry/{name}.stl")
    m.removePhysicalGroups()


def _revolve_tris(seg, nt=360):
    th = np.linspace(0, 2 * np.pi, nt + 1)
    tris = []
    for i in range(len(seg) - 1):
        (x0, r0), (x1, r1) = seg[i], seg[i + 1]
        for j in range(nt):
            p = lambda x, r, t: np.array([x, r * np.cos(t), ZC + r * np.sin(t)])
            a, b = th[j], th[j + 1]
            tris += [(p(x0, r0, a), p(x1, r1, a), p(x1, r1, b)), (p(x0, r0, a), p(x1, r1, b), p(x0, r0, b))]
    return tris


def _disc_tris(c, n, R, nt=180, nr=8):
    """Flat disc (centre c, unit normal n along an axis) as triangles."""
    c = np.array(c, float); n = np.array(n, float)
    u = np.cross(n, [0, 0, 1] if abs(n[2]) < 0.9 else [1, 0, 0]); u /= np.linalg.norm(u); v = np.cross(n, u)
    th = np.linspace(0, 2 * np.pi, nt + 1); rr = np.linspace(0, R, nr + 1)
    P = lambda r, t: c + r * (np.cos(t) * u + np.sin(t) * v)
    tris = []
    for i in range(nr):
        for j in range(nt):
            a, b = th[j], th[j + 1]
            tris += [(P(rr[i], a), P(rr[i + 1], a), P(rr[i + 1], b)), (P(rr[i], a), P(rr[i + 1], b), P(rr[i], b))]
    return tris


def _write(path, name, tris):
    with open(path, "w") as f:
        f.write(f"solid {name}\n")
        for t in tris:
            nn = np.cross(t[1] - t[0], t[2] - t[0]); l = np.linalg.norm(nn); nn = nn / l if l > 0 else nn
            f.write(f" facet normal {nn[0]:.6e} {nn[1]:.6e} {nn[2]:.6e}\n  outer loop\n")
            for v in t:
                f.write(f"   vertex {v[0]:.7e} {v[1]:.7e} {v[2]:.7e}\n")
            f.write("  endloop\n endfacet\n")
        f.write(f"endsolid {name}\n")


def write_helpers(out):
    """Refinement helpers (not walls): slit ribbon, Coanda ribbon; measurement discs (faceZones)."""
    g = f"{out}/constant/geometry"
    xs = np.linspace(cs.X_S - 0.008, cs.X_S + 0.003, 6)
    _write(f"{g}/slitRibbon.stl", "slitRibbon", _revolve_tris(np.c_[xs, np.full(6, cs.R_S - cs.H / 2)], 360))
    xc = np.linspace(cs.X_S, cs.X_S + 0.040, 9)
    _write(f"{g}/coandaRibbon.stl", "coandaRibbon", _revolve_tris(np.c_[xc, cs.R_S + (xc - cs.X_S) * np.tan(cs.THETA)], 360))
    # primary flow: horizontal disc across the neck; loop output: disc in the loop exit plane
    _write(f"{g}/neckDisc.stl", "neckDisc", _disc_tris((XB, 0, 0.245), (0, 0, 1), R_NECK_I + 0.0015))
    r_exit = cs.R_S + (cs.C - cs.X_S) * np.tan(cs.THETA) - 0.0005
    _write(f"{g}/exitDisc.stl", "exitDisc", _disc_tris((cs.C + 0.0005, 0, ZC), (1, 0, 0), r_exit))


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "."
    os.makedirs(f"{out}/constant/geometry", exist_ok=True)
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("fan")
    body, imp, rotor, tmax = build()
    print("volumes: body", body, "impeller", imp)
    gmsh.write(f"{out}/fan_cad.brep")
    export(body, "fan", out, 0.004)
    export(imp, "impeller", out, 0.002)
    export(rotor, "rotor", out, 0.004)
    write_helpers(out)
    json.dump(dict(ZC=ZC, XB=XB, R_BASE=R_BASE, slit=cs.H, R_S=cs.R_S, X_S=cs.X_S, C=cs.C, R_OUT=cs.R_OUT_MAX,
                   rotor=ROTOR, n_blade=N_BLADE, height=0.552, slit_area=float(np.pi * 2 * cs.R_S * cs.H)),
              open(f"{out}/cad.json", "w"), indent=1)
    gmsh.finalize()
