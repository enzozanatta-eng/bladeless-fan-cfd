"""2D cross-section of the hollow loop (x along the axis, r radial), reconstructed Air Multiplier style.

Solid section = outer aerofoil - internal plenum - slit channel. The slit (1 mm) leaves the plenum and exits
tangentially onto the inner Coanda surface, facing +x.
"""
import numpy as np
from shapely.geometry import Polygon, LineString
from shapely.ops import unary_union

H = 1.0e-3          # slit gap (m), as stated for the product: 1 mm annular aperture
R_S = 0.1255        # radius of the Coanda surface at the slit exit (m)
X_S = 0.020         # slit exit position from the loop nose (m)
C = 0.090           # axial depth of the loop (m)
THETA = np.radians(9.0)   # divergence of the inner surface downstream of the slit
T_LIP = 2.0e-3      # lip thickness below the slit
WALL = 3.0e-3       # plastic wall thickness around the plenum
R_OUT_MAX = 0.150   # outer radius: 300 mm loop


def inner_line(x):
    """Bore surface: lip underside (tapering to a 0.5 mm tip), step at X_S, then Coanda/diffuser surface."""
    lip = R_S - H - T_LIP + (T_LIP - 0.5e-3) * np.clip((x - (X_S - 0.010)) / 0.010, 0, 1)
    return np.where(x < X_S, lip, R_S + (x - X_S) * np.tan(THETA))


def outer_polygon(tmax):
    xo = C * (1 - np.cos(np.linspace(0, np.pi / 2, 160)))
    k = xo / C
    t = 5 * tmax * (0.2969 * np.sqrt(k) - 0.1260 * k - 0.3516 * k ** 2 + 0.2843 * k ** 3 - 0.1015 * k ** 4) * 2
    base = (R_S - H - T_LIP) + np.tan(THETA) * np.clip(xo - X_S, 0, None) + (H + T_LIP) * np.clip(xo / X_S, 0, 1) ** 2
    ro = base + t + 0.0015 * k
    xi = np.linspace(0, C, 400)
    ri = inner_line(xi)
    # inner side from nose to TE (with the step at X_S), then outer side back
    xi = np.insert(xi, np.searchsorted(xi, X_S), [X_S, X_S])
    ri = inner_line(xi); j = np.searchsorted(xi, X_S); ri[j] = R_S - H - 0.5e-3; ri[j + 1] = R_S
    pts = list(zip(xi, ri)) + list(zip(xo[::-1], ro[::-1]))
    return Polygon(pts).buffer(0)


def section():
    # pick the thickness so that the outer radius is 150 mm
    lo, hi = 0.005, 0.03
    for _ in range(40):
        tm = 0.5 * (lo + hi)
        if outer_polygon(tm).bounds[3] > R_OUT_MAX: hi = tm
        else: lo = tm
    outer = outer_polygon(tm)
    core = outer.buffer(-WALL, join_style=1).intersection(Polygon([(0, 0), (C - 0.012, 0), (C - 0.012, 1), (0, 1)]))
    # floor of the internal passage: lip top upstream of the Coanda wall, Coanda wall top downstream
    xs = np.linspace(0, C, 300)
    xb = X_S - 0.006
    floor = np.where(xs < xb, R_S - H, R_S + WALL + np.clip(xs - X_S, 0, None) * np.tan(THETA))
    above = Polygon(list(zip(xs, floor)) + [(C, 1.0), (0, 1.0)]).buffer(0)
    plenum = core.intersection(above)
    channel = Polygon([(xb, R_S - H), (X_S + 2e-4, R_S - H), (X_S + 2e-4, R_S), (xb, R_S), (xb, R_S + WALL)]).buffer(0)
    channel = unary_union([channel, Polygon([(xb - 0.004, R_S - H), (xb, R_S - H), (xb, R_S + WALL + 0.002), (xb - 0.004, R_S + WALL + 0.002)])])
    plenum = unary_union([plenum, channel]).buffer(0)
    solid = outer.difference(plenum).buffer(0)
    return outer, plenum, solid, tm


if __name__ == "__main__":
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    outer, plenum, solid, tm = section()
    print("t_max %.4f  outer r max %.4f  solid parts %s" % (tm, outer.bounds[3], solid.geom_type))
    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    for a in ax:
        geoms = solid.geoms if solid.geom_type == "MultiPolygon" else [solid]
        for g in geoms:
            a.fill(*np.array(g.exterior.coords).T * 1e3, color="#c8cdd8", ec="k", lw=0.6)
            for h in g.interiors: a.fill(*np.array(h.coords).T * 1e3, color="white", ec="k", lw=0.6)
        a.set_aspect("equal")
    ax[1].set_xlim(0, 35); ax[1].set_ylim(118, 140)
    fig.savefig("section_check.png", dpi=110)
