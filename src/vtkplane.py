"""Minimal reader for OpenFOAM legacy ASCII VTK polydata (cut planes with cell data)."""
import numpy as np


def read(path):
    tok = open(path).read().split()
    i = tok.index("POINTS"); n = int(tok[i + 1]); i += 3
    pts = np.array(tok[i:i + 3 * n], float).reshape(n, 3); i += 3 * n
    i = tok.index("POLYGONS", i); npoly = int(tok[i + 1]); size = int(tok[i + 2]); i += 3
    raw = np.array(tok[i:i + size], int); i += size
    polys, k = [], 0
    while k < len(raw):
        m = raw[k]; polys.append(raw[k + 1:k + 1 + m]); k += m + 1
    fields = {}
    if "CELL_DATA" in tok[i:]:
        j = tok.index("CELL_DATA", i); nc = int(tok[j + 1]); j += 2
        if tok[j] == "FIELD":
            nf = int(tok[j + 2]); j += 3
            for _ in range(nf):
                name, nco, nt = tok[j], int(tok[j + 1]), int(tok[j + 2]); j += 4
                fields[name] = np.array(tok[j:j + nco * nt], float).reshape(nt, nco).squeeze(); j += nco * nt
    # triangulate polygons (fan) and keep the parent cell index
    tris, parent = [], []
    for c, pl in enumerate(polys):
        for t in range(1, len(pl) - 1):
            tris.append((pl[0], pl[t], pl[t + 1])); parent.append(c)
    tris = np.array(tris); parent = np.array(parent)
    a = pts[tris[:, 1]] - pts[tris[:, 0]]; b = pts[tris[:, 2]] - pts[tris[:, 0]]
    area_vec = 0.5 * np.cross(a, b)
    cent = pts[tris].mean(axis=1)
    return dict(points=pts, tris=tris, parent=parent, area_vec=area_vec, centre=cent,
                fields={k: v[parent] for k, v in fields.items()})
