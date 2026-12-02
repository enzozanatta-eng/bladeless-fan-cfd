"""Write system/streamlinesDict with three seed families for the flow visualisation.

inlet      ring just outside the 24 base windows: air drawn in, through the impeller, up the neck, out of the slit
behind     disc behind the loop: ambient air pulled through the loop (entrainment / induction)
side       points beside the fan: air entrained into the jet from the sides
"""
import json, sys
import numpy as np

case = sys.argv[1]
cad = json.load(open(f"{case}/cad.json")); ZC, XB = cad["ZC"], cad["XB"]
rng = np.random.default_rng(1)


def fmt(P):
    return "(" + " ".join(f"({x:.5f} {y:.5f} {z:.5f})" for x, y, z in P) + ")"


th = np.radians(np.arange(24) * 15 + 7.5)
inlet = [(XB + 0.082 * np.cos(t), 0.082 * np.sin(t), z) for t in th for z in (0.035, 0.060, 0.085)]
behind = []
for r in (0.03, 0.07, 0.10, 0.13, 0.17, 0.21):
    n = max(6, int(2 * np.pi * r / 0.03))
    for t in np.linspace(0, 2 * np.pi, n, endpoint=False):
        behind.append((-0.15, r * np.cos(t), ZC + r * np.sin(t)))
neck = [(XB + r * np.cos(t), r * np.sin(t), 0.245) for r in (0.006, 0.012, 0.018) for t in np.linspace(0, 2 * np.pi, 10, endpoint=False)]
side = [(x, s * y, z) for x in (0.10, 0.30) for s in (-1, 1) for y in (0.30, 0.45) for z in (0.25, 0.40, 0.55)]

block = ""
for name, P, direction in [("inlet", inlet, "forward"), ("behind", behind, "forward"), ("side", side, "forward"),
                           ("neckF", neck, "forward"), ("neckB", neck, "backward")]:
    block += f"""
stream_{name}
{{
    type            streamlines;
    libs            ("libfieldFunctionObjects.so");
    executeControl  writeTime;
    writeControl    writeTime;
    setFormat       vtk;
    lifeTime        40000;
    nSubCycle       4;
    cloudName       tracks_{name};
    direction       {direction};
    fields          (U p);
    seedSampleSet
    {{
        type    points;
        points  {fmt(P)};
        ordered yes;
    }}
}}
"""
open(f"{case}/system/streamlinesDict", "w").write("FoamFile { format ascii; class dictionary; object streamlinesDict; }\n" + block)
print("seeds", len(inlet), len(behind), len(side), len(neck))
