"""Overlay Arial text, colour bar and result box on the raw 3D frames, then encode the MP4.

usage: python3 compose.py RAWDIR OUTDIR summary.json RPM
"""
import glob, json, os, subprocess, sys
import numpy as np
from PIL import Image, ImageDraw, ImageFont
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

RAW, OUT, SUMJ, RPM = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
os.makedirs(OUT, exist_ok=True)
F = "vid/arial.ttf"; FB = "vid/arialbd.ttf"
font_manager.fontManager.addfont(F)
plt.rcParams["font.family"] = "Arial"
S = json.load(open(SUMJ))
VMAX = 6.0

# colour bar rendered once with matplotlib
fig = plt.figure(figsize=(1.3, 5.2), dpi=100)
ax = fig.add_axes([0.25, 0.05, 0.22, 0.86])
cb = matplotlib.colorbar.ColorbarBase(ax, cmap=plt.get_cmap("viridis"), norm=matplotlib.colors.Normalize(0, VMAX),
                                      extend="max")
cb.set_label("Velocity [m/s]", fontsize=13); cb.ax.tick_params(labelsize=12)
fig.savefig("/tmp/cbar.png", transparent=False, facecolor="white"); plt.close(fig)
CB = Image.open("/tmp/cbar.png").convert("RGB")

ft = ImageFont.truetype(FB, 34); fs = ImageFont.truetype(F, 22); fb = ImageFont.truetype(F, 22); fbb = ImageFont.truetype(FB, 22)
lines = [("Impeller speed", f"{RPM:,.0f} rpm"),
         ("Air through the impeller", f"{S['primary_Ls']:.0f} L/s"),
         ("Air leaving the loop", f"{S['loop_exit_Ls']:.0f} L/s"),
         ("Air moving at 1.5 m", f"{S['Q_x150']:.0f} L/s"),
         ("Amplification at 1.5 m", f"{S['Q_x150'] / S['primary_Ls']:.1f} x")]

frames = sorted(glob.glob(f"{RAW}/f*.png"))
for i, f in enumerate(frames):
    im = Image.open(f).convert("RGB"); d = ImageDraw.Draw(im)
    d.text((40, 30), "Bladeless fan: CFD of the complete machine", font=ft, fill="black")
    d.text((40, 78), "OpenFOAM, 3D RANS (k-omega SST), rotating 11-blade mixed-flow impeller (MRF), 6.3 million cells",
           font=fs, fill="#333333")
    d.text((40, 108), "Tracer particles follow the computed velocity field. Base cut away; impeller rotation slowed down for viewing.",
           font=fs, fill="#555555")
    im.paste(CB, (im.width - CB.width - 30, 260))
    d.text((40, im.height - 34), "Reconstructed 12-inch air multiplier geometry. Impeller speed calibrated to the published primary flow. Far field not fully converged.",
           font=ImageFont.truetype(F, 17), fill="#666666")
    x0, y0 = 40, im.height - 70 - 34 * len(lines) - 20
    d.rectangle([x0 - 15, y0 - 15, x0 + 470, y0 + 34 * len(lines) + 5], outline="#999999", width=1, fill="white")
    for k, (a, b) in enumerate(lines):
        d.text((x0, y0 + 34 * k), a, font=fb, fill="#222222")
        d.text((x0 + 330, y0 + 34 * k), b, font=fbb, fill="black")
    im.save(f"{OUT}/c{i:05d}.png")
subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", "30", "-i", f"{OUT}/c%05d.png",
                "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18", "-preset", "veryfast", "-movflags", "+faststart",
                f"{OUT}/bladeless_fan_cfd.mp4"], check=True)
print("video written")
