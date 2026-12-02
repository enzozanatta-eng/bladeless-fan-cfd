# Bladeless Fan: CFD of the Complete Machine

3D CFD of a reconstructed 12 inch air multiplier in OpenFOAM: inlet grille, rotating 11 blade mixed-flow impeller, hollow loop with a 1 mm slit, and the room air it drags along. One model, 6.3 million cells, run on a desktop with 8 cores.

![Bladeless fan CFD](bladeless_fan.gif)

*Tracer particles in the computed velocity field. Full 1080p video: [`bladeless_fan_cfd.mp4`](bladeless_fan_cfd.mp4). Report: [`Bladeless_Fan_CFD_Report.pdf`](Bladeless_Fan_CFD_Report.pdf).*

## How it works

The blades are hidden in the base. The impeller pushes air up into the hollow loop. The air leaves through a 1 mm annular slit, follows the curved inner surface (Coanda effect) and drags the stagnant room air along with it, so far more air moves downstream than passes through the motor.

## Results

| Quantity | 9,000 rpm | 24,696 rpm (calibrated) | Published (12 inch) |
|---|---|---|---|
| Flow through the impeller | 13.8 L/s | **40.3 L/s** | 38 L/s |
| Flow through the loop plane | 69 L/s | **130 L/s** | |
| Flow moving at 1.5 m | 259 L/s | **282 L/s** | 370 L/s |
| Peak velocity at 0.6 m | 3.7 m/s | **3.0 m/s** | 3.2 m/s |

* About **7x** more air moves 1.5 m downstream than passes through the impeller.
* The jets from the loop merge about 0.5 m downstream, leaving a small recirculation on the axis just behind the loop.
* Peak velocity is within 10 % of the published figure.

![Mid-plane velocity](res_cal/fig_midplane_speed.png)

![Slit jet](res_cal/fig_slit_jet.png)

## Model

![CAD](cad_overview.png)

| Item | Setting |
|---|---|
| Geometry | Independent reconstruction from published dimensions: 552 mm tall, 300 mm loop, 147 mm base, 1 mm slit, 24 inlet windows, 11 blade mixed-flow impeller (tip radius 53 mm). No manufacturer CAD. |
| CAD | Python, gmsh / OpenCASCADE (`cad_section.py`, `cad3d.py`) |
| Mesh | snappyHexMesh, 6.3 M cells, 0.31 mm across the slit |
| Solver | OpenFOAM 12, steady incompressible RANS, k-omega SST, MRF impeller zone |
| Domain | 3.4 x 2.0 x 1.6 m room, floor wall, open boundaries |

## Honest limitations

* **Partial convergence.** Stopped at iteration 1150 (fields at 1000). The impeller flow had levelled off, but the induced flow downstream was still rising, so the downstream numbers are lower bounds. See the convergence plot below.
* **No mesh study yet.**
* **Impeller is my design.** The calibrated speed (24,696 rpm) is what my impeller needs to deliver 38 L/s; it says nothing about the real product.
* Steady MRF freezes the rotor; RANS does not resolve the unsteady jet shear layers.

![Convergence](res_cal/fig_convergence.png)

## Reproduce (OpenFOAM 12, WSL or Linux)

```bash
python3 src/cad3d.py case                # CAD -> STL (gmsh >= 4.13 with OpenCASCADE)
./src/Allmesh case 0.04 9000             # snappyHexMesh, region cleanup, decomposition (8 cores)
./src/Allrun case 1500                   # steady MRF, 1st then 2nd order
foamPostProcess -parallel -dict system/samplePlanes -latestTime
python3 src/post_fan.py case <time> results
python3 src/make_streamlines.py case && foamPostProcess -parallel -dict system/streamlinesDict -latestTime
python3 src/render_video.py <tracks> frames && python3 src/compose.py frames out summary.json <rpm>
```

---
Enzo Alves Zanatta, Mechanical Engineer, CFD and simulation. [LinkedIn](https://www.linkedin.com/in/enzozanatta)
