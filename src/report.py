"""PDF report: bladeless fan, CFD of the complete machine (numbers read from the summary files)."""
import json
from reportlab.lib.pagesizes import A4
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle, KeepTogether
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.lib import colors
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase.pdfmetrics import registerFontFamily
from PIL import Image as PILImage

pdfmetrics.registerFont(TTFont("A", "vid/arial.ttf")); pdfmetrics.registerFont(TTFont("AB", "vid/arialbd.ttf"))
registerFontFamily("A", normal="A", bold="AB", italic="A", boldItalic="AB")
C = json.load(open("res_cal/summary.json"))
N = json.load(open("/mnt/user-data/uploads/projetos/bladeless-fan/results_9000rpm/summary.json"))
RPM = 24696
ACC = colors.HexColor("#0b3a5b")
H1 = ParagraphStyle("h1", fontName="AB", fontSize=13, leading=16, textColor=ACC, spaceBefore=10, spaceAfter=4)
BODY = ParagraphStyle("b", fontName="A", fontSize=9.8, leading=13.4, spaceAfter=5, alignment=4)
CAP = ParagraphStyle("cap", fontName="A", fontSize=8.6, leading=11, textColor=colors.HexColor("#4a5568"), spaceAfter=8)
TITLE = ParagraphStyle("t", fontName="AB", fontSize=19, leading=23, textColor=ACC)
SUB = ParagraphStyle("st", fontName="A", fontSize=11, leading=14.5, textColor=colors.HexColor("#4a5568"))
SMALL = ParagraphStyle("s", fontName="A", fontSize=9, leading=11.5)
W = A4[0] - 36 * mm


def fig(path, width=W):
    w, h = PILImage.open(path).size
    return Image(path, width=width, height=width * h / w)


def block(img, cap, width=W):
    return KeepTogether([fig(img, width), Paragraph(cap, CAP)])


def table(rows, widths):
    t = Table(rows, colWidths=widths)
    t.setStyle(TableStyle([("FONT", (0, 0), (-1, -1), "A", 9), ("FONT", (0, 0), (-1, 0), "AB", 9),
                           ("LINEBELOW", (0, 0), (-1, 0), 0.8, ACC), ("LINEBELOW", (0, -1), (-1, -1), 0.5, colors.grey),
                           ("ALIGN", (1, 0), (-1, -1), "CENTER"), ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                           ("TOPPADDING", (0, 0), (-1, -1), 2.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5)]))
    return t


s = [Paragraph("Bladeless Fan: CFD of the Complete Machine", TITLE),
     Paragraph("3D RANS simulation in OpenFOAM of a reconstructed 12 inch air multiplier, from the inlet grille "
               "through a rotating mixed-flow impeller to the 1 mm slit and the induced room flow", SUB),
     Spacer(1, 2), Paragraph("Enzo Alves Zanatta, Mechanical Engineer  |  December 2026", SMALL), Spacer(1, 8),
     fig("repo_still.png"),
     Paragraph("Figure 1. Tracer particles in the computed velocity field. The base is cut away to show the impeller.", CAP)]

s += [Paragraph("Summary", H1), Paragraph(
    f"A bladeless fan hides a small impeller in its base. The impeller pushes air into a hollow loop, the air leaves "
    f"through a narrow annular slit, follows the curved inner surface of the loop (Coanda effect) and drags the "
    f"surrounding air along. This study simulates the whole machine in one 3D model: 24 inlet windows, an 11 blade "
    f"mixed-flow impeller in a rotating reference frame, the neck, the hollow loop with its 1 mm slit, and a room "
    f"sized domain. The impeller speed was calibrated so that the primary flow matches the 38 L/s published for the "
    f"12 inch product. With {C['primary_Ls']:.0f} L/s through the impeller, {C['loop_exit_Ls']:.0f} L/s leave the "
    f"loop plane and {C['Q_x150']:.0f} L/s are moving 1.5 m downstream, about {C['Q_x150'] / C['primary_Ls']:.0f} times "
    f"the primary flow. The peak velocity 0.6 m downstream is {C['umax_x060']:.1f} m/s, against 3.2 m/s published. "
    f"The far field was still developing when the run was stopped, so the induced flow is a lower bound.", BODY)]

s += [Paragraph("1. Geometry", H1), Paragraph(
    "The geometry is an independent reconstruction from the published dimensions of the 12 inch model (overall "
    "height 552 mm, loop diameter 300 mm, base diameter 147 mm, 1 mm annular aperture); no manufacturer CAD was used. "
    "The loop section is a hollow aerofoil with 3 mm walls. Inside, a plenum distributes the air around the loop and "
    "feeds a 1 mm slit that exits tangentially onto the inner surface, which then diverges at 9 degrees. The base holds "
    "24 inlet windows, a partition plate with the impeller eye, a conical shroud and an 11 blade back-swept mixed-flow "
    "impeller (tip radius 53 mm) with its motor can. The CAD is built in Python with gmsh/OpenCASCADE.", BODY),
      block("cad_overview.png", "Figure 2. Reconstructed CAD: outside, section through the base and loop, impeller.")]

s += [Paragraph("2. Numerical model", H1), Paragraph(
    "The fluid domain is a 3.4 m x 2.0 m x 1.6 m room with a floor and open boundaries (total pressure, inflow and "
    "outflow allowed). The mesh is built with snappyHexMesh: 6.3 million cells, refined to 0.31 mm across the slit "
    "(about three cells in its height), 0.63 mm along the Coanda surface and around the blades, and progressively "
    "coarser in the jet and the room. The impeller zone uses the multiple reference frame (MRF) model. The steady "
    "incompressible RANS equations are solved with the k-omega SST model and wall functions, second order upwind "
    "for momentum. The impeller speed is ramped from rest. Flow rates are integrated on face zones across the neck "
    "and the loop exit plane, and on cut planes downstream.", BODY)]
rows = [["Item", "Setting"], ["Solver", "OpenFOAM 12, incompressibleFluid, steady SIMPLE"],
        ["Turbulence", "k-omega SST, wall functions"], ["Rotation", f"MRF zone, {RPM:,} rpm (calibrated)"],
        ["Mesh", "snappyHexMesh, 6.3 M cells, 0.31 mm at the slit"], ["Domain", "3.4 x 2.0 x 1.6 m, floor wall, open sides"],
        ["Run", "8 MPI processes, about 13 s per iteration"]]
s += [table(rows, [45 * mm, 110 * mm]), Spacer(1, 6)]

s += [Paragraph("3. Results", H1),
      block("res_cal/fig_base_flow.png", "Figure 3. Velocity in the base (vertical mid-plane): air enters through the eye, "
            "is accelerated between the blades and rises through the neck into the loop.", W * 0.42),
      block("res_cal/fig_slit_jet.png", "Figure 4. Jet leaving the 1 mm slit at the top of the loop and attaching to the inner surface."),
      block("res_cal/fig_midplane_speed.png", "Figure 5. Velocity magnitude on the vertical mid-plane. The jets from the loop "
            "merge into one plume about 0.5 m downstream; a recirculation sits on the axis just behind the loop."),
      Paragraph(
    "The slit jet leaves the loop at tens of metres per second and stays attached to the diverging inner surface. "
    "Each section of the loop drags in the stagnant air inside the bore and around it, so the flow through the loop "
    "plane is already several times the primary flow. The annular jet closes on itself about 0.5 m downstream, "
    "leaving a small recirculation on the axis behind the loop (Figure 6), and then behaves as a single round jet "
    "that keeps entraining room air. The upper jet is stronger than the lower one because the neck feeds the plenum "
    "from below and the air must travel round the loop.", BODY),
      block("res_cal/fig_centreline.png", "Figure 6. Axial velocity on the loop axis."),
      block("res_cal/fig_section_x100.png", "Figure 7. Axial velocity on a cross plane 1 m downstream.", W * 0.55)]

rows = [["Quantity", "9,000 rpm", f"{RPM:,} rpm", "Published (12 inch)"],
        ["Flow through the impeller [L/s]", f"{N['primary_Ls']:.1f}", f"{C['primary_Ls']:.1f}", "38"],
        ["Flow through the loop plane [L/s]", f"{N['loop_exit_Ls']:.0f}", f"{C['loop_exit_Ls']:.0f}", "-"],
        ["Flow moving at 0.6 m [L/s]", f"{N['Q_x060']:.0f}", f"{C['Q_x060']:.0f}", "-"],
        ["Flow moving at 1.0 m [L/s]", f"{N['Q_x100']:.0f}", f"{C['Q_x100']:.0f}", "-"],
        ["Flow moving at 1.5 m [L/s]", f"{N['Q_x150']:.0f}", f"{C['Q_x150']:.0f}", "370 (total, method not stated)"],
        ["Peak velocity at 0.6 m [m/s]", f"{N['umax_x060']:.1f}", f"{C['umax_x060']:.1f}", "3.2 (maximum)"],
        ["Peak velocity at 1.0 m [m/s]", f"{N['umax_x100']:.1f}", f"{C['umax_x100']:.1f}", "-"]]
s += [Paragraph("Table 1. Results at the two operating points. Downstream flow counts only positive axial velocity.", CAP),
      table(rows, [58 * mm, 26 * mm, 28 * mm, 50 * mm]), Spacer(1, 6)]

s += [Paragraph("4. Convergence and limitations", H1), Paragraph(
    f"The run was stopped after 1150 iterations to deliver the results on time, and the fields shown were written at "
    f"iteration 1000. The impeller flow had levelled off (40.3 L/s at iteration 1000, 41.6 L/s at 1150), but the "
    f"flow through the loop plane and the entrainment far downstream were still rising (Figure 8). The downstream "
    f"flow rates are therefore lower bounds. The 9,000 rpm point was stopped even earlier (iteration 750) and is "
    f"indicative only. No mesh independence study was run for this version. The impeller is my own design, so the "
    f"rotational speed needed to reach the published flow ({RPM:,} rpm, tip speed about 137 m/s) says nothing about "
    f"the real product; it gives a tip Mach number near 0.4, where incompressible flow is still a fair approximation. "
    f"The steady MRF model freezes the rotor position, and RANS does not resolve the unsteady shear layers of the jet. "
    f"The manufacturer does not state how its 370 L/s figure is measured.", BODY),
      block("res_cal/fig_convergence.png", "Figure 8. Flow rate history. Ramp to 9,000 rpm up to iteration 300, ramp to the "
            "calibrated speed between 750 and 950. Fields sampled at iteration 1000.")]

s += [Paragraph("5. Next steps", H1), Paragraph(
    "Continue the calibrated run to full convergence; run a coarser and a finer mesh for a grid convergence index on "
    "the induced flow; replace the frozen rotor with a sliding mesh for a transient start-up; and compare the slit "
    "jet with plane wall jet correlations.", BODY)]


def foot(c, d):
    c.setFont("A", 8); c.setFillColor(colors.grey)
    c.drawString(18 * mm, 10 * mm, "Bladeless fan, OpenFOAM study  |  E. A. Zanatta")
    c.drawRightString(A4[0] - 18 * mm, 10 * mm, str(d.page))


SimpleDocTemplate("Bladeless_Fan_CFD_Report.pdf", pagesize=A4, leftMargin=18 * mm, rightMargin=18 * mm,
                  topMargin=16 * mm, bottomMargin=16 * mm, title="Bladeless fan CFD", author="Enzo Alves Zanatta"
                  ).build(s, onFirstPage=foot, onLaterPages=foot)
print("report written")
