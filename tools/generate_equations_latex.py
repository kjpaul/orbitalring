"""
Writes the LaTeX source of the worked equations of Chapters 1 to 4 and 8 with every number taken from
ring_altitude.py (and power_config.py for Chapter 8), and renders them to SVG when latex and dvisvgm are installed.
Book: Orbital Ring Engineering, Volume I: Equations 1.3 to 1.8, 2.9, 3.5, 3.9 to 3.15, 4.4, 5.2, 6.1, 6.2, 7.1, 7.3, 8.1, 8.2, 9.1 to 9.3 (the equation images, named as the book's image files are).
Run: python tools/generate_equations_latex.py   (writes <output folder>/equations/<name>.tex, and .svg when LaTeX is present)
Environment: ORBITAL_RING_ALT_KM, ORBITAL_RING_CABLE, ORBITAL_RING_HW_KGM (the ring, through ring_altitude.py); ORBITAL_RING_OUT (output folder, default runs)
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))   # the repository root, for the imports below
import subprocess, os, shutil
PRE = r"""\documentclass[12pt]{article}
\usepackage{amsmath}
\usepackage[active,tightpage]{preview}
\setlength{\PreviewBorder}{0pt}
\begin{document}
\begin{preview}
\parbox{305.54pt}{\fontsize{14.4pt}{16.5pt}\selectfont\setlength{\jot}{1.5pt}\setlength{\abovedisplayskip}{4pt}\setlength{\belowdisplayskip}{0pt}%
\begin{align*}
%s
\end{align*}}
\end{preview}
\end{document}
"""
# Numbers come from ring_altitude.py, never typed by hand.  The design point is the one set there (700 km, retrograde cable);
# ORBITAL_RING_ALT_KM=2000 reproduces the 2,000 km set of the first edition.
import sys, math
import ring_altitude as R

def c(x, nd=0):
    """Number with LaTeX thousands separators."""
    return f"{x:,.{nd}f}".replace(",", "{,}")

def sci(x, nd=2):
    m, e = f"{x:.{nd}e}".split("e"); return rf"{m} \times 10^{{{int(e)}}}"

ALT = f"{R.ALTITUDE_KM:.0f}"
V_MOM_SYM = "mom" if R.QUADRATIC == "rising" else "orbit"    # the speed in the momentum constraint (ring_altitude.V_MOM)
a_cent = R.V_CABLE**2 / R.R_ORBIT
a_net = a_cent - R.G_LOCAL
a_rel = a_net + R.G_LOCAL
t_gap = math.sqrt(2 * 0.1 / a_rel)
I_sec = R.CABLE_SIDE**4 / 12
E_CNT = 500e9
L_char = math.sqrt(E_CNT * I_sec / R.CABLE_TENSION)
# Chapter 3, Equations 3.12 and 3.13 (2026-12-12): the effective tension and the turn at a 5,000 t spacecraft, and the tension for the shape
T_EFF = R.M_CABLE_M * R.V_REL**2 - R.CABLE_TENSION
F_CRAFT = 5.0e6 * R.G_NET
T_SHAPE = R.CABLE_TENSION + R.M_RING_M * (R.V_ORBIT**2 - R.V_MOM**2)
M_ring = R.M_RING_M * R.L_RING
v_lat = R.V_GROUND_SYNC * math.sin(math.radians(30))
KE_lat = 0.5 * M_ring * v_lat**2 * 0.5
r_apo = R.R_ORBIT / (2 * R.GM / (R.R_ORBIT * R.V_CABLE**2) - 1)
r_drag = R.R_EARTH_EQ + 500e3
v_apo_500 = math.sqrt(R.GM * (2 / R.R_ORBIT - 2 / (R.R_ORBIT + r_drag)))  # apogee speed of an ellipse from the ring down to 500 km
# Held for Volume III (was Equation 4.16): full-section fragment, circular orbit at 250 km.  The ballistic coefficient is the CNT density times the cable
# side over the drag coefficient 2.2 (debris_orbits.ballistic_coefficient); the worked line prints it rounded to the hundred.
B_416 = R.RHO_CNT * R.CABLE_SIDE / 2.2
B_416_PRINTED = round(B_416, -2)
TAU_416 = B_416_PRINTED * 45500 / (7.2e-11 * 6.63e6 * 7755)
# Chapter 8: ring-mounted panels (at the ring's altitude, array offset 0), from power_config.py and power_physics.py
import power_config as PC, power_physics as PP
import lim_config as LC        # the LIM's pole pitch, for Equation 6.2
# Chapter 7, Equations 7.1 and 7.3
MU0 = 4e-7 * math.pi
EDL_RATIO = math.sqrt(4 * math.pi / (MU0 * 3.5e7 * 25.0 * R.V_REL))       # 0.0011366
W_CASING = R.M_LOAD_M * R.G_NET                                            # N per meter, the casing's weight: 95,021
W_CASING_PRINTED = round(W_CASING, -3)                                     # 95,000
B_PLATE = math.sqrt(2 * MU0 * W_CASING_PRINTED / 2.4)                      # 0.315 T
# The drag of the electrodynamic comparison (Chapter 7's text): on each meter, the power on each meter, and around the ring
EDL_DRAG_N_M = EDL_RATIO * W_CASING
EDL_POWER_MW_M = EDL_DRAG_N_M * R.V_REL / 1e6
EDL_POWER_GW = EDL_DRAG_N_M * R.V_REL * R.L_RING / 1e9
PC.R_ORBIT = PC.R_EARTH + R.ALTITUDE_KM * 1e3
PC.ALBEDO_PEAK = PC.EARTH_ALBEDO * PC.SOLAR_CONSTANT * (PC.R_EARTH / PC.R_ORBIT) ** 2
P_AVG_M2 = PP.compute_ring_power_profile(1.0)['p_avg_per_m2']   # W/m^2, 24 hour average
N_SITES = round(R.L_RING / 500.0)
P_SITE_DESIGN = 12e6           # W per LIM site, the design since 2026-11-07 (two LIMs per site at 12 MW; was 8e6)
P_DEPLOY = N_SITES * P_SITE_DESIGN
P_SITE_400 = P_AVG_M2 * 400.0 * 500.0
P_EXPANDED = N_SITES * P_SITE_400
VALUES = dict(P_AVG_M2=P_AVG_M2, N_SITES=N_SITES, P_DEPLOY_GW=P_DEPLOY/1e9, P_SITE_400_MW=P_SITE_400/1e6, P_EXPANDED_TW=P_EXPANDED/1e12, a_cent=a_cent, a_net=a_net, a_rel=a_rel, t_gap=t_gap, v_radial=a_rel*t_gap, I_sec=I_sec, L_char=L_char,
              M_ring=M_ring, v_lat=v_lat, KE_lat=KE_lat, r_apo_km=r_apo/1e3, h_apo_km=(r_apo-R.R_EARTH_EQ)/1e3,
              EDL_RATIO=EDL_RATIO, W_CASING=W_CASING, EDL_DRAG_N_M=EDL_DRAG_N_M, EDL_POWER_MW_M=EDL_POWER_MW_M, EDL_POWER_GW=EDL_POWER_GW, B_PLATE=B_PLATE)

EQS = {
 # (the entry eq03_05b_vmom_<alt>, the momentum velocity by itself, was removed on 2026-12-12: the book no longer uses it,
 # and Equation 3.9 below now carries the momentum velocity)
 f"eq01_02_vorbit_{ALT}": rf"""v_{{\mathrm{{orbit}}}} &= \sqrt{{\frac{{GM}}{{r_{{\mathrm{{orbit}}}}}}}}\\
&= \sqrt{{\frac{{3.986 \times 10^{{14}}}}{{{c(R.R_ORBIT)}}}}}\\
&= {c(R.V_ORBIT,1)}\ \mathrm{{m/s}}""",
 f"eq01_03_g_{ALT}": rf"""g(r_{{\mathrm{{orbit}}}}) &= \frac{{GM}}{{r_{{\mathrm{{orbit}}}}^{{2}}}} = \frac{{\mu}}{{r_{{\mathrm{{orbit}}}}^{{2}}}}\\
&= \frac{{3.986 \times 10^{{14}}}}{{({c(R.R_ORBIT)})^{{2}}}}\\
&= {R.G_LOCAL:.3f}\ \mathrm{{m/s}}^{{2}}""",
 f"eq01_04_vgeo_{ALT}": rf"""v_{{\mathrm{{geo}}}} &= \omega_{{\mathrm{{sidereal}}}} \times r_{{\mathrm{{orbit}}}}\\
&= 7.2921 \times 10^{{-5}} \times {c(R.R_ORBIT)}\\
&= {c(R.V_GROUND_SYNC,1)}\ \mathrm{{m/s}}""",
 f"eq01_05_gnet_{ALT}": rf"""g_{{\mathrm{{net}}}} &= g(r_{{\mathrm{{orbit}}}}) - \omega_{{\mathrm{{sidereal}}}}^{{2}} \cdot r_{{\mathrm{{orbit}}}}\\
&= {R.G_LOCAL:.3f} - {R.V_GROUND_SYNC**2/R.R_ORBIT:.3f}\\
&= {R.G_NET:.3f}\ \mathrm{{m/s}}^{{2}}""",
 f"eq08_circumference_{ALT}": rf"""C &= 2\pi r_{{\mathrm{{orbit}}}}\\
&= 2\pi \times {c(R.R_ORBIT)}\\
&= {c(R.L_RING/1e3)}\ \mathrm{{km}}""",
 "vol3hold_eq04_03_a_centrifugal": rf"""a_{{\mathrm{{centrifugal}}}} &= \frac{{v_{{\mathrm{{cable}}}}^{{2}}}}{{r_{{\mathrm{{orbit}}}}}}\\
&= \frac{{({c(R.V_CABLE)})^{{2}}}}{{{c(R.R_ORBIT)}}}\\
&= {a_cent:.3f}\ \mathrm{{m/s}}^{{2}}""",
 "vol3hold_eq04_04_a_net_outward": rf"""a_{{\mathrm{{net}}}} &= a_{{\mathrm{{centrifugal}}}} - g(r_{{\mathrm{{orbit}}}})\\
&= {a_cent:.3f} - {R.G_LOCAL:.3f}\\
&= {round(a_cent,3) - round(R.G_LOCAL,3):.3f}\ \mathrm{{m/s}}^{{2}}""",
 "vol3hold_eq04_05_t_gap": rf"""t &= \sqrt{{\frac{{2d}}{{a_{{\mathrm{{rel}}}}}}}}\\
&= \sqrt{{\frac{{2 \times 0.1}}{{{a_rel:.3f}}}}}\\
&\approx {t_gap:.3f}\ \mathrm{{s}}""",
 # Equation 3.5 (2026-12-17): the hoop tension as the net outward force on each meter of cable times the radius; symbols only, no
 # number in it.  The two terms in the brackets are f_rotor and f_load of Equations 3.2 and 3.1.
 "eq03_05_tension_radial": r"""T &= \left[ m_{\mathrm{rotor}} \left(\frac{v_{\mathrm{cable}}^{2}}{r_{\mathrm{orbit}}} - g\right) - m_{\mathrm{load}} \cdot g_{\mathrm{net}} \right] \cdot r_{\mathrm{orbit}}\\
&= \left(f_{\mathrm{rotor}} - f_{\mathrm{load}}\right) \cdot r_{\mathrm{orbit}}""",
 # Equation 3.9 (2026-12-12): the momentum velocity of the rising quadratic (the build orbit's angular momentum per unit mass at
 # the design radius) and the velocity change of the casing; it replaces eq03_07_dv_retro_eq and takes in the old eq03_05b_vmom
 "eq03_09_vmom_dv_retro_eq": rf"""v_{{\mathrm{{mom}}}} &= v_{{\mathrm{{build}}}} \times \frac{{r_{{\mathrm{{build}}}}}}{{r_{{\mathrm{{orbit}}}}}} = \frac{{\sqrt{{GM \cdot r_{{\mathrm{{build}}}}}}}}{{r_{{\mathrm{{orbit}}}}}}\\[3pt]
&= \frac{{\sqrt{{3.986 \times 10^{{14}} \times {c(R.R_BUILD)}}}}}{{{c(R.R_ORBIT)}}}\\[3pt]
&= {c(R.V_MOM,1)}\ \mathrm{{m/s}}\\[8pt]
\Delta v_{{\mathrm{{mom,retro}}}} &= v_{{\mathrm{{mom}}}} + v_{{\mathrm{{geo}}}}\\
&= {c(R.V_MOM,1)} + {c(R.V_GROUND_SYNC,1)}\\
&= {c(R.DELTA_V_LOAD,1)}\ \mathrm{{m/s}}""",
 "eq03_10_vcable_retro_eq": rf"""v_{{\mathrm{{cable,retro}}}} &= {c(R.V_MOM,1)} + \frac{{12{{,}}000 \times {c(R.DELTA_V_LOAD,1)}}}{{{c(R.M_CABLE_M)}}}\\
&= {c(R.V_CABLE,1)}\ \mathrm{{m/s}}""",
 "eq03_11_tension_retro_eq": rf"""T &= \sigma_{{\mathrm{{cable}}}} \times A\\
&= 12.5 \times 10^{{9}} \times {R.CABLE_AREA:.2f}\\
&= {R.CABLE_TENSION/1e9:.1f}\ \mathrm{{GN}}""",
 # Equation 3.12: the turn of the cable's path at a load (round 32, D2); the load is the 5,000 t spacecraft on the casing
 "eq03_12_turn": rf"""T_{{\mathrm{{eff}}}} &= m_{{\mathrm{{rotor}}}} \cdot v_{{\mathrm{{rel}}}}^{{2}} - T\\
&= {c(R.M_CABLE_M)} \times {c(R.V_REL)}^{{2}} - {R.CABLE_TENSION/1e9:.0f} \times 10^{{9}}\\
&= {c(T_EFF/1e9)}\ \mathrm{{GN}}\\[8pt]
\theta_{{\mathrm{{turn}}}} &= \frac{{F}}{{T_{{\mathrm{{eff}}}}}} = \frac{{{F_CRAFT/1e6:.1f} \times 10^{{6}}}}{{{c(T_EFF/1e9)} \times 10^{{9}}}}\\[3pt]
&= {sci(F_CRAFT/T_EFF, 1)}\ \mathrm{{rad}}""",
 # Equation 3.13: the tension at which a bulge in cable and casing neither grows nor dies (round 32, D3)
 "eq03_13_T_shape": rf"""T_{{\mathrm{{shape}}}} &= T + m_{{\mathrm{{ring}}}} \left(v_{{\mathrm{{orbit}}}}^{{2}} - v_{{\mathrm{{mom}}}}^{{2}}\right)\\
&= {R.CABLE_TENSION/1e9:.1f} \times 10^{{9}} + {c(R.M_RING_M)}\\
&\qquad \times \left({c(R.V_ORBIT,1)}^{{2}} - {c(R.V_MOM,1)}^{{2}}\right)\\
&= {T_SHAPE/1e9:.0f}\ \mathrm{{GN}}""",
 "eq03_14_second_moment": rf"""I &= \frac{{a^4}}{{12}}\\
&= \frac{{({R.CABLE_SIDE:.2f})^4}}{{12}}\\
&= {I_sec:.0f}\ \mathrm{{m}}^4""",
 "eq03_15_Lchar": rf"""L_{{\mathrm{{char}}}} &= \sqrt{{\frac{{EI}}{{T}}}}\\
&= \sqrt{{\frac{{500 \times 10^{{9}} \times {I_sec:.0f}}}{{{R.CABLE_TENSION/1e9:.1f} \times 10^{{9}}}}}}\\
&= {L_char:.1f}\ \mathrm{{m}}""",
 "eq02_09_lateral_KE": rf"""KE_{{\mathrm{{lat}}}} &= \frac{{1}}{{2}}\, M_{{\mathrm{{ring}}}}\, v_{{\mathrm{{drift,max}}}}^{{2}}\, \langle \cos^{{2}}(u) \rangle\\
&\approx \frac{{1}}{{2}} \times {sci(M_ring)} \times {v_lat:.1f}^{{2}} \times 0.5\\
&\approx {sci(KE_lat, 1)}\ \mathrm{{J}}""",
 f"vol3hold_eq04_18_dv_crit_{ALT}": rf"""\Delta v_{{\mathrm{{crit}}}}({c(R.ALTITUDE_KM)}\ \mathrm{{km}}) &= {c(R.V_ORBIT,1)} - {c(v_apo_500,1)}\\
&= {R.V_ORBIT - v_apo_500:.1f}\ \mathrm{{m/s}}""",
 "eq04_04_apogee": r"""r_{\mathrm{apogee}} &= \frac{r_{\mathrm{perigee}}}{\dfrac{2GM}{r_{\mathrm{perigee}}\, v_{\mathrm{cable}}^{2}} - 1}""",
 f"vol3hold_eq04_11_apogee_{ALT}": rf"""r_{{\mathrm{{apogee}}}} &= \frac{{{c(R.R_ORBIT)}}}{{\dfrac{{2 \times 3.986 \times 10^{{14}}}}{{{c(R.R_ORBIT)} \times ({c(R.V_CABLE)})^{{2}}}} - 1}}\\
&= {c(r_apo/1e3)}\ \mathrm{{km}}\quad ({c((r_apo-R.R_EARTH_EQ)/1e3)}\ \mathrm{{km\ altitude}})""",
 "vol3hold_eq04_16_lifetime": rf"""\tau &\approx \frac{{B\,H}}{{\rho_{{\mathrm{{atm}}}}\, r\, v}}\\
&= \frac{{{c(B_416_PRINTED)} \times 45{{,}}500}}{{7.2 \times 10^{{-11}} \times 6.63 \times 10^{{6}} \times 7{{,}}755}}\\
&\approx {sci(TAU_416,1)}\ \mathrm{{s}} \approx {TAU_416/3.156e7:.1f}\ \mathrm{{years}}""",
 # Equation 5.2: the kinetic energy of a proton at the vertical cutoff rigidity.  The 11.6 GV is the chapter's cutoff from overhead
 # (Equation 5.1; radiation/spe_700.py prints the same 11.6 GV and 10.7 GeV) and 0.938 GeV is the proton's rest energy; both typed.
 "eq05_02_proton_cutoff_energy": r"""E_{k} &= \sqrt{R_{c}^{2} + E_{0}^{2}} - E_{0}\\
&= \sqrt{11.6^{2} + 0.938^{2}} - 0.938\\
&= 10.7\ \mathrm{GeV}""",
 # Equation 6.1 (Section 6.7): the field at the center of a thin flat coil.  The numbers are an illustration typed in the book
 # (500 turns, 500 A, 0.025 m), not design values; nothing in the model stands behind them.
 "eq06_01_coil_center_field": r"""B &= \frac{\mu_{0}\, N\, I}{2\, R}\\[3pt]
&= \frac{4\pi \times 10^{-7} \times 500 \times 500}{2 \times 0.025}\\[3pt]
&= 6.3\ \mathrm{T}""",
 # Equation 6.2: the LIM's supply frequency, the wave speed (the cable past the casing, ring_altitude.V_REL) over twice the pole pitch
 # (lim_config.TAU_P)
 "eq06_02_lim_frequency": rf"""f &= \frac{{v_{{\mathrm{{wave}}}}}}{{2\, \tau_{{p}}}}\\[3pt]
&= \frac{{{c(R.V_REL)}\ \mathrm{{m/s}}}}{{2 \times {LC.TAU_P:.0f}\ \mathrm{{m}}}}\\[3pt]
&= {R.V_REL / (2 * LC.TAU_P):.0f}\ \mathrm{{Hz}}""",
 # Equation 7.1: the drag over the lift of the electrodynamic comparison at the cable's speed past the casing (ring_altitude.V_REL).
 # The conductivity 3.5e7 S/m and the wavelength 25 m are the chapter's, typed here.
 f"eq07_01_edl_drag_lift_{ALT}": rf"""\frac{{F_{{\mathrm{{drag}}}}}}{{F_{{\mathrm{{lift}}}}}} &= \sqrt{{\frac{{4\pi}}{{\mu_{{0}}\, \sigma\, \lambda\, v_{{\mathrm{{rel}}}}}}}}\\
&= \sqrt{{\frac{{4\pi}}{{4\pi \times 10^{{-7}} \times 3.5 \times 10^{{7}} \times 25 \times {c(R.V_REL)}}}}}\\
&= {EDL_RATIO:.4f}""",
 # Equation 7.3: the field that carries the casing's weight on each meter of track (ring_altitude: M_LOAD_M x G_NET, printed to the
 # thousand) over a pole face 2.4 m wide (the chapter's width, typed here)
 "eq07_03_plate_field": rf"""B &= \sqrt{{\frac{{2 \mu_{{0}} f}}{{w}}}}\\
&= \sqrt{{\frac{{2 \times 4\pi \times 10^{{-7}} \times {c(W_CASING_PRINTED)}}}{{2.4}}}}\\
&= {B_PLATE:.2f}\ \mathrm{{T}}""",
 "eq09_01_slip_frequency": r"""f_{\mathrm{slip}} &= \frac{v_{\mathrm{wave}} - v_{\mathrm{plate}}}{2\, \tau_{p}}""",
 "eq09_02_lsm_thrust": r"""F &= \frac{B_{\mathrm{stator}}\, B_{\mathrm{sled}}\, \sin\delta}{2\, \mu_{0}}\; A_{\mathrm{active}}""",
 "eq09_03_back_emf": r"""\mathrm{EMF}_{\mathrm{peak}} &= 2\, N\, v\, B_{\mathrm{sled}}\, w_{\mathrm{coil}}""",
 f"eq08_01_deploy_power_{ALT}": rf"""P_{{\mathrm{{deploy}}}} &= N_{{\mathrm{{sites}}}} \times P_{{\mathrm{{site}}}}\\
&= {c(N_SITES)} \times {P_SITE_DESIGN/1e6:.0f}\ \mathrm{{MW}}\\
&\approx {P_DEPLOY/1e9:.0f}\ \mathrm{{GW}}""",
 f"eq08_02_expanded_power_{ALT}": rf"""P_{{\mathrm{{expanded}}}} &= N_{{\mathrm{{sites}}}} \times P_{{\mathrm{{site,400}}}}\\
&= {c(N_SITES)} \times {P_SITE_400/1e6:.1f}\ \mathrm{{MW}}\\
&\approx {P_EXPANDED/1e12:.2f}\ \mathrm{{TW}}""",
}
for k, v in VALUES.items(): print(f"  {k:10} {v:,.6g}")
OUT = R.out_dir("equations")   # under ORBITAL_RING_OUT (default runs)
for name, body in EQS.items():
    open(os.path.join(OUT, f"{name}.tex"), "w").write(PRE.replace("%s", body))
    try:
        r = subprocess.run(["latex","-interaction=nonstopmode",f"{name}.tex"],capture_output=True,text=True,cwd=OUT)
    except FileNotFoundError:
        print(name, "NO LATEX on this machine; .tex written"); continue
    if r.returncode: print(name, "LATEX FAIL"); print(r.stdout[-1500:]); continue
    r = subprocess.run(["dvisvgm","--no-fonts","--bbox=preview",f"{name}.dvi","-o",f"{name}.svg"],capture_output=True,text=True,cwd=OUT)
    hdr = open(os.path.join(OUT, f"{name}.svg")).read()
    import re; m=re.search(r"width='([^']*)' height='([^']*)'", hdr); print(name, m.group(1), m.group(2))
