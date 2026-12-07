#!/usr/bin/env python3
"""
The sideways hold of the guide lines and the straightness of the mass driver's track.  A study; it changes no default.
Brief: Vol_III/Claude_Code_instructions_ch11_sideways_hold_and_track_straightness_2026-12-07.md.
Book: Orbital Ring Engineering, Volume III: Chapter 11 (Section 11.1), Chapter 2 (Section 2.3), Chapter 3 (Section 3.2), Chapter 7 (Section 7.5).
Report: docs/sideways_hold_track_straightness_2026-12.md (the derivations are there).

  Part 1  One guide line (constant stress, 976 kN at the ground) with its foot set d km north of its top: shape, angles, tensions, the
          sideways force on the casing, the share of the ground's horizontal pull that arrives, the sideways stiffness at the ring.
  Part 2  The sideways gravity on the equator at 700 km from EGM2008 (degree 12, 36, 120, 360) ; the steady sideways path of the moving
          cable and the casing in the Earth's frame ; the guidance as rigid and as a spring ; guide lines every 50, 100, 200 km and none.
  Part 3  What the track sees: curvature, the bow over 100 m, the sideways force on a sled ; the tide.
  Part 4  The part of the path that is fixed in the Earth's frame and the part that changes.
  Extra   Whether the steady path is stable (a linear check, not a simulation).

The ring is ring_altitude's (the book's 700 km design).  Constants that are not the repository's own:
  EGM2008: data/egm2008_to_degree_360.gfc.gz, from ICGEM (https://icgem.gfz.de/tom_longtime, entry 104), fetched 7 December 2026.
  Moon and Sun: the same values and sources as tools/round24_layout_f.py (JPL astrodynamic parameters ; lunar/lunar_config.py).
  Casing bending stiffness: sled_passage_simulation.truss(h = 10 m, f = 0.1, CNT), the repository's own model of the casing as a truss.
      It is that script's vertical stiffness.  Taking the same figure sideways is an assumption [ASSUMED], shown at 0.1 and 10 times.
  The guidance's sideways stiffness has no figure in the book or the repository.  It is swept, 100 to 10,000,000 N/m for each meter.

Run from Python/orbitalring:  python tools/ch11_sideways_hold.py          (about 2 minutes)
Log: runs/ch11_sideways_hold/ch11_sideways_hold.txt and .json   (or under ORBITAL_RING_OUT)
"""
import gzip, io, json, math, os, re, sys, time

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, fsolve
import ring_altitude as R

T_START = time.time()
OUT_DIR = os.path.join(os.environ.get("ORBITAL_RING_OUT", os.path.join(ROOT, "runs")), "ch11_sideways_hold"); os.makedirs(OUT_DIR, exist_ok=True)
_buf = io.StringIO()
def P(s=""):
    print(s); _buf.write(s + "\n"); sys.stdout.flush()
OUT = {}

MU = R.GM; RE = R.R_EARTH_EQ; W_E = R.OMEGA_SIDEREAL; RHO = R.RHO_CNT; S_OP = R.SIGMA_CABLE; E_CNT = R.E_CNT
r_top = R.R_ORBIT; h_r = R.ALTITUDE; Lr = R.L_RING
m_c = R.M_CABLE_M; M_s = R.M_LOAD_M; T_c = R.CABLE_TENSION; v_cab = R.V_CABLE; u_cas = R.V_GROUND_SYNC; v_rel = R.V_REL
G0 = MU/RE**2 - W_E*W_E*RE
G_STD = 9.80665
assert R.RETROGRADE and abs(h_r - 700e3) < 1.0, "the study is for the book's retrograde ring at 700 km"

P("The sideways hold of the guide lines and the straightness of the mass driver's track.")
P("Ring (ring_altitude, quadratic '%s'): r = %.0f m ; cable with hardware %.1f kg/m at %.1f m/s westward ; casing %.0f kg/m at %.1f m/s eastward ; %.1f m/s past the casing ; tension %.2f GN ; ring %.1f km."
  % (R.QUADRATIC, r_top, m_c, v_cab, M_s, u_cas, v_rel, T_c/1e9, Lr/1e3))

# =====================================================================================================================
P("\n" + "="*118 + "\nPart 1. One guide line with its foot set to the side\n" + "="*118)
# The line lies in a meridian plane.  x is the distance from the Earth's axis, z is north.  It turns with the Earth, so its potential is
# Phi = -GM/r - 0.5 w^2 x^2.  A line at one stress everywhere has T = sigma A, and the balance along it, dT/ds = rho A dPhi/ds, gives
# T = T_g exp(rho (Phi - Phi_foot) / sigma) at every point, whatever the path.  The balance across it gives the path:
# dt/ds = (rho / sigma) (grad Phi - (grad Phi . t) t), with t the unit tangent, s counted upward.  (Derived in the report.)
CC = RHO/S_OP; W2 = W_E*W_E
T_G = 100e3*G0
def phi_of(x, z): return -MU/math.hypot(x, z) - 0.5*W2*x*x
def make_rhs(w2):
    def rhs(s, y):
        x, z, tx, tz, mass = y
        r3 = (x*x + z*z)**1.5; gx = MU*x/r3 - w2*x; gz = MU*z/r3; gt = gx*tx + gz*tz
        ph = -MU/math.sqrt(x*x + z*z) - 0.5*w2*x*x
        return [tx, tz, CC*(gx - gt*tx), CC*(gz - gt*tz), CC*T_G*math.exp(CC*(ph - rhs.ph0))]
    return rhs
def ev_top(s, y): return math.hypot(y[0], y[1]) - r_top
ev_top.terminal = True; ev_top.direction = 1
ATOL = [1e-5, 1e-5, 1e-13, 1e-13, 1e-4]

def shoot(lat_f, a, w2=W2, dense=False):
    """The line from a foot at latitude lat_f on the ground, leaving at the angle a from the vertical toward the south.  Returns the solve_ivp result."""
    rhs = make_rhs(w2); x0 = RE*math.cos(lat_f); z0 = RE*math.sin(lat_f); rhs.ph0 = -MU/RE - 0.5*w2*x0*x0
    t0 = (math.cos(a)*math.cos(lat_f) + math.sin(a)*math.sin(lat_f), math.cos(a)*math.sin(lat_f) - math.sin(a)*math.cos(lat_f))
    sol = solve_ivp(rhs, (0.0, 4.0e6), [x0, z0, t0[0], t0[1], 0.0], method="DOP853", rtol=1e-12, atol=ATOL, events=ev_top, dense_output=dense)
    sol.ph0 = rhs.ph0
    return sol

def line(d_ground, lat_top=0.0, w2=W2, dense=False):
    """The guide line whose foot is d_ground (m, along the ground) north of the equator and whose top is at the ring's radius at latitude lat_top."""
    lat_f = d_ground/RE
    def miss(a):
        sol = shoot(lat_f, a, w2)
        if not len(sol.t_events[0]): return -9.0
        ye = sol.y_events[0][0]; return math.atan2(ye[1], ye[0]) - lat_top
    a = 0.0 if abs(lat_f - lat_top) < 1e-15 else brentq(miss, -0.2, 1.0, xtol=1e-15, rtol=1e-15)
    sol = shoot(lat_f, a, w2, dense); ye = sol.y_events[0][0]; s_top = sol.t_events[0][0]
    x, z, tx, tz, mass = ye; rt = math.hypot(x, z)
    T_top = T_G*math.exp(CC*((-MU/rt - 0.5*w2*x*x) - sol.ph0))
    rh = (x/rt, z/rt); nh = (-z/rt, x/rt)                                  # up and north at the top
    t_up = tx*rh[0] + tz*rh[1]; t_n = tx*nh[0] + tz*nh[1]
    return dict(d_km=d_ground/1e3, a_g=a, a_top=math.atan2(-t_n, t_up), T_g=T_G, T_top=T_top, F_north=-T_top*t_n, F_down=T_top*t_up,
                H_ground=T_G*math.sin(a), length=s_top, mass=mass, sol=sol, lat_f=lat_f,
                chord=math.atan2(RE*math.sin(lat_f - lat_top), r_top - RE*math.cos(lat_f - lat_top)))

L0 = line(0.0)
L23 = json.load(open(os.path.join(ROOT, "runs", "round23_logs", "round23_reaction_vs_guide.json"), encoding="utf-8"))["guide"] if os.path.exists(os.path.join(ROOT, "runs", "round23_logs", "round23_reaction_vs_guide.json")) else None
P("The vertical line: %.2f kN at the ground (100 t x %.5f m/s2), %.2f kN at the ring, %.2f t, %.3f km.%s"
  % (T_G/1e3, G0, L0["T_top"]/1e3, L0["mass"]/1e3, L0["length"]/1e3, "  Round 23's log: %.2f kN, %.2f kN, %.2f t." % (L23["T_g_kN"], L23["T_top_kN"], L23["mass_t"]) if L23 else ""))
if L23: assert abs(L0["T_top"]/1e3 - L23["T_top_kN"]) < 0.5 and abs(L0["mass"]/1e3 - L23["mass_t"]) < 0.05

def stiff_const_tension(d_ground, dy=200.0):
    """Sideways stiffness at the ring, the pull at the ground held at 976 kN (the line pays in or out): d F_north / d y, the casing moved north by y."""
    Fp = line(d_ground, +dy/r_top)["F_north"]; Fm = line(d_ground, -dy/r_top)["F_north"]
    return -(Fp - Fm)/(2*dy)

def stiff_fixed_length(Ld, dy=200.0):
    """Sideways stiffness at the ring for a line of fixed unstretched length and modulus E_CNT, built for the shape Ld (at 12.5 GPa everywhere)."""
    e0 = S_OP/E_CNT; sol_d = Ld["sol"]; S_tot = Ld["length"]; s0_tot = S_tot/(1 + e0); ph0 = sol_d.ph0
    def Td(s0):
        y = sol_d.sol(min(s0*(1 + e0), S_tot)); return T_G*math.exp(CC*((-MU/math.hypot(y[0], y[1]) - 0.5*W2*y[0]*y[0]) - ph0))
    def rhs(s0, y):
        x, z, tx, tz, T = y; td = Td(s0); lam0 = CC*td*(1 + e0)
        r3 = (x*x + z*z)**1.5; gx = MU*x/r3 - W2*x; gz = MU*z/r3; gt = gx*tx + gz*tz; st = 1 + e0*T/td
        return [st*tx, st*tz, lam0*(gx - gt*tx)/T, lam0*(gz - gt*tz)/T, lam0*gt]
    lat_f = Ld["lat_f"]; x0 = RE*math.cos(lat_f); z0 = RE*math.sin(lat_f)
    def end(par, lat_top):
        Tg, a = par[0]*T_G, par[1]
        t0 = (math.cos(a)*math.cos(lat_f) + math.sin(a)*math.sin(lat_f), math.cos(a)*math.sin(lat_f) - math.sin(a)*math.cos(lat_f))
        sol = solve_ivp(rhs, (0.0, s0_tot), [x0, z0, t0[0], t0[1], Tg], method="DOP853", rtol=1e-11, atol=[1e-5, 1e-5, 1e-13, 1e-13, 1e-5])
        return sol.y[:, -1]
    def force(lat_top):
        tgt = (r_top*math.cos(lat_top), r_top*math.sin(lat_top))
        par = fsolve(lambda p: [(end(p, lat_top)[0] - tgt[0])/1e3, (end(p, lat_top)[1] - tgt[1])/1e3], [1.0, Ld["a_g"]], xtol=1e-13)
        x, z, tx, tz, T = end(par, lat_top); rt = math.hypot(x, z); t_n = tx*(-z/rt) + tz*(x/rt)
        return -T*t_n, par[0]
    F0, p0 = force(0.0); Fp, pp = force(+dy/r_top); Fm, pm = force(-dy/r_top)
    return -(Fp - Fm)/(2*dy), F0, (pp - pm)*T_G/(2*dy)

F_R24 = 122.6e3                                                              # round 24's sideways pull at the worst place, N
d_same = brentq(lambda d: line(d)["F_north"] - F_R24, 1e3, 150e3, xtol=1e-3)
# a straight line with the same pulls at its ends as the vertical line: the foot that gives the same sideways force at the ring
def chord_force(d): return L0["T_top"]*math.sin(math.atan2(RE*math.sin(d/RE), r_top - RE*math.cos(d/RE)))
d_straight = brentq(lambda d: chord_force(d) - F_R24, 1e3, 150e3, xtol=1e-3)
rows1 = []
P("\n foot north of the top | lean at the ground | lean at the ring | straight line's lean | pull at the ring | sideways on the casing | horizontal at the ground | share that arrives | down on the casing | length    | mass    | stiffness at the ring: pull held | fixed length")
P(" (along the ground, at the ring's radius)                                                                                                                                                                                             N/m          | N/m")
for d in (0.0, 10e3, 25e3, 50e3, d_same, 66.1e3, 100e3, 150e3, 200e3):
    Ld = line(d, dense=True); k1 = stiff_const_tension(d); k2, Fchk, dTg = stiff_fixed_length(Ld)
    assert abs(Fchk - Ld["F_north"]) < 2.0, (Fchk, Ld["F_north"])
    share = Ld["F_north"]/Ld["H_ground"] if d > 0 else RE/r_top
    rows1.append(dict(d_ground_km=d/1e3, d_ring_km=d/RE*r_top/1e3, lean_ground_deg=math.degrees(Ld["a_g"]), lean_ring_deg=math.degrees(Ld["a_top"]), chord_deg=math.degrees(Ld["chord"]),
                      T_top_kN=Ld["T_top"]/1e3, F_north_kN=Ld["F_north"]/1e3, H_ground_kN=Ld["H_ground"]/1e3, share=share, F_down_kN=Ld["F_down"]/1e3, length_km=Ld["length"]/1e3, mass_t=Ld["mass"]/1e3,
                      k_pull_held=k1, k_fixed_length=k2, dTg_per_m=dTg))
    r_ = rows1[-1]
    P(" %7.2f km (%7.2f km) | %7.3f deg        | %7.3f deg      | %7.3f deg          | %8.2f kN      | %8.2f kN            | %8.2f kN              | %.4f             | %8.2f kN        | %.3f km | %.2f t | %.4f                           | %.4f"
      % (r_["d_ground_km"], r_["d_ring_km"], r_["lean_ground_deg"], r_["lean_ring_deg"], r_["chord_deg"], r_["T_top_kN"], r_["F_north_kN"], r_["H_ground_kN"], share, r_["F_down_kN"], r_["length_km"], r_["mass_t"], k1, k2))
P(" The same %.1f kN as round 24: the foot %.2f km along the ground (%.2f km measured at the ring's radius).  A straight line with the vertical line's pull at the ring (%.1f kN): %.2f km along the ground."
  % (F_R24/1e3, d_same/1e3, d_same/RE*r_top/1e3, L0["T_top"]/1e3, d_straight/1e3))
# the share that arrives, with and without the Earth's turning
Lw = line(66.1e3); Ln = line(66.1e3, w2=0.0)
P(" The share that arrives.  With no turning of the Earth the pull is central, and r T sin(lean) is the same all the way up: at 66.1 km the share is %.6f, and R_E / r = %.6f.  With the turning it is %.6f."
  % (Ln["F_north"]/Ln["H_ground"], RE/r_top, Lw["F_north"]/Lw["H_ground"]))
kr24 = 1.0/(r_top*r_top)
P(" Round 24's rule, sideways force = %.4f N/m x the top's distance from the foot measured at the ring's radius: %.2f km for %.1f kN.  Here: %.2f km at the ring's radius." % (L23["k_p_round"] if L23 else float("nan"), F_R24/(L23["k_p_round"] if L23 else float("nan"))/1e3, F_R24/1e3, d_same/RE*r_top/1e3))
# branches
nb = 8; F_b = F_R24/nb; T_b = L0["T_top"]/nb
P(" Branches: %d of them from about 10 km below the ring, 100 m apart along the ring.  Each carries %.2f kN sideways and %.1f kN in all.  The farthest is 350 m from the middle, a lean along the ring of %.2f deg ;"
  % (nb, F_b/1e3, T_b/1e3, math.degrees(math.atan(350.0/10e3))))
P("   the leans along the ring cancel in pairs.  The sideways force is the same as for one line.  Twist: %.1f kN x the height of the attachments above or below the casing's twist center ; for each meter of that height, %.1f kN m for each guide line."
  % (F_R24/1e3, F_R24/1e3))
OUT["part1"] = dict(rows=rows1, d_same_ground_km=d_same/1e3, d_same_ring_km=d_same/RE*r_top/1e3, d_straight_km=d_straight/1e3, share_no_rotation=Ln["F_north"]/Ln["H_ground"], share=Lw["F_north"]/Lw["H_ground"], RE_over_r=RE/r_top,
                    branch_side_kN=F_b/1e3, branch_total_kN=T_b/1e3)
K_GUIDE = rows1[0]["k_pull_held"]
P("  (%.0f s so far)" % (time.time() - T_START))

# =====================================================================================================================
P("\n" + "="*118 + "\nPart 2. The sideways path of the ring at speed\n" + "="*118)
C = {}; Sx = {}; GM_E = A_E = None
with gzip.open(os.path.join(ROOT, "data", "egm2008_to_degree_360.gfc.gz"), "rt", encoding="utf-8") as fh:
    for l in fh:
        p = l.split()
        if not p: continue
        if p[0] == "earth_gravity_constant": GM_E = float(p[1])
        elif p[0] == "radius": A_E = float(p[1])
        elif p[0] == "gfc":
            n, m = int(p[1]), int(p[2]); C[(n, m)] = float(p[3].replace("d", "e").replace("D", "e")); Sx[(n, m)] = float(p[4].replace("d", "e").replace("D", "e"))
NMAX = max(n for n, m in C)
J2 = -math.sqrt(5.0)*C[(2, 0)]
P("EGM2008 (data/egm2008_to_degree_360.gfc.gz): GM %.10e, radius %.1f m, degrees 2 to %d.  J2 = -sqrt(5) C20 = %.6e (j2_simulation.py has 1.08263e-3)." % (GM_E, A_E, NMAX, J2))
assert abs(J2 - 1.08263e-3) < 2e-8

def pbar(nmax, x):
    """Fully normalized associated Legendre functions P[n][m](x), x = sin(latitude), by the standard forward recursions (as in round24_layout_f.py)."""
    Pm = np.zeros((nmax + 2, nmax + 2)); u = math.sqrt(1 - x*x)
    Pm[0, 0] = 1.0; Pm[1, 1] = math.sqrt(3.0)*u
    for n in range(2, nmax + 1): Pm[n, n] = u*math.sqrt((2*n + 1)/(2.0*n))*Pm[n - 1, n - 1]
    for m in range(0, nmax + 1):
        for n in range(m + 1, nmax + 1):
            a = math.sqrt((4.0*n*n - 1)/(n*n - m*m)); b = math.sqrt(((n - 1.0)**2 - m*m)/(4.0*(n - 1)**2 - 1)) if n - 1 > m else 0.0
            Pm[n, m] = a*(x*Pm[n - 1, m] - b*(Pm[n - 2, m] if n >= 2 else 0.0))
    return Pm
DPH = 1e-6
dP = (pbar(NMAX, math.sin(DPH)) - pbar(NMAX, math.sin(-DPH)))/(2*DPH)       # d P / d latitude on the equator
def gN_coeff(nmax, r=r_top):
    """Complex coefficients c[m] of the northward gravity on the equator at r: g_N(lambda) = Re sum c[m] exp(i m lambda), m/s2."""
    c = np.zeros(NMAX + 1, dtype=complex)
    for n in range(2, nmax + 1):
        f = (GM_E/r)*(A_E/r)**n/r
        for m in range(0, n + 1): c[m] += f*dP[n, m]*(C[(n, m)] - 1j*Sx[(n, m)])
    return c
lam = np.radians(np.arange(0.0, 360.0, 0.05))
def synth(c, x=lam):
    g = np.zeros_like(x)
    for m in range(len(c)):
        if c[m] != 0: g += (c[m]*np.exp(1j*m*x)).real
    return g
P("\n2.1 The northward gravity on the equator at 700 km.  Force = mass for each meter x the acceleration.  Casing %.0f kg/m ; cable and casing %.1f kg/m." % (M_s, m_c + M_s))
P("  to degree | mean around the ring (casing)  | largest north (where)        | largest south (where)        | rms of the part that changes | largest, cable and casing | rms of the terms above degree 12")
field_rows = {}; c12 = gN_coeff(12)
for nmax in (12, 36, 120, 360):
    c = gN_coeff(nmax); g = synth(c); i1 = int(np.argmax(g)); i2 = int(np.argmin(g)); gex = synth(c - c12)
    field_rows[nmax] = dict(mean=float(c[0].real*M_s), north=float(g[i1]*M_s), lon_north=float(np.degrees(lam[i1])), south=float(g[i2]*M_s), lon_south=float(np.degrees(lam[i2])),
                            rms_var=float(np.sqrt(((g - g.mean())**2).mean())*M_s), absmax_both=float(np.abs(g).max()*(m_c + M_s)), absmax_acc=float(np.abs(g).max()), rms_above12=float(np.sqrt((gex**2).mean())*M_s))
    f_ = field_rows[nmax]
    P("  %9d | %+.5f N/m                  | %+.5f N/m at %6.2f deg E | %+.5f N/m at %6.2f deg E | %.5f N/m                  | %.4f N/m               | %.3e N/m" % (nmax, f_["mean"], f_["north"], f_["lon_north"], f_["south"], f_["lon_south"], f_["rms_var"], f_["absmax_both"], f_["rms_above12"]))
assert abs(field_rows[12]["south"] + 1.226) < 2e-3 and abs(field_rows[12]["mean"] + 0.245) < 2e-3, "degree 12 must agree with round 24"
P("  A term of degree n is smaller at this height by (%.4f)^n than at the model's radius: %.2e at degree 36, %.2e at degree 120, %.2e at degree 360." % (A_E/r_top, (A_E/r_top)**36, (A_E/r_top)**120, (A_E/r_top)**360))
cG = gN_coeff(NMAX)
P("  By the number of waves around the ring (degree %d): number, wavelength, size on the casing N/m" % NMAX)
P("    " + " ; ".join("%d: %.0f km, %.4f" % (m, (Lr/m/1e3 if m else float("inf")), abs(cG[m])*M_s) for m in list(range(0, 13)) + [18, 24, 36, 60, 120]))
i30 = [int(round(d/0.05)) for d in range(0, 360, 30)]; g360 = synth(cG)
P("  Every 30 degrees of longitude east (degree %d), north positive: on the casing N/m, on the cable and casing N/m" % NMAX)
P("    " + " ; ".join("%d: %+.3f, %+.2f" % (30*q, g360[i]*M_s, g360[i]*(m_c + M_s)) for q, i in enumerate(i30)))
OUT["field_every_30deg"] = [dict(lon=30*q, casing=float(g360[i]*M_s), both=float(g360[i]*(m_c + M_s))) for q, i in enumerate(i30)]
OUT["field"] = dict(rows={str(k): v for k, v in field_rows.items()}, by_order_casing_N_m=[float(abs(cG[m])*M_s) for m in range(0, 121)])

# ---- 2.2 the equations
n2 = MU/r_top**3; JJ = J2*(RE/r_top)**2
nu2 = n2*(1 + 4.5*JJ)                      # the pull back toward the equator's plane for each meter off it and each kg
gr = MU/r_top**2*(1 + 1.5*JJ)              # gravity toward the Earth's center on the equator
Kc = m_c*v_rel**2 - T_c                    # the cable's momentum flux past the casing less its tension
W_cas = M_s*(gr - u_cas**2/r_top)          # the casing's weight on the bearing, N/m
eps = nu2 - W_cas/(M_s*r_top)
Om_c = v_cab/r_top
P("\n2.2 The steady path.  z is the distance north of the equator's plane, x the distance along the ring.  In the Earth's frame the load stands still and the cable passes at v = %.1f m/s." % v_rel)
P("  Cable:   m v^2 z_c'' = T z_c'' - m nu^2 z_c - (W/r) z_s - q + m g_N        (its acceleration is v^2 z_c'' ; the tension's sideways part is T z_c'')")
P("  Casing:  0 = M g_N - M nu^2 z_s + (W/r) z_s + q - k_l z_s + lines           (it stands still ; W is its weight on the bearing, which pushes it along the local vertical)")
P("  q is the sideways force of the guidance on the casing for each meter ; rigid: z_s = z_c ; spring: q = k_b (z_c - z_s).")
P("  m v^2 = %.1f GN ; T = %.1f GN ; m v^2 - T = %.1f GN (the book's effective tension, Section 3.2, about 7,400 GN).  It enters with the sign opposite to a tension." % (m_c*v_rel**2/1e9, T_c/1e9, Kc/1e9))
P("  nu^2 = (GM/r^3)(1 + 4.5 J2 (R_E/r)^2) = %.6e /s2 ; GM/r^3 = %.6e /s2 ; W = %.1f N/m ; (m + M) nu^2 = %.5f N/m for each m." % (nu2, n2, W_cas, (m_c + M_s)*nu2))
P("  Rigid guidance, a load with j waves around the ring: z_j = (m + M) g_j / D_j, D_j = (m + M) nu^2 + k_l - (m v^2 - T) j^2 / r^2.")
P("  The speed at which a free stream would follow the same path at short wavelengths: sqrt((m v^2 - T)/(m + M)) = %.1f m/s." % math.sqrt(Kc/(m_c + M_s)))
def k_lines(n_lines, k_extra=0.0): return (n_lines*K_GUIDE + k_extra)/Lr
kl100 = k_lines(445)
P("    j | load on the casing N/m | on cable and casing N/m | D_j / ((m+M) nu^2) | path, amplitude m | with a string at rest (f r^2 / (j^2 T)) m")
modes = []
for j in range(0, 13):
    D = (m_c + M_s)*nu2 + kl100 - Kc*j*j/r_top**2; z = (m_c + M_s)*abs(cG[j])/D
    modes.append(dict(j=j, casing=float(abs(cG[j])*M_s), both=float(abs(cG[j])*(m_c + M_s)), D_ratio=float(D/((m_c + M_s)*nu2)), z=float(z)))
    P("   %2d | %.5f                | %.5f                 | %+9.4f          | %+10.3f        | %s" % (j, modes[-1]["casing"], modes[-1]["both"], modes[-1]["D_ratio"], z, ("%.3f" % ((m_c + M_s)*abs(cG[j])*r_top**2/(j*j*T_c))) if j else "none"))
OUT["modes"] = modes
OUT["constants"] = dict(K_GN=Kc/1e9, mv2_GN=m_c*v_rel**2/1e9, T_GN=T_c/1e9, nu2=nu2, n2=n2, W=W_cas, J2=J2, free_stream_speed=math.sqrt(Kc/(m_c + M_s)))

# ---- the grid
NL0 = 445; NG = NL0*2**14; dx = Lr/NG; kk = 2*np.pi*np.fft.rfftfreq(NG, d=dx); jj = np.arange(len(kk))
Gk = np.zeros(len(kk), dtype=complex); Gk[0] = cG[0].real*NG; Gk[1:NMAX + 1] = cG[1:NMAX + 1]*NG/2      # rfft of g_N on the grid
gN_x = np.fft.irfft(Gk, NG)
truss_EI = E_CNT*(0.1*M_s/RHO)*(10.0/2)**2
try:
    import contextlib
    with contextlib.redirect_stdout(io.StringIO()):
        import sled_passage_simulation as SPS
    assert abs(SPS.truss(10.0, 0.1)["EI"] - truss_EI) < 1e-3*truss_EI
    src_EI = "sled_passage_simulation.truss(10, 0.1)"
except Exception as e:                                                       # the formula is the same ; say so if the import did not work
    src_EI = "the formula of sled_passage_simulation.truss (the import failed: %s)" % type(e).__name__
L_SLED = 10e3; M_LAUNCH = 10.25e6
try:
    import lsm_config as LSMC
    L_SLED = float(LSMC.L_SLED)
except Exception: pass
P("\nGrid: %d points, %.4f m.  Casing bending stiffness %.3e N m2 (%s) [ASSUMED sideways].  Sled %.0f km, design launch %.0f t (lsm_config, Chapter 10)." % (NG, dx, truss_EI, src_EI, L_SLED/1e3, M_LAUNCH/1e3))

def line_forces(n_lines):
    """Point forces of the guide lines, feet set so that each takes the casing's steady sideways load on its own stretch.  8 branches, 100 m apart."""
    h = np.zeros(NG); csum = np.concatenate(([0.0], np.cumsum(gN_x)))*dx*M_s; Hs = []
    for i in range(n_lines):
        c0 = int(round(i*NG/n_lines)); a = int(round((i - 0.5)*NG/n_lines)); b = int(round((i + 0.5)*NG/n_lines))
        load = (csum[b] - csum[a]) if a >= 0 else (csum[b] + csum[NG] - csum[a + NG])
        Hs.append(-load)
        for q in range(8):
            h[(c0 + int(round((q - 3.5)*100.0/dx))) % NG] += -load/8/dx
    return h, np.array(Hs)

def solve(kb, n_lines=0, EI=None, feet=True):
    """Casing and cable paths on the grid.  kb None = rigid (no point forces allowed).  Returns spectra Zs, Zc and the lines' forces."""
    EI = truss_EI if EI is None else EI; kl = k_lines(n_lines)
    Hk = 0.0; Hs = np.zeros(0)
    if n_lines and feet:
        h, Hs = line_forces(n_lines); Hk = np.fft.rfft(h)
    if kb is None:
        assert not (n_lines and feet)
        D = (m_c + M_s)*nu2 + kl - Kc*kk*kk; Zs = (m_c + M_s)*Gk/D; return Zs, Zs.copy(), Hs
    a11 = kb + kl + M_s*eps + EI*kk**4; a12 = -kb; a21 = W_cas/r_top - kb; a22 = -Kc*kk*kk + m_c*nu2 + kb
    det = a11*a22 - a12*a21
    assert det[0] > 0 and np.all(det[1:] < 0), "the steady problem has a wavelength with no answer"
    r1 = M_s*Gk + Hk; r2 = m_c*Gk
    return (r1*a22 - a12*r2)/det, (a11*r2 - a21*r1)/det, Hs

A50 = int(round(50.0/dx))
def measures(Zs, Zc, kb, label, Hs=None, full=True):
    zs = np.fft.irfft(Zs, NG); zc = np.fft.irfft(Zc, NG); curv = np.fft.irfft(-kk*kk*Zs, NG)
    bow = (zs - 0.5*(np.roll(zs, A50) + np.roll(zs, -A50)))*(50.0/(A50*dx))**2
    M = dict(label=label, kb=kb, z_max=float(zs.max()), z_min=float(zs.min()), z_mean=float(zs.mean()), dep=float(np.abs(zs - zs.mean()).max()),
             gap=float(np.abs(zc - zs).max()), q_max=(float(kb*np.abs(zc - zs).max()) if kb else float(np.abs(M_s*gN_x - M_s*eps*zs).max())),
             curv_max=float(np.abs(curv).max()), bow_um=float(np.abs(bow).max()*1e6), H_max_kN=(float(np.abs(Hs).max()/1e3) if Hs is not None and len(Hs) else 0.0))
    sinc = np.sinc(kk*L_SLED/(2*np.pi))
    for vs in (30e3, 16.3e3):
        A = (-vs*vs*kk*kk + (vs + u_cas)**2/r_top**2 + nu2 - gr/r_top)*Zs - Gk
        a = np.fft.irfft(A, NG); ab = np.fft.irfft(A*sinc, NG); key = "%.1f" % (vs/1e3)
        M["a_" + key] = float(np.abs(a).max()); M["F_per_m_" + key] = float(np.abs(a).max()*M_LAUNCH/L_SLED); M["F_sled_" + key] = float(np.abs(ab).max()*M_LAUNCH)
    M["v_3g_km_s"] = math.sqrt(3*G_STD/M["curv_max"])/1e3
    if full: M["zs"] = zs; M["zc"] = zc
    return M
HDR = "  guidance N/m per m | casing: farthest north, south | from the mean plane | cable to casing | guidance load | curvature   | bow over 100 m | of 41 um | sled at 30 km/s: for each kg, each m of sled, whole sled | at 16.3 km/s: each kg, whole sled | speed for 3 g at the worst place"
def show(M):
    P("  %-18s | %+8.3f m, %+8.3f m        | %8.3f m          | %.3e m     | %9.3f N/m | %.3e /m | %.3e um    | %.1e  | %.3e m/s2, %9.3f N/m, %10.1f N                 | %.3e m/s2, %10.1f N      | %.0f km/s"
      % (("rigid" if M["kb"] is None else "%.0e" % M["kb"]), M["z_max"], M["z_min"], M["dep"], M["gap"], M["q_max"], M["curv_max"], M["bow_um"], M["bow_um"]/41.0, M["a_30.0"], M["F_per_m_30.0"], M["F_sled_30.0"], M["a_16.3"], M["F_sled_16.3"], M["v_3g_km_s"]))
def keep(M): return {k: v for k, v in M.items() if not isinstance(v, np.ndarray)}
KBS = [None, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7]

P("\n2.3 No sideways hold from the lines (the lines' own stiffness, %.3e N/m for each m, is in).  The guidance carries the casing's whole sideways load." % kl100)
P(HDR); res_none = []
for kb in KBS:
    Zs, Zc, _ = solve(kb, 445, feet=False); M = measures(Zs, Zc, kb, "none"); show(M); res_none.append(keep(M))
    if kb is None: Z_RIGID = Zs; M_RIGID = M
zr = M_RIGID["zs"]; step = NG//24
P("  The casing's path with rigid guidance, every 15 degrees of longitude east (m north): " + " ; ".join("%d: %+.2f" % (15*i, zr[i*step]) for i in range(24)))
OUT["none"] = res_none; OUT["path_rigid_every_15deg_m"] = [float(zr[i*step]) for i in range(24)]

P("\n2.4 Guide lines with their feet set so that each takes the casing's steady sideways load on its own stretch.  8 branches 100 m apart ; the casing a beam on the guidance's spring.")
res_lines = {}
for nl, nm in ((445, "100 km"), (889, "50 km"), (222, "200 km")):
    h, Hs = line_forces(nl)
    P("  Every %s (%d lines).  Largest sideways pull of a line %.1f kN, rms %.1f kN ; each branch at most %.2f kN.  Sum of all %.1f MN (the casing's steady load, %.1f MN)."
      % (nm, nl, np.abs(Hs).max()/1e3, math.sqrt((Hs**2).mean())/1e3, np.abs(Hs).max()/8e3, Hs.sum()/1e6, -cG[0].real*M_s*Lr/1e6))
    P("  With rigid guidance each branch's pull goes straight into the cable and turns its path by pull / (m v^2 - T): at most %.2e rad at a branch, %.2e rad for a whole line ; a sled at 30 km/s is turned by %.2e m/s there."
      % (np.abs(Hs).max()/8/Kc, np.abs(Hs).max()/Kc, 30e3*np.abs(Hs).max()/Kc))
    P(HDR); res_lines[nm] = dict(H_max_kN=float(np.abs(Hs).max()/1e3), H_rms_kN=float(math.sqrt((Hs**2).mean())/1e3), rows=[])
    for kb in KBS[1:]:
        Zs, Zc, Hs = solve(kb, nl); M = measures(Zs, Zc, kb, nm, Hs, full=False); show(M)
        beta = (kb/(4*truss_EI))**0.25; M["spread_m"] = 1/beta; M["q_point_formula"] = float(np.abs(Hs).max()/8*beta/2)
        res_lines[nm]["rows"].append(keep(M))
P("  The casing's stiffness at 0.1 and 10 times, lines every 100 km:")
P(HDR); res_EI = []
for fac in (0.1, 10.0):
    for kb in (1e3, 1e5, 1e7):
        Zs, Zc, Hs = solve(kb, 445, EI=fac*truss_EI); M = measures(Zs, Zc, kb, "EI x %g" % fac, Hs, full=False); P("  EI x %-4g" % fac); show(M); res_EI.append(keep(M))
OUT["lines"] = res_lines; OUT["lines_EI"] = res_EI
P("  A point force P on a beam on a spring bed spreads over 1/beta, beta = (k_b / 4 EI)^(1/4): the bed's largest load is P beta / 2 and the beam's largest curvature P / (4 EI beta).")
P("    k_b N/m per m | 1/beta m | largest load under a %.2f kN branch N/m | curvature /m" % (res_lines["100 km"]["H_max_kN"]/8))
for kb in KBS[1:]:
    beta = (kb/(4*truss_EI))**0.25; Pb = res_lines["100 km"]["H_max_kN"]*1e3/8
    P("    %.0e         | %7.1f  | %9.2f                                | %.3e" % (kb, 1/beta, Pb*beta/2, Pb/(4*truss_EI*beta)))
P("  (%.0f s so far)" % (time.time() - T_START))

# =====================================================================================================================
P("\n" + "="*118 + "\nPart 3. What the track sees\n" + "="*118)
tol_curv = 8*41e-6/100.0**2
P("Section 2.3's 41 micrometers over 100 m is a curvature of %.3e /m, and 3 g at 30 km/s (30,000^2 x that = %.2f m/s2)." % (tol_curv, 30e3**2*tol_curv))
P("The sideways force of the track on each kg of a sled at the speed v over the casing (inertial speed V = v + %.1f m/s), from the same z equation and the track's hold-down force along the local vertical:" % u_cas)
P("  a = v^2 z_s'' + V^2 z_s / r^2 + (nu^2 - g_r / r) z_s - g_N.     The last term is the uneven gravity on the sled itself.")
P("Rows are in the tables of Part 2 (bow, curvature, the sled at 30 and 16.3 km/s, the speed at which the worst place gives 3 g).  The sled's sideways bearing has no rating in the repository ; 3 g is Section 2.3's own figure.")
for vs in (30e3, 16.3e3, math.sqrt(Kc/(m_c + M_s))):
    P("  Smooth path, rigid guidance, at %.1f km/s: v^2 (m + M)/(m v^2 - T) = %.3f, so at short wavelengths the track pushes each kg with (%.3f - 1) x g_N." % (vs/1e3, vs*vs*(m_c + M_s)/Kc, vs*vs*(m_c + M_s)/Kc))

# ---- the tide
cfgtxt = open(os.path.join(ROOT, "lunar", "lunar_config.py"), encoding="utf-8").read()
def cfgval(nm): return float(eval(re.search(r"^%s\s*=\s*([0-9_.eE+\-]+)" % nm, cfgtxt, re.M).group(1).replace("_", "")))
GM_MOON = cfgval("MU_MOON"); D_MOON = cfgval("A_MOON_ORBIT")
GM_SUN = 1.32712440041279419e20; AU = 149597870700.0; OBLIQ = math.radians(84381.412/3600.0)
D_MOON_PERI = 363.3e6; INC_MOON = math.radians(28 + 36/60.0)
N_MOON = math.sqrt((MU + GM_MOON)/D_MOON**3); N_SUN = math.sqrt(GM_SUN/AU**3)
P("\n3.4 The tide.  For a body on a circle inclined i to the equator, u its angle from the node, theta the place on the ring from the node (inertial):")
P("  a_z = (3 GM_b r / 2 d^3) sin i [ cos i sin(theta) + (1 + cos i)/2 sin(2u - theta) - (1 - cos i)/2 sin(2u + theta) ]")
P("  A part that stands still among the stars, a part that goes around eastward at twice the body's rate, and a small part that goes westward.  Each has one wave around the ring.")
P("  A load exp(i (theta - s t)) on the ring with rigid guidance, the cable going west at Omega_c and the casing east at w_E, the ring in radial balance:")
P("  D(s) = -(m + M) s^2 - 2 s (m Omega_c - M w_E) + (m + M)(GM/r^3) 3 J2 (R_E/r)^2 + k_l ;   z = (m + M) a / D(s).")
def Dtide(s, kl): return -(m_c + M_s)*s*s - 2*s*(m_c*Om_c - M_s*W_E) + (m_c + M_s)*n2*3*JJ + kl
s0 = brentq(lambda s: Dtide(s, 0.0), 0.0, 1e-5)
rate_j2 = 3*MU*J2*RE**2*(m_c + M_s)/(2*r_top**5*(m_c*Om_c - M_s*W_E))
P("  With no load and no lines D = 0 at s = %.4e rad/s, %.4f deg/day eastward: the ring's J2 rate.  j2_simulation's formula, 3 GM J2 R_E^2 M / (2 r^3 L), gives %.4f deg/day." % (s0, math.degrees(s0)*86400, math.degrees(rate_j2)*86400))
assert abs(s0/rate_j2 - 1) < 1e-3
K_REACT_F2 = 2198.0                                                          # round 24's estimate of the reaction pairs' sideways hold, layout F2-100, N/m
tide = []
P("  body, part                               | acceleration m/s2 | on cable and casing N/m | rate of the pattern | plane tilts by: no lines | guide lines only | guide lines and reaction pairs [round 24's estimate] | daily swing period at one place | guidance load on the casing N/m | sled at 30 km/s, m/s2 for each kg")
for nm, GMb, d, inc, nb_ in (("Moon, mean distance", GM_MOON, D_MOON, INC_MOON, N_MOON), ("Moon, perigee", GM_MOON, D_MOON_PERI, INC_MOON, N_MOON), ("Sun, 1 au", GM_SUN, AU, OBLIQ, N_SUN)):
    a_b = 1.5*GMb*r_top/d**3*math.sin(inc)
    for part, amp, s in (("standing still", a_b*math.cos(inc), 0.0), ("eastward at twice its rate", a_b*(1 + math.cos(inc))/2, 2*nb_), ("westward at twice its rate", a_b*(1 - math.cos(inc))/2, -2*nb_)):
        zz = [(m_c + M_s)*amp/Dtide(s, kl) for kl in (0.0, kl100, k_lines(445, K_REACT_F2))]
        Z = zz[1]; per = 2*math.pi/abs(W_E - s)/3600
        q = M_s*(-(s - W_E)**2 + nu2 - W_cas/(M_s*r_top))*Z - M_s*amp + kl100*Z
        Om_s = (30e3 + u_cas)/r_top; a_sled = (2*Om_s*s - s*s + 3*JJ*n2)*Z - amp
        tide.append(dict(body=nm, part=part, acc=amp, both=amp*(m_c + M_s), rate=s, z_no_lines=zz[0], z_guide=zz[1], z_all=zz[2], period_h=per, q=q, a_sled_30=a_sled))
        P("  %-20s %-26s | %.4e        | %.5f                 | %+.3e rad/s      | %+9.2f m            | %+9.2f m        | %+9.2f m                                          | %.3f h                        | %+.5f                        | %+.3e"
          % (nm, part, amp, amp*(m_c + M_s), s, zz[0], zz[1], zz[2], per, q, a_sled))
OUT["tide"] = dict(rows=tide, j2_rate_deg_day=math.degrees(s0)*86400)
tm = [t for t in tide if t["body"] == "Moon, perigee"] + [t for t in tide if t["body"].startswith("Sun")]
P("  One wave around the ring is a tilt of the ring's plane.  A tilted great circle is straight for a sled: its curvature along the track is zero.  The sums at the worst (Moon at perigee and the Sun, all parts in step, guide lines only):")
P("    tilt %.1f m at the ring's radius (%.2e rad) ; guidance load on the casing %.4f N/m ; sled at 30 km/s %.2e m/s2 for each kg, %.1f N on %.0f t."
  % (sum(abs(t["z_guide"]) for t in tm), sum(abs(t["z_guide"]) for t in tm)/r_top, sum(abs(t["q"]) for t in tm), sum(abs(t["a_sled_30"]) for t in tm), sum(abs(t["a_sled_30"]) for t in tm)*M_LAUNCH, M_LAUNCH/1e3))
OUT["tide"]["worst"] = dict(tilt_m=sum(abs(t["z_guide"]) for t in tm), q=sum(abs(t["q"]) for t in tm), a_sled_30=sum(abs(t["a_sled_30"]) for t in tm))

# =====================================================================================================================
P("\n" + "="*118 + "\nPart 4. Building the fixed bend into the track\n" + "="*118)
W_CASING = 10.0
try:
    import lim_config as LCFG; W_CASING = float(getattr(LCFG, "CASING_WIDTH", 10.0))
except Exception: pass
zs_r = M_RIGID["zs"]
P("Fixed in the Earth's frame: the path under the Earth's field (Part 2.3) and the local bends at the guide lines' branches (Part 2.4).  Changing: the tide (Part 3.4), and what is listed as not computed.")
P("4.2 The offset that would put the track on the equator's plane all the way around is the casing's whole path: up to %.2f m north and %.2f m south, %.2f m from its own mean.  The casing is about %.0f m wide (lim_config.CASING_WIDTH ; the book has 9 to 11 m)."
  % (zs_r.max(), -zs_r.min(), M_RIGID["dep"], W_CASING))
# the path split by wavelength: what is left of the path, and of the sled's force, when the first J waves are left in the track and the rest is taken out
P("  The path by the number of waves around the ring.  'Left in' is the part of the path with that many waves or fewer ; 'taken out' is the offset that removes the rest.")
P("    waves left in | offset to take out the rest, largest m | curvature of what is left in /m | sled at 30 km/s on what is left in, m/s2 for each kg")
split = []
for J in (0, 1, 2, 4, 8, 12, 36, 120, 360):
    Zin = Z_RIGID.copy(); Zin[J + 1:] = 0; Zout = Z_RIGID - Zin; zo = np.fft.irfft(Zout, NG)
    cin = np.fft.irfft(-kk*kk*Zin, NG); Gin = Gk.copy()
    a = np.fft.irfft((-30e3**2*kk*kk + (30e3 + u_cas)**2/r_top**2 + nu2 - gr/r_top)*Zin - Gk, NG)
    split.append(dict(J=J, offset_m=float(np.abs(zo).max()), curv_in=float(np.abs(cin).max()), a30=float(np.abs(a).max())))
    P("    %13d | %10.4f                             | %.3e                       | %.3e" % (J, split[-1]["offset_m"], split[-1]["curv_in"], split[-1]["a30"]))
OUT["split"] = split
P("4.2 (continued) The local bends at the branches are small in distance.  Lines every 100 km: the casing's departure from the smooth path at a branch, and the offset that takes it out, by the guidance's stiffness:")
P("    k_b N/m per m | largest local offset | largest slope of the offset | thrust 83.3 MN x slope | hold-down at 30 km/s x offset (roll moment, whole sled)")
A_HOLD = (30e3 + u_cas)**2/r_top - gr; off_rows = []
for kb in KBS[1:]:
    Zs, Zc, Hs = solve(kb, 445); Zs0, Zc0, _ = solve(kb, 445, feet=False)
    dz = np.fft.irfft(Zs - Zs0, NG); sl = np.fft.irfft(1j*kk*(Zs - Zs0), NG); dz_loc = dz - np.fft.irfft((Zs - Zs0)*(jj <= 2000), NG)
    off_rows.append(dict(kb=kb, offset_m=float(np.abs(dz_loc).max()), slope=float(np.abs(sl).max()), side_N=float(83.3e6*np.abs(sl).max()), roll_Nm=float(A_HOLD*M_LAUNCH*np.abs(dz_loc).max())))
    P("    %.0e         | %.3e m          | %.3e                   | %10.1f N           | %.3e N m" % (kb, off_rows[-1]["offset_m"], off_rows[-1]["slope"], off_rows[-1]["side_N"], off_rows[-1]["roll_Nm"]))
OUT["offsets"] = off_rows; OUT["hold_down_30"] = dict(acc=A_HOLD, g=A_HOLD/G_STD, force_N=A_HOLD*M_LAUNCH)
P("  (the hold-down at 30 km/s over the casing is %.1f m/s2, %.2f g, %.3e N on %.0f t ; a 1 m offset of the track from the casing's center is %.3e N m of roll for the whole sled)" % (A_HOLD, A_HOLD/G_STD, A_HOLD*M_LAUNCH, M_LAUNCH/1e3, A_HOLD*M_LAUNCH))
P("4.4 With every fixed part taken out, the track is the equator's plane and what is left is the tide's tilt (Part 3.4) and the sled's own share of the uneven gravity, g_N: at most %.3e m/s2, %.1f N on each meter of sled's %.0f kg, and %.1f N on the whole sled averaged over its %.0f km."
  % (np.abs(gN_x).max(), np.abs(gN_x).max()*M_LAUNCH/L_SLED, M_LAUNCH/L_SLED, float(np.abs(np.fft.irfft(Gk*np.sinc(kk*L_SLED/(2*np.pi)), NG)).max())*M_LAUNCH, L_SLED/1e3))
OUT["residual"] = dict(gN_max=float(np.abs(gN_x).max()), F_sled_N=float(np.abs(np.fft.irfft(Gk*np.sinc(kk*L_SLED/(2*np.pi)), NG)).max())*M_LAUNCH)

# =====================================================================================================================
P("\n" + "="*118 + "\nExtra. Is the steady path stable?  [A linear check of the same equations.  Not simulated in time.  No control law.]\n" + "="*118)
P("A wave exp(i (k x - w t)) on the casing (standing still, mass M, stiffness EI) and the cable (passing at v, mass m, tension T), joined sideways:")
P("  rigid:   (m + M) w^2 - 2 m v k w + (m v^2 - T) k^2 - EI k^4 - (m + M) nu^2 = 0.  The roots are real, and the wave neither grows nor dies, only if")
P("           (m + M)(T k^2 + EI k^4 + (m + M) nu^2) >= m M v^2 k^2.")
red = m_c*M_s/(m_c + M_s)*v_rel**2
P("  m M v^2 / (m + M) = %.1f GN against T = %.1f GN.  With EI = 0 the waves grow for more than %.1f waves around the ring ; the growth rate is k x %.1f m/s at short wavelengths."
  % (red/1e9, T_c/1e9, r_top*math.sqrt((m_c + M_s)**2*nu2/(m_c*M_s*v_rel**2 - (m_c + M_s)*T_c)), math.sqrt(m_c*M_s*v_rel**2 - (m_c + M_s)*T_c)/(m_c + M_s)))
kcut = math.sqrt((m_c*M_s*v_rel**2 - (m_c + M_s)*T_c)/((m_c + M_s)*truss_EI))
P("  With the casing's EI = %.2e N m2 the growth stops below a wavelength of %.1f m ; the fastest growth is %.2f /s at a wavelength of about %.1f m."
  % (truss_EI, 2*math.pi/kcut, max(math.sqrt(max(0.0, k*k*(m_c*M_s*v_rel**2 - (m_c + M_s)*T_c) - (m_c + M_s)*(truss_EI*k**4 + (m_c + M_s)*nu2)))/(m_c + M_s) for k in np.linspace(1e-4, kcut, 4000)),
     2*math.pi/(kcut/math.sqrt(2))))
P("  spring k_b, with a damper c between casing and cable (force c x their relative sideways speed at a place on the casing):")
P("    [-M w^2 - i w c + k_b + EI k^4] [-m (w - v k)^2 - i w c + T k^2 + k_b + m nu^2] - (k_b - i w c)^2 = 0, a quartic in w for each k.")
ks = np.concatenate((np.arange(1, 400)/r_top, np.logspace(math.log10(400/r_top), 0, 1500)))
def growth(kb, c):
    best = (0.0, 0.0)
    for k in ks:
        # polynomials in w, highest power first
        p1 = np.array([-M_s, -1j*c, kb + truss_EI*k**4 + M_s*eps])
        p2 = np.array([-m_c, 2*m_c*v_rel*k - 1j*c, -m_c*v_rel**2*k*k + T_c*k*k + kb + m_c*nu2])
        poly = np.polymul(p1, p2).astype(complex); poly[2] -= (-1j*c)**2; poly[3] -= 2*(-1j*c)*kb; poly[4] -= kb*kb      # less (k_b - i w c)^2
        g = np.roots(poly).imag.max()
        if g > best[0]: best = (float(g), float(2*math.pi/k))
    return best
stab = []
P("    k_b N/m per m | casing's own period on the spring | no damper: fastest growth /s, wavelength m | damper at 10 percent of critical for the casing | at 100 percent")
for kb in KBS[1:]:
    w0 = math.sqrt(kb/M_s); row = dict(kb=kb, period_s=2*math.pi/w0, cases=[])
    for frac in (0.0, 0.1, 1.0):
        g, wl = growth(kb, frac*2*M_s*w0); row["cases"].append(dict(damping=frac, growth=g, wavelength_m=wl))
    stab.append(row)
    P("    %.0e         | %8.3f s                        | %.4e, %10.1f                    | %.4e, %10.1f                  | %.4e, %10.1f"
      % (kb, row["period_s"], row["cases"][0]["growth"], row["cases"][0]["wavelength_m"], row["cases"][1]["growth"], row["cases"][1]["wavelength_m"], row["cases"][2]["growth"], row["cases"][2]["wavelength_m"]))
OUT["stability"] = dict(reduced_GN=red/1e9, rows=stab)

P("\n(%.0f s)" % (time.time() - T_START))
with open(os.path.join(OUT_DIR, "ch11_sideways_hold.txt"), "w", encoding="utf-8") as fh: fh.write(_buf.getvalue())
with open(os.path.join(OUT_DIR, "ch11_sideways_hold.json"), "w", encoding="utf-8") as fh: json.dump(OUT, fh, indent=1)
print("log written: %s" % os.path.join(OUT_DIR, "ch11_sideways_hold.txt"))
