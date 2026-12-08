#!/usr/bin/env python3
"""Round 27b: the ring in its own plane during the build and the deployment.

Brief: Vol_III/Claude_Code_instructions_round27b_build_and_deployment_2026-12-08.md.  Report: docs/round27b_build_and_deployment_2026-12.md.
Uses round 27's two models (tools/round27_ring_in_plane.py, taken as it stands, not edited): LIN, the formula for small motions, and SIM, the lumped-mass
time simulation.  The ring's state (radius, speeds, tension) is set for each day from the design run of the deployment,
runs/rising_radius_design_165/ch9_optimal/L2_N165_P12MW/rising_radius_daily.csv (165 turns, two LIMs, 12 MW).  No default is changed.

Run:  python tools/round27b_build_and_deployment.py        (about 15 seconds ; needs pymsis)
"""
import csv, gzip, io, json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import numpy as np
import scipy.linalg as sl
import ring_altitude as R
T_START = time.time()
LOG_DIR = os.path.join(ROOT, "runs", "round27b_logs"); os.makedirs(LOG_DIR, exist_ok=True)
_buf = io.StringIO()
def P(s=""):
    print(s); _buf.write(s + "\n"); sys.stdout.flush()
OUT = {}

# ---- round 27's models, as they stand
src = open(os.path.join(HERE, "round27_ring_in_plane.py"), encoding="utf-8").read(); src = src[:src.index("# helpers for the tables")]
g = {"__name__": "round27_prefix", "__file__": os.path.join(HERE, "round27_ring_in_plane.py")}
_argv = sys.argv; sys.argv = [_argv[0]]; exec(compile(src, "round27_ring_in_plane.py", "exec"), g); sys.argv = _argv
GM = g["GM"]; MU_C = g["MU_C"]; MU_S = g["MU_S"]; EA_C = g["EA_C"]; OM_E = g["OM_E"]; mats = g["mats"]; amat = g["amat"]; eig = g["eig"]; growth = g["growth"]; lin_traj = g["lin_traj"]; Sim = g["Sim"]; balance = g["balance"]
KB0 = 1.0e3; EA_REF = 1e12; MU = MU_C + MU_S
RUN = os.path.join(ROOT, "runs", "rising_radius_design_165", "ch9_optimal", "L2_N165_P12MW")
ROWS = list(csv.DictReader(open(os.path.join(RUN, "rising_radius_daily.csv")))); SUMM = json.load(open(os.path.join(RUN, "rising_radius_summary.json")))
N_SITES = SUMM["lim_sites"]
def state(i):
    """Set round 27's ring to the state of row i of the design run.  The run counts speeds positive in the cable's direction ; round 27 counts east positive."""
    r = ROWS[i]; a = float(r["r_m"]); vc = -float(r["v_cable_m_s"]); vs = -float(r["v_casing_m_s"])
    g.update(a=a, LR=2*math.pi*a, V_C=vc, V_S=vs, OM_C=vc/a, OM_S=vs/a, G_A=GM/a**2, M_RING=MU*2*math.pi*a)
    p0, T0 = balance()
    return dict(day=float(r["day"]), a=a, alt=float(r["altitude_km"]), vc=vc, vs=vs, T_run=float(r["tension_GN"])*1e9, T0=T0, p0=p0, L=2*math.pi*a, M=MU*2*math.pi*a, n2=GM/a**3, lim_MN=float(r["lim_thrust_total_MN"]))
def cen(x): return (x[0] - 1j*x[1])/2, (x[2] - 1j*x[3])/2
def tmin(gr): return "%6.1f" % (1/gr/60) if gr > 1e-9 else "  none"
DAYS = [0, 20, 40, 80, 120, 160, 200, 240, 280, 320, len(ROWS) - 1]

P("Round 27b.  The ring in its own plane during the build and the deployment.")
P("=" * 118)
P("""States from the design run of the deployment in the repository (165 turns, two LIMs, 12 MW): it ends on day %.1f.  The brief says 368 days ; the run's own figure is used here.
LIN = round 27's formula for small motions.  SIM = round 27's lumped-mass time simulation.  [ASSUMED, as round 27] bearing stiffness 1e3 N/m2 (the answers do not depend on it for the long shapes) ;
casing stiffness along its length 0 or 1e12 N.  Gravity a point mass.  No lines: there are none before the end of the deployment.""" % SUMM["t_end_days"])

# =====================================================================================================================
P("\n" + "#"*118 + "\nPART D.  The states\n" + "#"*118)
P("""
D1. The build, before the loop is closed  [not simulated: round 27's models are of a closed ring]
  An arc in orbit is a satellite as far as its center goes: drag and the uneven field move it and thrusters put it back.  But a long thin body lying along its orbit is not at rest in
  that attitude.  Gravity pulls its two ends toward the line through the Earth's center, so a straight arc lying along the orbit turns away from it, slowly at first.  For a stiff rod the
  textbook rate is exp(t sqrt(3) n), n the orbit's angular rate: at 527 km an e-fold time of %.1f minutes.  [from a formula, the standard gravity-gradient result ; unverified against a source here]
  A curved arc that follows the orbit has the same tendency, and D2 shows it for the closed loop in every shape.  So an arc needs its attitude and its shape held, not only its place.""" % (1/math.sqrt(3*GM/R.R_BUILD**3)/60))

P("\nD2 and D3. The closed loop before the deployment (day 0), and through the deployment\n" + "="*118)
P("  [LIN] casing free along the ring.  'net pull' is gravity's pull on the ring for each meter its center of mass has moved, in the growing motion ; 'even hoop' is the formula M GM / 2 a^3.")
P("  day  | altitude | cable m/s | casing m/s | tension    | bearing load | shift: e-fold | doubling | net pull   | even hoop  | short-shape test: T(mc+ms) | mc ms vrel^2 | holds?")
D = {}
for i in DAYS:
    s = state(i); w, V = eig(1, KB0); lam = w[0]; lhs = s["T0"]*MU; rhs = MU_C*MU_S*(s["vc"] - s["vs"])**2
    D[i] = dict(s, lam=[lam.real, lam.imag], F_per_m=abs(s["M"]*lam**2), hoop=0.5*s["n2"]*s["M"], lhs=lhs, rhs=rhs)
    P("  %4.0f | %6.1f km | %8.1f  | %9.1f  | %7.2f GN | %7.2f kN/m | %6.1f min    | %5.1f min | %5.2f MN/m | %5.2f MN/m | %10.3e                 | %10.3e   | %s"
      % (s["day"], s["alt"], -s["vc"], -s["vs"], s["T0"]/1e9, s["p0"]/1e3, 1/lam.real/60, math.log(2)/lam.real/60, abs(s["M"]*lam**2)/1e6, 0.5*s["n2"]*s["M"]/1e6, lhs, rhs, "yes" if lhs > rhs else "no"))
P("  (Speeds are in the direction the cable moves, retrograde.  The casing passes zero speed against the stars near day 320 and ends turning with the Earth.)")
P("  The even-hoop formula gives %.2f MN/m at the build radius.  The model gives %.2f MN/m there, %.1f times as much, for round 27's reason: the ring is not rigid, and mass gathers on the near side." % (D[0]["hoop"]/1e6, D[0]["F_per_m"]/1e6, D[0]["F_per_m"]/D[0]["hoop"]))
P("\n  [LIN] e-fold time of each shape's growth, minutes (casing free along the ring ; in brackets with 1e12 N along its length):")
MS = (1, 2, 3, 4, 8, 64, 1000)
P("  day  | " + " | ".join("shape %-9d" % m for m in MS))
for i in DAYS:
    s = state(i); row = [(growth(m, KB0), growth(m, KB0, ea_s=EA_REF)) for m in MS]; D[i]["growth"] = row
    P("  %4.0f | " % s["day"] + " | ".join("%s (%s)" % (tmin(a_), tmin(b_).strip()) for a_, b_ in row))
first = {}
for m in (1, 2, 3, 4, 8, 64, 1000):
    for i in range(len(ROWS)):
        state(i)
        if growth(m, KB0) > 1e-7: first[m] = float(ROWS[i]["day"]); break
P("  The day each shape first grows: " + ", ".join("shape %d: day %.0f" % (m, d) for m, d in first.items()) + ".  Every shape grows from the day the loop is closed.")
s0 = state(0); per = {}
for m in (1, 2, 4, 8):
    w, _ = eig(m, KB0); per[m] = sorted(set(round(2*math.pi/abs(x.imag + m*g["OM_S"])/60, 1) for x in w if abs(x.real) < 1e-9 and 1e-6 < abs(x.imag + m*g["OM_S"]) < 0.05))
P("  Day 0, periods of the motions that do not grow, seen from the casing: " + " ; ".join("shape %d: %s min" % (m, ", ".join("%.1f" % p for p in v)) for m, v in per.items()))
P("""  Why the closed loop grows before there is any tension or any speed between cable and casing.  It is not round 27's short-shape cause (the test above is 0 against 0 on day 0).
  It is gravity alone: each stretch of the ring lies along its orbit, the attitude of D1, and the ring's stiffness along its length ties neighboring stretches together so that
  a ripple cannot simply drift apart as free satellites would.  The short shapes approach the stiff rod's rate, exp(t sqrt(3) n): %.1f minutes.  [LIN]
  From about day 20 the short-shape cause of round 27 takes over for the shortest shapes and they grow faster than gravity alone would make them.""" % (1/math.sqrt(3*s0["n2"])/60))
# SIM check at two states
z0 = np.array([1, 1j, 1, 1j, 0, 0, 0, 0], complex); chk = {}
P("\n  [SIM against LIN] the whole ring 1 m off-center as a plain shift, 49 masses ; shift of the casing's circle after 50 minutes:")
for i in (0, 120):
    s = state(i); S = Sim(49, KB0); S.set_shapes({1: z0}); ts, X, _ = S.run(3000.0, 3000.0); Lz = lin_traj(1, z0, ts, KB0)
    chk[i] = (abs(cen(X[1][-1])[1]), abs(cen(Lz[-1])[1])); P("     day %3.0f: SIM %.3f m, LIN %.3f m" % (s["day"], chk[i][0], chk[i][1]))
amp = {m: np.array([1, 0, 1, 0, 0, 0, 0, 0], complex) for m in (2, 4, 8)}; state(0); S = Sim(99, KB0); S.set_shapes(amp); ts, X, _ = S.run(1500.0, 1500.0, ms_=(2, 4, 8))
e_ = {m: float(np.abs(X[m][-1] - lin_traj(m, amp[m], ts, KB0)[-1, :4]).max()/np.abs(X[m][-1]).max()) for m in (2, 4, 8)}
P("     day 0, shapes 2, 4 and 8 started at 1 m, 99 masses, after 25 minutes: SIM differs from LIN by " + ", ".join("%.2f %%" % (100*v) for v in e_.values()) + " of the amplitude.")
OUT["D"] = dict(states={str(k): {kk: vv for kk, vv in v.items()} for k, v in D.items()}, first_day=first, periods_day0=per, sim_check={str(k): v for k, v in chk.items()}, sim_shapes=e_)

# =====================================================================================================================
P("\n" + "#"*118 + "\nPART E.  What pushes on the ring, and what it takes to hold it\n" + "#"*118)
P("\nE1. The standing loads\n" + "="*118)
import pymsis, warnings
warnings.filterwarnings("ignore")
def msis(alt_km, F):
    """NRLMSIS 2.1 through pymsis, as altitude_trade.py uses it: density around the equator at 24 local times, equinox."""
    lons = np.arange(0.0, 360.0, 15.0); o = pymsis.calculate(np.array([np.datetime64("2020-03-21T12:00")]), lons, np.array([0.0]), np.array([alt_km]), F, F, [[15]*7])
    return np.squeeze(o)[..., 0]
CD = 2.2; WID = 10.0
P("  Drag.  Atmosphere: NRLMSIS 2.1 through pymsis, the one altitude_trade.py uses, at the equator, F10.7 = 135 (the solar-cycle mean) and 230 (solar maximum).")
P("  [ASSUMED] drag coefficient %.1f on the casing's %.0f m width (lim_config.CASING_WIDTH).  The air turns with the Earth ; the casing starts retrograde, so it meets the air at more than orbital speed." % (CD, WID))
P("  day  | altitude | speed through the air | density, mean (F 135 ; 230) | drag for each meter | on the whole ring, along it | part that differs between the day and night sides: net push on the ring")
E1 = {}
for i in DAYS:
    s = state(i); vair = s["vs"] - OM_E*s["a"]; row = {}
    for F in (135.0, 230.0):
        rho = msis(s["alt"], F); f = 0.5*rho*vair**2*CD*WID; c1 = abs((f*np.exp(-1j*np.radians(np.arange(0, 360, 15.0)))).mean())*2
        row[F] = dict(rho=float(rho.mean()), f=float(f.mean()), total=float(f.mean()*s["L"]), net=float(c1*s["L"]/2))
    E1[i] = dict(vair=vair, **{str(k): v for k, v in row.items()})
    P("  %4.0f | %6.1f km | %8.1f m/s          | %.2e ; %.2e kg/m3  | %.2e ; %.2e N/m | %7.3f ; %7.3f MN        | %7.4f ; %7.4f MN"
      % (s["day"], s["alt"], abs(vair), row[135.0]["rho"], row[230.0]["rho"], row[135.0]["f"], row[230.0]["f"], row[135.0]["total"]/1e6, row[230.0]["total"]/1e6, row[135.0]["net"]/1e6, row[230.0]["net"]/1e6))
P("  The drag acts along the ring and mostly cancels as a push on the ring's center.  It is a brake on the casing, which the LIMs are slowing anyway.  The day-night part pushes the center, steadily toward one side of the Sun's direction.")
# uneven field
Cc = {}; Sc = {}; GM_E = A_E = None
with gzip.open(os.path.join(ROOT, "data", "egm2008_to_degree_360.gfc.gz"), "rt", encoding="utf-8") as fh:
    for l in fh:
        p = l.split()
        if not p: continue
        if p[0] == "earth_gravity_constant": GM_E = float(p[1])
        elif p[0] == "radius": A_E = float(p[1])
        elif p[0] == "gfc" and int(p[2]) in (1, 2) and int(p[1]) <= 60: Cc[(int(p[1]), int(p[2]))] = float(p[3].replace("d", "e").replace("D", "e")); Sc[(int(p[1]), int(p[2]))] = float(p[4].replace("d", "e").replace("D", "e"))
def pbar(nmax, mmax=2):
    Pm = np.zeros((nmax + 2, nmax + 2)); Pm[0, 0] = 1.0; Pm[1, 1] = math.sqrt(3.0)
    for n in range(2, nmax + 1): Pm[n, n] = math.sqrt((2*n + 1)/(2.0*n))*Pm[n - 1, n - 1]
    for m in range(0, mmax + 1):
        for n in range(m + 1, nmax + 1):
            bb = math.sqrt(((n - 1.0)**2 - m*m)/(4.0*(n - 1)**2 - 1)) if n - 1 > m else 0.0; Pm[n, m] = math.sqrt((4.0*n*n - 1)/(n*n - m*m))*(-bb*(Pm[n - 2, m] if n >= 2 else 0.0))
    return Pm
P0 = pbar(60)
def field(a, m):
    Gr = Ge = 0j
    for n in range(max(2, m), 61):
        f = (GM_E/a**2)*(A_E/a)**n; Gr += -(n + 1)*f*P0[n, m]*(Cc[(n, m)] - 1j*Sc[(n, m)]); Ge += f*P0[n, m]*m*(Sc[(n, m)] + 1j*Cc[(n, m)])
    return Gr, Ge
def forced(m, Gr, Ge, lf, **kw):
    M, C, K = mats(m, KB0, **kw); return np.linalg.solve(M*lf*lf + C*lf + K, np.array([MU_C*Gr, MU_C*Ge, MU_S*Gr, MU_S*Ge]))
state(len(ROWS) - 1); Gr, Ge = field(g["a"], 1); chk_F = math.hypot((Gr.real + Ge.imag)/2, (-Gr.imag + Ge.real)/2)*g["M_RING"]
P("\n  The Earth's uneven field (EGM2008, the terms with one wave around the equator, to degree 60).  Check at the finished ring: %.1f MN (round 26: 182.6)." % (chk_F/1e6))
P("  Before the casing turns with the Earth the ring sweeps through the field, so the push is not a standing one: seen from the ring it goes round once for each turn the ring makes against the ground.")
P("  [LIN] the steady answer of the ring to that push (it is not a place of rest: the ring is unstable in every state):")
P("  day  | net push on the ring | for each meter (mean size) | it goes round the ring every | the casing's circle is carried round a circle of radius")
GMM = 4.9028e12; DM = 3.844e8; GMS = 1.32712e20; DS = 1.496e11
for i in DAYS:
    s = state(i); Gr, Ge = field(s["a"], 1); F = math.hypot((Gr.real + Ge.imag)/2, (-Gr.imag + Ge.real)/2)*s["M"]; x = forced(1, Gr, Ge, -1j*OM_E); rel = abs(g["OM_S"] - OM_E)
    E1[i].update(field_MN=F/1e6, field_resp=abs(cen(x)[1]))
    P("  %4.0f | %7.1f MN           | %6.3f N/m                  | %s | %8.1f m" % (s["day"], F/1e6, F/s["L"], ("%6.2f h" % (2*math.pi/rel/3600)) if rel > 1e-7 else "it stands still", abs(cen(x)[1])))
P("\n  The Moon and the Sun.  Their pull differs across the ring, which squeezes it into an oval (shape 2) and puts no net push on a centered ring.  [from a formula, the tide of a body in the ring's plane]")
P("  body | squeeze for each meter of ring, (3/2)(GM/d^3) a (m_cable + m_casing) | [LIN] the oval it presses into the ring, day 0 ; finished ring")
for nm, GMb, db in (("Moon", GMM, DM), ("Sun", GMS, DS)):
    out = []
    for i in (0, len(ROWS) - 1):
        s = state(i); ga = 1.5*GMb/db**3*s["a"]; x = forced(2, ga, 1j*ga, 0.0); out.append((ga*MU, abs(x[2])))
    E1[nm] = out; P("  %-4s | %.3f N/m                                                         | %.0f m ; %.0f m" % (nm, out[0][0], out[0][1], out[1][1]))
P("  (GM and distance: Moon 4.9028e12 m3/s2, 3.844e8 m ; Sun 1.32712e20, 1.496e11 m.  Standard values, typed in.)  These ovals are balances that nothing holds, like round 27's A5.")
OUT["E1"] = {str(k): v for k, v in E1.items()}

# ---------------------------------------------------------------------------------------------------------------------
P("\n" + "="*118 + "\nE2. Thrusters on the casing\n" + "="*118)
def s_min(m, K, radial=False, **kw):
    """Round 27's 'steady in every case' test, in the casing's own turning frame: the thrusters ride on the casing."""
    M, C, Km = mats(m, KB0, kap_v=K/g["LR"], kap_x=0.0 if radial else K/g["LR"], **kw); lf = -1j*m*g["OM_S"]; S_ = M*lf*lf + C*lf + Km
    S_ = (S_ + S_.conj().T)/2; d = np.sqrt(np.abs(np.diag(S_))); return np.linalg.eigvalsh(S_/np.outer(d, d)).min()
def thr(f, lo=1e3, hi=1e14):
    if not f(hi): return float("inf")
    for _ in range(50):
        mid = math.sqrt(lo*hi)
        if f(mid): hi = mid
        else: lo = mid
    return hi
P("""  The hold is thrusters on the casing that push back in proportion to how far the casing under them has moved from its place, outward and along the ring, as round 27's lines did.
  K is that stiffness over the whole ring.  The threshold is round 27's 'steady in every case' one, and the hold is set at twice it [ASSUMED].  Thrust in use = K x (how far the ring is off).
  [LIN] threshold for the shift, and for the higher shapes for comparison:""")
P("  day  | shift (shape 1) | radial thrusters only, casing 1e12 N | shape 2     | shape 4     | shape 8     | hold used below, 2 x the shift's threshold")
E2 = {}
for i in DAYS:
    s = state(i); k1 = thr(lambda K: s_min(1, K) > 0); kr = thr(lambda K: s_min(1, K, True, ea_s=EA_REF) > 0); kk = [thr(lambda K: s_min(m, K) > 0) for m in (2, 4, 8)]
    E2[i] = dict(K1=k1, K1_radial=kr, K2=kk[0], K4=kk[1], K8=kk[2], Khold=2*k1, L=s["L"], day=s["day"])
    P("  %4.0f | %7.2f MN/m    | %7.2f MN/m                           | %7.1f MN/m | %7.1f MN/m | %7.1f MN/m | %7.2f MN/m" % (s["day"], k1/1e6, kr/1e6, kk[0]/1e6, kk[1]/1e6, kk[2]/1e6, 2*k1/1e6))
P("  Thrusters sized for the shift do nothing for the other shapes: each needs its own, larger stiffness, rising roughly as the square of the shape's number.  The figures below are for the shift only.")
Kb = max(v["Khold"] for v in E2.values()); K0 = E2[0]["Khold"]; L0 = E2[0]["L"]; TDEP = SUMM["t_end_days"]
P("\n  The thrust in a form that does not depend on the thruster.  Hold of the shift, K = %.1f MN/m at the build orbit (day 0) and at most %.1f MN/m during the deployment." % (K0/1e6, Kb/1e6))
P("  [ASSUMED, an upper figure] the thrust is taken as on all the time at K x (the distance held within).  What the thrusters really use depends on how hard the ring is disturbed, which was not worked out.")
P("  held within | thrust in use (day 0) | for each meter of ring | for each LIM site (%d sites) | impulse in a day | over the %.0f days of the deployment (at the largest K)" % (N_SITES, TDEP))
REQ = {}
for d in (1.0, 10.0, 100.0):
    F = K0*d; Fb = Kb*d; REQ[d] = dict(F=F, per_m=F/L0, per_site=F/N_SITES, imp_day=F*86400, imp_dep=Fb*86400*TDEP, F_dep=Fb)
    P("  %5.0f m     | %8.1f MN           | %7.3f N/m              | %8.1f N                      | %.3e N s     | %.3e N s" % (d, F/1e6, F/L0, F/N_SITES, F*86400, Fb*86400*TDEP))
P("  The length of the build is not in the brief or the run, so the build is given by the day.")
P("  Carrying the standing loads on top: the day-night drag (up to %.3f MN at solar maximum on day 0) is small beside these.  The uneven field's push (%.0f MN and more) goes round the ring and is not to be carried: the ring is let ride it."
  % (E1[0]["230.0"]["net"]/1e6, E1[0]["field_MN"]))
G0 = 9.80665
THR = [("Hall, NASA-457M v2, full power [NASA/TM-2012-217711, NTRS 20120014613: 46.1 mN/kW, 2,740 s at the top of its range]", 46.1e-3/1e3, 2740*G0, None),
       ("Hall, NASA-457M v2, low power [same report: 76.4 mN/kW, 1,420 s]", 76.4e-3/1e3, 1420*G0, None),
       ("THOR Drive, high-thrust mode, 300 V [manuscript 36.3-36.4: about 26 N/MW, 3,900 s ; x 0.9 whole system]", 26e-6*0.9, None, 2.6e-5),
       ("THOR Drive, high-thrust mode, 2 kV [manuscript 36.3-36.4: about 17 N/MW, 10,100 s ; x 0.9]", 17e-6*0.9, None, 1.0e-5),
       ("THOR Drive, tube mode, 20 kV [manuscript 37.2 Table 37.1: 6.3 N/MW, 32,000 s ; x 0.9]", 6.3e-6*0.9, None, 3.2e-6)]
P("\n  With a thruster's figures.  Power is electrical power to the thrusters ; propellant is xenon for the Hall thruster (the report's abstract does not name it [unverified]) and potassium for the THOR Drive.")
P("  Day 0, the build orbit.  The propellant for the deployment scales as the impulse column above (x %.2f for the larger K)." % (Kb/K0))
E2T = {}
for nm, npw, ve, kps in THR:
    P("  %s" % nm); E2T[nm] = {}
    for d in (1.0, 10.0, 100.0):
        F = REQ[d]["F"]; pw = F/npw; md = F/ve if ve else F*kps; E2T[nm][d] = dict(P_GW=pw/1e9, per_site_kW=pw/N_SITES/1e3, t_day=md*86400/1e3)
        P("     held within %3.0f m: %8.2f GW in all, %9.1f kW at each LIM site ; propellant %9.1f t a day, %.3e t over the deployment" % (d, pw/1e9, pw/N_SITES/1e3, md*86400/1e3, md*86400/1e3*TDEP*Kb/K0))
P("""  Cautions that belong with the THOR Drive figures (from the figures file): none of them is simulated or measured ; the high-thrust mode rests on an unproven millimeter neutralizer spacing ;
  the manuscript gives no mass for a drive, no time for a change of thrust, no running life and nothing on potassium settling on nearby surfaces.
  Paul, not in the manuscript: thrust can change in milliseconds ; the drive's mass is inside the 12,000 kg/m ; its life is enough for the build and deployment ; the potassium matters for the upper atmosphere, not the ring.
  Does the hold need milliseconds?  No.  Round 27 found the hold of the shift stands a delay of about a minute, and the shift's e-fold time is about a quarter of an hour.  Seconds are enough.
  Solar array: the power above is the whole of it.  No area is given: the repository has no figure for array power for each square meter in this service that I could tie to the book.  [not computed]
  A site has 12 MW in the design run.  With thrust on all the time at K x 1 m, the Hall thruster asks 5 to 9 MW at each site and the THOR Drive points 18 to 72 MW, and the propellant is
  thousands of tonnes a day.  That is not a workable hold.  Thrusters are workable only if the ring is kept much closer than 1 m to its balance, so that the thrust in use is a small part
  of K x 1 m: every figure above scales with the distance.  At 1 cm they are a hundredth.  How close the ring can be kept depends on the disturbances and the sensing, which were not modeled.""")
P("\n  Potassium and the atmosphere.  A thruster that pushes the casing outward fires toward the Earth, and its exhaust (38 to 314 km/s at these three points) ends in the upper atmosphere.")
P("  One that pushes inward or along the ring fires away or level, far above the escape velocity (11 km/s), and its exhaust leaves.  [from a formula: straight-line exhaust, no collisions, no magnetic trapping ; ASSUMED]")
P("  With radial thrusters on both sides of the casing, half of the radial thrust is outward on average, so about half of that potassium is fired at the Earth.")
P("  With drives that fire away from the Earth only: the hold pushes the high side of the ring inward and leaves the low side alone.  The net push on the ring is half of what the same peak thrust")
P("  gives two-sided, so the peak thrust at a site doubles ; the total thrust and the potassium stay the same.  [from a formula]  It needs the casing to carry load along its length (threshold column above),")
P("  it adds a small steady inward push (mean thrust / pi), and it puts a push into shapes 2 and up, which the thrusters do not hold.  Not simulated.")
MET_K = 0.01; MET_ALL = 43.0
P("  Natural fall of meteoric metal for scale: total input 43 +/- 14 t a day, of which potassium ablated into the atmosphere about 0.01 t a day (Carrillo-Sanchez et al., Geophys. Res. Lett. 43, 11979, 2016, Table 1).")
for nm, npw, ve, kps in THR[2:]:
    P("     %s:" % nm.split("[")[0].strip())
    for d in (1.0, 10.0, 100.0):
        down = REQ[d]["F"]*kps*86400/1e3*0.25
        E2T[nm][d]["K_down_t_day"] = down
        P("        held within %3.0f m, two-sided, a quarter of all thrust outward [ASSUMED: half the thrust radial, half of that outward]: %8.2f t of potassium a day toward the Earth, %.0f times the natural potassium, %.2f of all meteoric input"
          % (d, down, down/MET_K, down/MET_ALL))
P("  With thrust on all the time as assumed, even the 1 m hold fires more potassium at the atmosphere than meteors bring.  Firing away from the Earth only brings that to zero in this picture.")
OUT["E2"] = dict(thresholds={str(k): v for k, v in E2.items()}, req={str(k): v for k, v in REQ.items()}, thrusters={k: {str(kk): vv for kk, vv in v.items()} for k, v in E2T.items()})

# ---------------------------------------------------------------------------------------------------------------------
P("\n" + "="*118 + "\nE3. A hold with no propellant: the LIMs and the expansion joints\n" + "="*118)
P("""  The LIMs push the cable one way along the ring and the casing the other, so they cannot push the ring as a whole.  They can move mass along it, and gravity then acts differently.
  Test [LIN]: a LIM push that varies around the ring as shape 1 (f newtons for each meter on the cable, -f on the casing), and an expansion-joint action (a pull N in the casing along
  its length that varies as shape 1).  First whether the growing motion of the shift can be reached at all by each (if the growing motion does not feel the push, no rule can use it).
  Then a rule built by the standard least-cost method (LQR) that uses every position and speed of shape 1, to see that it holds and what push it asks after the ring is let go 1 m off-center.
  [ASSUMED] the rule knows the whole state of shape 1 exactly and acts with no delay.  That is the best case.""")
def inputs(m):
    a = g["a"]; b1 = np.array([0, 1, 0, -1], complex); b2 = np.array([0, 0, -1/a, 1j*m/a], complex); return b1, b2
def hold_test(m, b, eas, r_w):
    M, C, K = mats(m, KB0, ea_s=eas); A = np.block([[np.zeros((4, 4)), np.eye(4)], [-np.linalg.solve(M, K), -np.linalg.solve(M, C)]]); B = np.zeros((8, 1), complex); B[4:, 0] = np.linalg.solve(M, b)
    w, Vl = np.linalg.eig(A.conj().T); k = np.argmax(w.real); reach = abs(Vl[:, k].conj() @ B[:, 0])/(np.linalg.norm(Vl[:, k])*np.linalg.norm(B))
    Q = np.eye(8, dtype=complex); Q[4:, 4:] *= 1e6; Rm = np.array([[r_w]], complex)
    try:
        X = sl.solve_continuous_are(A, B, Q, Rm); Kf = (B.conj().T @ X)/r_w; Acl = A - B @ Kf; wc, Vc = np.linalg.eig(Acl)
        z0_ = np.array([1, 1j, 1, 1j, 0, 0, 0, 0], complex); c = np.linalg.solve(Vc, z0_); tt = np.linspace(0, 40000, 2001); u = np.array([abs((Kf @ ((Vc*np.exp(wc*t)) @ c))[0]) for t in tt])
        dd = np.array([abs(cen((Vc*np.exp(wc*t)) @ c)[1]) for t in tt])
        return reach, float(wc.real.max()), float(u.max()), float(dd.max())
    except Exception as ex:
        return reach, float("nan"), float("nan"), float("nan")
P("  day  | LIM thrust the run has, for each meter | LIM push: reaches the growing motion? | holds? slowest motion dies in | largest push after 1 m let go | ring's largest shift | joints (casing 1e12 N): reaches? | holds? | largest pull")
E3 = {}
for i in (0, 20, 120, 240, len(ROWS) - 1):
    s = state(i); b1, b2 = inputs(1); best = None
    for r_w in (1e-2, 1e0, 1e2):
        o = hold_test(1, b1, 0.0, r_w)
        if o[1] < 0 and (best is None or o[2] < best[2]): best = o
    bj = None
    for r_w in (1e-12, 1e-10, 1e-8):
        o = hold_test(1, b2, EA_REF, r_w)
        if o[1] < 0 and (bj is None or o[2] < bj[2]): bj = o
    reach1 = hold_test(1, b1, 0.0, 1.0)[0]; reach2 = hold_test(1, b2, EA_REF, 1e-10)[0]
    E3[i] = dict(day=s["day"], lim_have=s["lim_MN"]*1e6/s["L"], reach_lim=reach1, lim=best, reach_joint=reach2, joint=bj)
    P("  %4.0f | %7.3f N/m                            | %s (%.1e)                        | %s | %s | %s | %s (%.1e)                    | %s | %s"
      % (s["day"], s["lim_MN"]*1e6/s["L"], "yes" if reach1 > 1e-6 else "no ", reach1, ("yes, %6.1f h" % (-1/best[1]/3600)) if best else "no rule found     ", ("%8.3f N/m" % best[2]) if best else "    -     ",
         ("%6.2f m" % best[3]) if best else "   -   ", "yes" if reach2 > 1e-6 else "no ", reach2, "yes" if bj else "no rule found", ("%.2f MN" % (bj[2]/1e6)) if bj else "-"))
P("""  Reading the table.  'LIM thrust the run has' is the thrust the design run is using that day to slow the casing, spread along the ring ; on day 0 the LIMs are idle and all of a site's
  12 MW is free, but at zero speed between cable and casing the thrust a LIM can give is set by its current, not its power, and the repository's figure for that was not looked up.  [not computed]
  The push asked is for a 1 m release and scales with it.
  The same rule was not tested with a delay, with partial knowledge of the state, on any shape but the shift, or in SIM.  It shows that the route is open, not that it is a design.""")
OUT["E3"] = {str(k): v for k, v in E3.items()}

# ---------------------------------------------------------------------------------------------------------------------
P("\n" + "="*118 + "\nE4. The mass driver's sleds as the movers of mass\n" + "="*118)
s = state(0); a0 = s["a"]; v0 = -s["vs"]; n0 = math.sqrt(s["n2"]); MS_E = 5.25e6; w = 100.0
pull = MS_E*((v0 + w)**2 - v0**2)/a0
P("""  [from a formula ; not simulated]  Before the deployment the casing is in orbit, so a sled at rest on it weighs nothing.  A sled driven ahead at w presses outward on the casing with
  m ((v + w)^2 - v^2) / a, about 2 m v w / a: for the empty %.0f t sled at %.0f m/s, %.2f MN (the book session's 1.2 MN).  One driven back presses inward by the same.
  But the casing itself goes round the Earth every %.1f minutes, and the sled with it.  A sled that keeps one speed pushes outward in every direction in turn and moves the ring's center nowhere.
  To push the ring one way, a sled has to run fast on one side of the Earth and slow on the other, every orbit.  With N sleds spread evenly, each changing its speed by +/- w once an orbit,
  the mean push on the ring is N m v w / a (half of each sled's peak pull)."""
  % (MS_E/1e3, w, pull/1e6, 2*math.pi/n0/60))
P("  held within | push needed (E2, day 0) | sleds of %.0f t at +/- %.0f m/s | each sled's speed change needs | LSM power at the peak, each sled | the sled's push along the casing" % (MS_E/1e3, w))
E4 = {}
for d in (1.0, 10.0, 100.0):
    F = REQ[d]["F"]; N = F/(MS_E*v0*w/a0); acc = w*n0; E4[d] = dict(N=N, acc=acc, F_lsm=MS_E*acc, P_peak=MS_E*acc*w/2)
    P("  %5.0f m     | %8.1f MN             | %8.0f                        | %.3f m/s2, %.2f MN            | %6.1f MW                         | %.2f MN each way, once an orbit" % (d, F/1e6, N, acc, MS_E*acc/1e6, MS_E*acc*w/2/1e6, MS_E*acc/1e6))
P("""  What it does on the way.  Each sled's outward pull is a moving point load on the casing and through the bearing on the cable (%.2f MN, where the bearing carries nothing else before the
  deployment).  Each speed change pushes the casing along the ring with %.2f MN, back and forth.  Both are forces inside the ring: like the LIMs of E3, the sleds move mass and momentum around
  the ring and leave the pushing to gravity.  So E3's finding applies in kind (the route is open), and the numbers above are a size, not a tested hold.
  Through the deployment the casing slows and a sled at rest on it weighs more each day: on day 120 (casing at %.0f m/s) %.1f MN for the empty sled, at the finished ring %.1f MN.
  A resting sled is then a standing load to place, not a control: to change the push the sled has to change its place around the ring, which takes hours at 100 m/s."""
  % (pull/1e6, MS_E*w*n0/1e6, -D[120]["vs"], MS_E*(GM/D[120]["a"]**2 - D[120]["vs"]**2/D[120]["a"])/1e6, MS_E*(GM/R.R_ORBIT**2 - R.V_GROUND_SYNC**2/R.R_ORBIT)/1e6))
OUT["E4"] = dict(pull_MN=pull/1e6, rows={str(k): v for k, v in E4.items()})

P("""
E6. Which of these the build and the deployment need
  - Is it an issue during the build?  Yes, from the day the loop is closed, and for an arc before that.  The shift doubles about every 12 minutes at the build orbit [LIN, SIM], and every other
    shape grows as well, from gravity alone.
  - Thrusters on the casing can hold the shift in the equations.  The size is %.0f MN of thrust for each meter the ring is off its balance at the build orbit, %.2f N for each meter of ring.
    Used at that level all the time it is not workable (E2) ; it is workable only as a fine trim about the balance.  Thrusters do not hold the other shapes.
  - The LIMs can reach the shift's growing motion in the equations, with no propellant.  That was shown in the best case only.
  - The sleds are the same kind of hold as the LIMs, slower and with large moving loads.
  - Nothing at all is not an answer in this model: a 1 m shift is kilometers within three hours.
  - For the finished ring: thrusters on the casing would hold the shift there too (threshold column, last row), and round 27's reaction lines would not be needed for that.  None of these holds the short shapes.
What the model leaves out, beyond round 27's list: the arcs before closure, the casing's and cable's stiffness in bending (round 28), the size of real disturbances, the LIM's thrust limit at rest,
any delay or sensing error in E3, the sleds' moving loads in SIM, and the way the exhaust really travels (collisions, the Earth's magnetic field).""" % (K0/1e6, K0/L0))
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return float(o)
    if isinstance(o, complex): return [o.real, o.imag]
    return o
P("\nRun time %.0f s." % (time.time() - T_START))
json.dump(clean(OUT), open(os.path.join(LOG_DIR, "round27b_build_and_deployment.json"), "w", encoding="utf-8"), indent=1)
open(os.path.join(LOG_DIR, "round27b_build_and_deployment.txt"), "w", encoding="utf-8").write(_buf.getvalue())
