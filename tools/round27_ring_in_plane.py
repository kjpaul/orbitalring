#!/usr/bin/env python3
"""Round 27: the ring in its own plane, simulated in time.

Brief: Vol_III/Claude_Code_instructions_round27_ring_in_its_plane_2026-12-08.md.  Report: docs/round27_ring_in_its_plane_2026-12.md.
No default is changed and nothing is written outside runs/round27_logs/.

Two models of the same physics, made separately so that one can check the other:
  LIN  a formula: the equations of small motions of the cable and the casing, one shape (m waves around the ring) at a time.  [from a formula]
  SIM  a time simulation: lumped masses in the plane of the equator, the full (not linearized) forces.                       [simulated]
Every table says which of the two it comes from.  Numbers that the book does not give are named as assumptions and swept.

Run:  python tools/round27_ring_in_plane.py            (about 2 minutes ; --quick for a shorter run)
"""
import ast, gzip, io, json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import numpy as np
from scipy.optimize import brentq, root
import ring_altitude as R

T_START = time.time()
LOG_DIR = os.path.join(ROOT, "runs", "round27_logs"); os.makedirs(LOG_DIR, exist_ok=True)
_buf = io.StringIO()
def P(s=""):
    print(s); _buf.write(s + "\n"); sys.stdout.flush()
OUT = {}
def jl(*p): return json.load(open(os.path.join(ROOT, "runs", *p), encoding="utf-8"))
QUICK = "--quick" in sys.argv

# ---------------------------------------------------------------------------------------------------------------------
# the ring, from ring_altitude.py (no default changed)
GM = R.GM; a = R.R_ORBIT; LR = R.L_RING
MU_C = R.M_CABLE_M; MU_S = R.M_LOAD_M
V_C = -R.V_CABLE                    # retrograde, m/s in the inertial frame
V_S = R.V_GROUND_SYNC               # the casing turns with the Earth
OM_C = V_C/a; OM_S = V_S/a; OM_E = R.OMEGA_SIDEREAL
EA_C = R.E_CNT*R.CABLE_AREA         # 500 GPa on the structural 54.64 m2
G_A = GM/a**2
M_RING = (MU_C + MU_S)*LR
L26 = jl("round26_logs", "round26_no_vertical_lines.json"); L24 = jl("round24_logs", "round24_layout_f.json")
Y24 = next(y for y in L24["layouts"] if y["key"] == "F2-100")
N_LINES = Y24["n_react_lines"]; S_F2 = Y24["s"]; KX_LINE = Y24["k_line"]
KV_LINE = L26["B2"]["k_v_line"]; V_LINE = L26["B2"]["V_line"]; GUIDE = L26["B2"]["guide"]
K_GRAV26 = 0.5*GM/a**3*M_RING       # the rigid hoop about a point mass (round 26 printed 2.900 MN/m with the Earth's flattening in it)

def balance(mu_s=MU_S, q0=0.0):
    """The standing loads.  p0: what the bearing passes, N for each meter.  T0: the cable's tension from its own balance at the book's speed."""
    p0 = mu_s*(G_A - OM_S**2*a) + q0
    return p0, a*(MU_C*(OM_C**2*a - G_A) - p0)

# =====================================================================================================================
# LIN.  Small motions, one shape at a time.
# A point of a body stands at the angle phi around the ring.  u is its move outward and w its move along the ring (toward the east), each written as
# Re( U exp(i m phi) ), with the angle phi fixed in space.  D = d/dt + i m Omega is the time rate following the body, which turns at Omega.
#   mu ( D2 u - 2 Omega D w - Omega2 u ) = mu (2 g / a) u - EA (u + w') / a2 + T (u'' - w') / a2 + (bearing) + (lines)
#   mu ( D2 w + 2 Omega D u - Omega2 w ) = - mu (g / a) w + EA (u' + w'') / a2 + T (u' - w) / a2 + (bearing) + (lines)
# The bearing pulls the cable inward and the casing outward with p0 + k_b (gap change), along the normal of the ring's own curve, and passes nothing along the ring.
# The lines act on the casing only: kap_v u outward stiffness, kap_x w along the ring, and their standing pull q0 that turns with the direction to the Earth's center.
def mats(m, kb, ea_s=0.0, kap_v=0.0, kap_x=0.0, q0=0.0, mu_s=MU_S, ea_c=None, dv=0.0, dx=0.0):
    p0, T0 = balance(mu_s, q0)
    if ea_c is None: ea_c = EA_C + T0      # the stretched cable's stiffness for a further stretch: T = EA (l / l_rest - 1), so dT = (EA + T) dl / l
    M = np.zeros((4, 4), complex); C = np.zeros((4, 4), complex); K = np.zeros((4, 4), complex); im = 1j*m
    for b, (mu, Om, ea, T, sg) in enumerate(((MU_C, OM_C, ea_c, T0, -1.0), (mu_s, OM_S, ea_s, 0.0, 1.0))):
        r = 2*b; t = r + 1; d0 = im*Om
        M[r, r] = mu; C[r, r] = 2*mu*d0; K[r, r] = mu*(d0*d0 - Om**2 - 2*G_A/a) + ea/a**2 + T*m*m/a**2
        C[r, t] = -2*mu*Om; K[r, t] = -2*mu*Om*d0 + (ea + T)*im/a**2 - sg*p0*im/a
        M[t, t] = mu; C[t, t] = 2*mu*d0; K[t, t] = mu*(d0*d0 - Om**2 + G_A/a) + ea*m*m/a**2 + T/a**2 - sg*p0/a
        C[t, r] = 2*mu*Om; K[t, r] = 2*mu*Om*d0 - (ea + T)*im/a**2 + sg*p0*im/a
    K[0, 0] += kb; K[0, 2] -= kb; K[2, 2] += kb; K[2, 0] -= kb
    K[2, 2] += kap_v; K[3, 3] += kap_x + q0/a
    d0 = 1j*m*OM_S; C[2, 2] += dv; K[2, 2] += dv*d0; C[3, 3] += dx; K[3, 3] += dx*d0      # damping that acts on the casing's speed past the turning Earth
    return M, C, K
def amat(m, kb, **kw):
    M, C, K = mats(m, kb, **kw)
    return np.block([[np.zeros((4, 4)), np.eye(4)], [-np.linalg.solve(M, K), -np.linalg.solve(M, C)]])
def eig(m, kb, **kw):
    w, V = np.linalg.eig(amat(m, kb, **kw)); o = np.argsort(-w.real); return w[o], V[:, o]
def growth(m, kb, **kw): return float(eig(m, kb, **kw)[0].real.max())
def lin_traj(m, z0, ts, kb, **kw):
    """The formula's motion from the state z0 = (U_c, W_c, U_s, W_s and their rates)."""
    w, V = np.linalg.eig(amat(m, kb, **kw)); c = np.linalg.solve(V, z0)
    return np.array([(V*np.exp(w*t)) @ c for t in ts])

# =====================================================================================================================
# SIM.  Lumped masses in the plane, complex numbers for positions (x + i y), the Earth's center at 0.
#   cable:   N masses joined by springs (EA over the piece's length), moving at 8,331 m/s
#   casing:  N masses, joined by springs of the swept stiffness ea_s (0 = pieces free to slide along the ring), turning with the Earth
#   bearing: the casing's curve is the smooth (trigonometric) curve through its N masses.  For each cable mass the gap is the casing curve's radius at
#            the cable mass's own direction from the Earth's center, less the cable mass's radius.  The bearing's energy for that cable piece is
#            (L/N)(-p0 gap + k_b gap^2 / 2).  All bearing forces are the slopes of that energy, so they are equal and opposite, they act along the
#            normal of the casing's curve, and they do no work along the ring.
#   gravity: a point mass, on every lumped mass ; the uneven field is an option
#   lines:   on the casing masses, as springs to places fixed to the turning Earth, with the stiffness of round 9's elastic hanging line (round 26's figures)
class Sim:
    def __init__(self, N, kb, ea_s=0.0, kap_v=0.0, kap_x=0.0, q0=0.0, field=None, ctrl=None, dt=0.5, mcut=16):
        assert N % 2 == 1
        self.N = N; self.kb = kb; self.ea_s = ea_s; self.kap_v = kap_v; self.kap_x = kap_x; self.q0 = q0; self.field = field; self.ctrl = ctrl; self.dt = dt
        self.p0, self.T0 = balance(MU_S, q0); self.l = LR/N; self.mc = MU_C*self.l; self.ms = MU_S*self.l
        self.th0 = 2*math.pi*np.arange(N)/N; ch = 2*a*math.sin(math.pi/N)
        Td = self.T0*(math.pi/N)/math.sin(math.pi/N)                 # the polygon's tension that gives the circle's inward pull on each mass
        self.lr_c = ch/(1 + Td/EA_C); self.lr_s = ch
        assert 2*mcut + 3 <= N; self.mcut = mcut; self.k = np.arange(1 - mcut, 2 + mcut); self.Wm = np.exp(-2j*math.pi*np.outer(self.k, np.arange(N))/N)
        self.t = 0.0
        self.zc = a*np.exp(1j*self.th0); self.vc = 1j*OM_C*self.zc; self.zs = self.zc.copy(); self.vs = 1j*OM_S*self.zs
        self.s = np.arange(N).astype(float); self.hist = []; self.Fline = np.zeros(N, complex); self.acc = None
    # ---- start from shapes: amps = {m: z0 (8 complex numbers, as LIN)}
    def set_shapes(self, amps):
        for b, (Om, th) in enumerate(((OM_C, self.th0), (OM_S, self.th0))):
            q = np.zeros(self.N, complex); qd = np.zeros(self.N, complex)
            for m, z in amps.items():
                e = np.exp(1j*m*th); U, W = z[2*b], z[2*b + 1]; Ud, Wd = z[4 + 2*b], z[5 + 2*b]
                DU = Ud + 1j*m*Om*U; DW = Wd + 1j*m*Om*W
                q += (U*e).real + 1j*(W*e).real; qd += (DU*e).real + 1j*(DW*e).real
            rh = np.exp(1j*th); pos = (a + q)*rh; vel = (qd + 1j*Om*(a + q))*rh
            if b == 0: self.zc, self.vc = pos, vel
            else: self.zs, self.vs = pos, vel
        self.acc = None
    def shapes(self, ms_):
        """The amplitudes (U_c, W_c, U_s, W_s) of the shapes ms_, as LIN writes them."""
        out = {}
        for m in ms_:
            x = []
            for z, Om in ((self.zc, OM_C), (self.zs, OM_S)):
                th = self.th0 + Om*self.t; q = z*np.exp(-1j*th) - a; e = np.exp(-1j*m*th)*2/self.N
                x += [(q.real*e).sum(), (q.imag*e).sum()]
            out[m] = np.array(x)
        return out
    def _spr(self, z, ea, lr):
        d = np.roll(z, -1) - z; ln = np.abs(d); f = ea*(ln/lr - 1)*d/ln
        return f - np.roll(f, 1), ea*(ln/lr - 1)
    def _bearing(self):
        N = self.N; Ch = self.Wm @ self.zs/N; kk = 2j*math.pi*self.k/N; s = self.s; Pz = self.zc
        for _ in range(4):
            E = np.exp(np.outer(s, kk)); Cz = E @ Ch; Cp = E @ (kk*Ch)
            s = s - (Pz.conjugate()*Cz).imag/(Pz.conjugate()*Cp).imag
        E = np.exp(np.outer(s, kk)); Cz = E @ Ch; Cp = E @ (kk*Ch); self.s = s
        self.res = float(np.abs((Pz.conjugate()*Cz).imag).max()/a**2)
        rs = np.abs(Cz); rc = np.abs(Pz); gap = rs - rc; ch = Cz/rs; rh = Pz/rc
        Vp = self.l*(-self.p0 + self.kb*gap)
        drs = (ch.conjugate()*Cp).real; cross = (Cz.conjugate()*Cp).imag; rsp = drs*rs*rs/cross      # d(radius of the casing curve) / d(angle)
        Fc = -Vp*(rsp/rc*1j*rh - rh)
        G = -Vp*(ch + drs/(Pz.conjugate()*Cp).imag*(-1j*Pz))
        Fs = np.conjugate((np.conjugate(G) @ E) @ self.Wm)/N
        self.gap = gap
        return Fc, Fs
    def _grav(self, z):
        r = np.abs(z); g = -GM*z/r**3
        if self.field is not None:
            lam = np.angle(z) - OM_E*self.t; gr = np.zeros(len(z)); ge = np.zeros(len(z))
            for m, (Gr, Ge) in self.field.items():
                e = np.exp(1j*m*lam); gr += (Gr*e).real; ge += (Ge*e).real
            g = g + (gr + 1j*ge)*z/r
        return g
    def forces(self):
        Fc, Fs = self._bearing()
        f, self.ten = self._spr(self.zc, EA_C, self.lr_c); Fc = Fc + f + self.mc*self._grav(self.zc)
        Fs = Fs + self.ms*self._grav(self.zs)
        if self.ea_s: Fs = Fs + self._spr(self.zs, self.ea_s, self.lr_s)[0]
        rh = np.exp(1j*(self.th0 + OM_S*self.t)); q = self.zs*rh.conjugate() - a
        Fl = np.zeros(self.N, complex)
        if self.q0: Fl = Fl - self.l*self.q0*self.zs/np.abs(self.zs)
        if self.kap_v or self.kap_x: Fl = Fl - self.l*(self.kap_v*q.real + 1j*self.kap_x*q.imag)*rh
        if self.ctrl:
            c = self.ctrl; qd = (self.vs - 1j*OM_S*a*rh)*rh.conjugate() - 1j*OM_S*q
            self.hist.append((q, qd)); nd = int(round(c["tau"]/(self.dt/2 if c.get("half") else self.dt)))
            qo, qdo = self.hist[max(0, len(self.hist) - 1 - nd)]
            if len(self.hist) > nd + 2: self.hist.pop(0)
            u = -(c["gv"]*(qo.real + c["td"]*qdo.real)) - 1j*c["gx"]*(qo.imag + c["td"]*qdo.imag)
            self.uctl = u; Fl = Fl + self.l*u*rh
        self.Fline = Fl
        return Fc/self.mc, (Fs + Fl)/self.ms
    def step(self):
        dt = self.dt
        if self.acc is None: self.acc = self.forces()
        ac, as_ = self.acc
        self.vc = self.vc + 0.5*dt*ac; self.vs = self.vs + 0.5*dt*as_
        self.zc = self.zc + dt*self.vc; self.zs = self.zs + dt*self.vs; self.t += dt
        self.acc = self.forces(); ac, as_ = self.acc
        self.vc = self.vc + 0.5*dt*ac; self.vs = self.vs + 0.5*dt*as_
    def energy(self):
        ke = 0.5*self.mc*(np.abs(self.vc)**2).sum() + 0.5*self.ms*(np.abs(self.vs)**2).sum()
        pg = -GM*(self.mc/np.abs(self.zc)).sum() - GM*(self.ms/np.abs(self.zs)).sum()
        d = np.abs(np.roll(self.zc, -1) - self.zc); ps = (0.5*EA_C*self.lr_c*(d/self.lr_c - 1)**2).sum()
        if self.ea_s:
            d = np.abs(np.roll(self.zs, -1) - self.zs); ps += (0.5*self.ea_s*self.lr_s*(d/self.lr_s - 1)**2).sum()
        pb = (self.l*(-self.p0*self.gap + 0.5*self.kb*self.gap**2)).sum()
        return ke + pg + ps + pb
    def run(self, T, every, ms_=(1,), extra=None):
        ts = []; X = {m: [] for m in ms_}; ex = []; n = int(round(T/self.dt)); ev = int(round(every/self.dt))
        for i in range(n + 1):
            if i % ev == 0:
                ts.append(self.t); sh = self.shapes(ms_)
                for m in ms_: X[m].append(sh[m])
                if extra: ex.append(extra(self))
            if i < n: self.step()
        return np.array(ts), {m: np.array(v) for m, v in X.items()}, ex


# =====================================================================================================================
# helpers for the tables
KB0 = 1.0e3                               # [ASSUMED, swept] the bearing's stiffness used where one figure is needed, N/m for each meter of gap and each meter of ring
EAS = (0.0, 1e10, 1e11, 1e12, 1e13)       # [ASSUMED, swept] the casing's stiffness along its own length, N.  0 = pieces free to slide along the ring.
def cen(x): return (x[0] - 1j*x[1])/2, (x[2] - 1j*x[3])/2          # the part of shape 1 that is a plain shift of the circle: cable, casing
def strch(x): return (x[0] + 1j*x[1])/2, (x[2] + 1j*x[3])/2        # the other part of shape 1: mass moved along the ring toward one side
def modes(m, kb, **kw):
    """Growth and the periods of the motions that do not grow, as seen from the turning Earth.  The two motions of the bearing's own spring are left out."""
    w, _ = eig(m, kb, **kw); fast = 0.3*math.sqrt(kb/(MU_C*MU_S/(MU_C + MU_S)))
    slow = [x for x in w if abs(x.imag) < fast] if kb > 1.0 else list(w)
    g = max(x.real for x in w); lam = max(w, key=lambda x: x.real)
    per = sorted(2*math.pi/abs(x.imag + m*OM_E) for x in slow if abs(x.real) < 1e-9 and abs(x.imag + m*OM_E) > 1e-12)
    return dict(growth=g, lam=lam, periods=per, turn=(-lam.imag/m if m else 0.0))
def tmin(g): return "%7.1f" % (1/g/60) if g > 1e-9 else "   none"

P("Round 27.  The ring in its own plane, simulated in time.")
P("=" * 118)
p0, T0 = balance()
P("""The ring: radius %.0f km, length %.0f km.  Cable %.1f kg/m at %.1f m/s retrograde, casing %.0f kg/m at %.1f m/s (turning with the Earth).
The bearing passes %.1f N for each meter (the casing's weight less its small centrifugal relief).  The cable's balance at that speed gives the tension %.2f GN (the book: %.1f GN).
The cable's stiffness: 500 GPa x %.2f m2 = %.4e N on its rest length ; stretched to its working tension, a further stretch meets EA + T = %.4e N.
Gravity is a point mass, GM = %.6e, unless a table says the uneven field is on.
LIN = the formula for small motions, one shape at a time.  SIM = the time simulation with lumped masses.  Shape m = m waves around the ring ; shape 1 holds the plain shift.
[ASSUMED, swept] bearing stiffness k_b: %s N/m2 where one figure is needed.  [ASSUMED, swept] casing stiffness along its length EA_s: 0 where one figure is needed."""
  % (a/1e3, LR/1e3, MU_C, -V_C, MU_S, V_S, p0, T0/1e9, R.CABLE_TENSION/1e9, R.CABLE_AREA, EA_C, EA_C + T0, GM, "%.0e" % KB0))
OUT["ring"] = dict(a=a, L=LR, mu_c=MU_C, mu_s=MU_S, v_c=V_C, v_s=V_S, p0=p0, T0=T0, EA_c=EA_C, KB0=KB0, M_ring=M_RING)

# ---------------------------------------------------------------------------------------------------------------------
P("\n" + "#"*118 + "\nPART A.  Does a shift in the plane grow, and how fast?\n" + "#"*118)
P("\nA0. The two models checked against each other and against round 26\n" + "="*118)
g_rigid = growth(1, 1e6, ea_s=1e19, ea_c=1e19); g26 = math.sqrt(0.5*GM/a**3)
P("  LIN with a cable and a casing that cannot stretch: the shift grows as exp(t / %.1f s).  Round 26's formula for the rigid hoop, sqrt(GM / 2 a3): exp(t / %.1f s).  They agree." % (1/g_rigid, 1/g26))
assert abs(g_rigid/g26 - 1) < 1e-4
m1 = modes(1, KB0); lam1 = m1["lam"]
P("  LIN with the real cable (500 GPa) and a casing free along the ring: exp(t / %.1f s).  The ring is not a rigid hoop, and the difference shows." % (1/m1["growth"]))
z0 = np.array([1, 1j, 1, 1j, 0, 0, 0, 0], complex); A1 = {}
P("\n  SIM against LIN.  Start: the whole ring 1 m off-center toward longitude 0 as a plain shift, every mass keeping its speed.  Printed: how far the casing's circle has shifted, |d_s|, in meters.")
P("  time    | LIN        | SIM 25 masses | SIM 49      | SIM 99      | SIM 49, half the time step | SIM 49, k_b 1e2 | SIM 49, k_b 1e4")
runs = {}
for tag, N, kb, dt, mc_ in (("25", 25, KB0, 0.5, 8), ("49", 49, KB0, 0.5, 16), ("99", 99, KB0, 0.5, 16), ("49h", 49, KB0, 0.25, 16), ("49s", 49, 1e2, 0.5, 16), ("49k", 49, 1e4, 0.1, 16)):
    if QUICK and tag in ("99", "49h", "49k"): continue
    S = Sim(N, kb, dt=dt, mcut=mc_); S.set_shapes({1: z0}); S.forces(); e0 = S.energy(); ts, X, _ = S.run(4500.0, 500.0); runs[tag] = (ts, X[1], (S.energy() - e0)/abs(e0))
ts = runs["49"][0]; Lz = lin_traj(1, z0, ts, KB0)
for i, t in enumerate(ts):
    P("  %5.0f s | %10.4f | %s" % (t, abs(cen(Lz[i])[1]), " | ".join(("%11.4f" % abs(cen(runs[k][1][i])[1])) if k in runs else "     -     " for k in ("25", "49", "99", "49h", "49s", "49k"))))
err = {k: float(np.abs(v[1] - Lz[:, :4]).max()/np.abs(Lz[:, :4]).max()) for k, v in runs.items() if k in ("25", "49", "99")}
P("  Largest difference between SIM and LIN over the run, as a share of the largest amplitude: %s.  It falls by four each time the masses are doubled." % ", ".join("%s masses %.2f %%" % (k, 100*v) for k, v in err.items()))
P("  The energy of SIM changed by %.1e of itself over the 49-mass run (it should not change at all)." % runs["49"][2])
P("  The bearing in SIM carries the shapes up to 16 waves.  With all shapes carried, the run is swamped within 15 minutes by the shortest shapes the masses can hold ; see A3.")
A1["err"] = err

P("\n" + "="*118 + "\nA1. The whole ring 1 m off-center: does the shift grow, and how fast?\n" + "="*118)
d_ = np.array([abs(cen(x)[1]) for x in runs["49"][1]]); fit = float(np.log(d_[-1]/d_[-4])/(ts[-1] - ts[-4])); dl_ = np.array([abs(cen(x)[1]) for x in Lz]); fitl = float(np.log(dl_[-1]/dl_[-4])/(ts[-1] - ts[-4]))
at = lambda t: abs(cen(lin_traj(1, z0, [t], KB0)[0])[1])
P("  Yes.  [LIN] The growing motion of shape 1 grows as exp(t / %.0f s): e-fold %.1f minutes, doubling every %.1f minutes.  Round 26's rigid hoop: doubling every %.1f minutes." % (1/m1["growth"], 1/m1["growth"]/60, math.log(2)/m1["growth"]/60, math.log(2)/g26/60))
P("  [SIM, 49 masses] From 3,000 s to 4,500 s the casing's shift grew as exp(t / %.0f s) ; LIN over the same stretch: exp(t / %.0f s).  (The start is a mix of motions, so the pure rate is not reached yet.)" % (1/fit, 1/fitl))
P("  A plain 1 m shift released at rest does little for the first half hour, while the growing motion builds out of the mix, and then runs away:")
P("     [LIN] 30 min: %.1f m ; 1 h: %.1f m ; 2 h: %.0f m ; 3 h: %.0f m ; 4 h: %.1f km.    [SIM] 75 min: %.1f m (LIN %.1f m)." % (at(1800.0), at(3600.0), at(7200.0), at(10800.0), at(14400.0)/1e3, d_[-1], dl_[-1]))
P("  The growing pattern also turns slowly westward: %.1f degrees an hour against the stars, %.1f degrees an hour against the ground." % (math.degrees(-m1["turn"])*3600, math.degrees(OM_E - m1["turn"])*3600))
P("  [LIN] bearing stiffness swept, casing free along the ring:      k_b (N/m2)  " + "  ".join("%7.0e" % k for k in (1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7)))
P("                                              e-fold time, minutes:           " + "  ".join(tmin(modes(1, k)["growth"]) for k in (1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7)))
P("  [LIN] casing stiffness along its length swept, k_b 1e3:         EA_s (N)    " + "  ".join("%7.0e" % e for e in EAS) + "   cannot stretch")
P("                                              e-fold time, minutes:           " + "  ".join(tmin(modes(1, KB0, ea_s=e)["growth"]) for e in EAS) + "   " + tmin(growth(1, KB0, ea_s=1e19)))
A1.update(lam=[lam1.real, lam1.imag], efold_s=1/m1["growth"], double_min=math.log(2)/m1["growth"]/60, sim_fit_efold_s=1/fit, rigid_efold_s=1/g26,
          by_kb={"%.0e" % k: modes(1, k)["growth"] for k in (1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7)}, by_eas={"%.0e" % e: modes(1, KB0, ea_s=e)["growth"] for e in EAS})
OUT["A1"] = A1

# ---------------------------------------------------------------------------------------------------------------------
P("\n" + "="*118 + "\nA2. Does the cable's mass stay even around the circle?\n" + "="*118)
P("""  No.  In the growing motion the cable does not ride along as an evenly loaded hoop.  [LIN] The growing motion of shape 1, scaled to 1 m of shift of the casing's circle.
  'Shift' is the plain move of the circle ; 'bunching' is the other half of shape 1, where the body's own material moves along the ring toward one side (its amplitude in meters).""")
A2 = {}
for ea in (0.0, 1e12):
    w, V = eig(1, KB0, ea_s=ea); lam = w[0]; x = V[:, 0]; dc, ds = cen(x); x = x/ds; dc, ds = cen(x); sc, ss = strch(x)
    e = (x[0] + 1j*x[1])/a; dv = OM_C*x[0] + (lam + 1j*OM_C)*x[1]; com = (MU_C*dc + MU_S*ds)/(MU_C + MU_S); F = M_RING*lam**2*com
    es = (x[2] + 1j*x[3])/a
    A2["%.0e" % ea] = dict(cable_shift=abs(dc), cable_bunch=abs(sc), casing_bunch=abs(ss), strain=abs(e), dT_MN=(EA_C + T0)*abs(e)/1e6, dmu=MU_C*abs(e), dv=abs(dv), com=abs(com), F_MN=abs(F)/1e6, F_per_com_MN=abs(M_RING*lam**2)/1e6, casing_strain=abs(es))
    P("  casing stiffness along its length %.0e N:" % ea)
    P("     the cable's circle shifts %.3f m ; the cable's material bunches by %.3f m ; the casing's material bunches by %.3f m" % (abs(dc), abs(sc), abs(ss)))
    P("     cable: stretch varies around the ring by +/- %.3e, tension by +/- %.2f MN (of %.0f GN), mass per meter by +/- %.4f kg/m (of %.0f), speed by +/- %.5f m/s (of %.0f)"
      % (abs(e), (EA_C + T0)*abs(e)/1e6, T0/1e9, MU_C*abs(e), MU_C, abs(dv), -V_C))
    P("     the ring's center of mass shifts %.3f m ; the net pull of gravity on the ring is %.2f MN, which is %.2f MN for each meter the center of mass has shifted.  The rigid hoop: %.3f MN (round 26 printed 2.900 with the flattening)."
      % (abs(com), abs(F)/1e6, abs(M_RING*lam**2)/1e6, K_GRAV26/1e6))
# the same seen in SIM
w, V = eig(1, KB0); x = V[:, 0]/cen(V[:, 0])[1]
S = Sim(49, KB0); S.set_shapes({1: x}); S.forces(); ten0 = (S.ten.max() - S.ten.min())/2; sp0 = (np.abs(S.vc).max() - np.abs(S.vc).min())/2
grav = lambda S_: (S_.mc*S_._grav(S_.zc)).sum() + (S_.ms*S_._grav(S_.zs)).sum()
com_ = lambda S_: (S_.mc*S_.zc.sum() + S_.ms*S_.zs.sum())/(S_.mc + S_.ms)/S_.N
P("  [SIM, 49 masses, started in that motion] tension around the cable +/- %.2f MN ; speed +/- %.5f m/s ; net pull of gravity on all the masses %.2f MN, center of mass %.3f m off."
  % (ten0/1e6, sp0, abs(grav(S))/1e6, abs(com_(S))))
A2["sim"] = dict(dT_MN=ten0/1e6, dv=sp0, F_MN=abs(grav(S))/1e6, com=abs(com_(S)))
S = Sim(49, KB0); S.set_shapes({1: z0}); F0 = abs(grav(S))
P("  [SIM] At the first instant of the plain 1 m shift, before anything has moved along the ring, the net pull is %.3f MN: round 26's figure for a point-mass Earth (%.3f MN).  It does not stay there." % (F0/1e6, K_GRAV26/1e6))
P("""  Why it differs from the rigid hoop.  The pull of gravity on a shifted circle has two parts: one that moves the circle on (the 2.9 MN), and one three times larger that
  pulls the material along the ring toward the side nearer the Earth.  A hoop that cannot stretch refuses the second part.  This cable can stretch (500 GPa over 44,000 km is
  soft: %.2f N/m2 against gravity's %.2f N/m2), and the casing, if it is free along the ring, slides.  Mass gathers on the near side, and the net pull for each meter is larger.
  The cable is not a free stream either: it is at %.0f m/s where a free orbit needs %.0f m/s, and its tension and the casing's weight make up the difference."""
  % ((EA_C + T0)/a**2, 1.5*GM/a**3*MU_C, -V_C, R.V_ORBIT))
A2["F0_MN"] = F0/1e6
OUT["A2"] = A2

# ---------------------------------------------------------------------------------------------------------------------
P("\n" + "="*118 + "\nA3. The other shapes in the plane\n" + "="*118)
P("  [LIN] k_b %.0e, casing free along the ring.  Every shape grows.  Periods are those of the motions that do not grow, as seen from the ground." % KB0)
P("  shape (waves) | e-fold time | doubling  | periods of the steady motions")
A3 = {}
for m in range(1, 9):
    mo = modes(m, KB0); A3[m] = dict(growth=mo["growth"], periods_s=mo["periods"])
    P("  %2d            | %s min | %5.1f min | %s" % (m, tmin(mo["growth"]), math.log(2)/mo["growth"]/60, ", ".join(("%.2f h" % (p/3600)) if p > 5400 else ("%.1f min" % (p/60)) for p in mo["periods"])))
mo0 = modes(0, KB0); P("  shape 0 (the ring swelling evenly, and turning along itself): does not grow.  Its period: %s." % ", ".join("%.1f min" % (p/60) for p in mo0["periods"] if p < 1e6))
# SIM confirms shapes 2 to 8 in one run
amp = {m: np.array([1, 0, 1, 0, 0, 0, 0, 0], complex) for m in range(2, 9)}; errs = {}
for N in ((49,) if QUICK else (49, 99)):
    S = Sim(N, KB0); S.set_shapes(amp); ts3, X3, _ = S.run(1500.0, 300.0, ms_=tuple(range(2, 9)))
    errs[N] = {m: float(np.abs(X3[m] - lin_traj(m, amp[m], ts3, KB0)[:, :4]).max()/np.abs(X3[m]).max()) for m in range(2, 9)}
P("  [SIM] All of shapes 2 to 8 started together at 1 m and run for 25 minutes.  Largest difference from LIN, as a share of the largest amplitude:")
for N, e in errs.items(): P("     %d masses: " % N + "  ".join("shape %d %.2f %%" % (m, 100*v) for m, v in e.items()))
P("  [LIN] e-fold time in minutes, by shape, for other bearings and casings:")
P("     k_b (N/m2) | EA_s (N) | " + " | ".join("%7d" % m for m in (1, 2, 3, 4, 6, 8, 16, 64, 256, 1000, 10000)))
swp = {}
for kb, ea in ((1e0, 0.0), (1e2, 0.0), (1e3, 0.0), (1e5, 0.0), (1e7, 0.0), (1e3, 1e11), (1e3, 1e13), (1e7, 1e13)):
    row = [modes(m, kb, ea_s=ea)["growth"] for m in (1, 2, 3, 4, 6, 8, 16, 64, 256, 1000, 10000)]; swp["%.0e,%.0e" % (kb, ea)] = row
    P("     %9.0e | %8.0e | " % (kb, ea) + " | ".join(tmin(g) for g in row))
lhs = T0*(MU_C + MU_S); rhs = MU_C*MU_S*(V_C - V_S)**2
f_stab = lambda mu: growth(1000, 1e7, mu_s=mu) - 1e-7
mu_crit = brentq(f_stab, 6000.0, 12000.0, xtol=0.5)
P("""  Why the short shapes grow, and faster the shorter they are.  Seen from the casing, the cable runs past at %.0f m/s.  Where the ring bends, the cable going round the bend
  pushes outward with (mass per meter) x (speed)^2 = %.2e N for each unit of bend, and its tension pulls back with only %.2e N.  A cable alone would carry the bend downstream
  and stay steady.  The casing's mass rides on the cable through the bearing and does not move downstream, and that holds the bend in place long enough for it to grow.
  For short shapes the formula reduces to this test [from the formula]: steady if  T (m_cable + m_casing) > m_cable m_casing (relative speed)^2.
  Here %.3e against %.3e: it fails.  It is the same test as for a pipe carrying a fast fluid.  [unverified against a source: not looked up here]
  [LIN] With this cable, this speed and a stiff bearing, the short shapes stop growing when the casing is lighter than %.0f kg/m (the cable's tension then follows from its balance).
  casing kg/m | tension GN | e-fold time in minutes, shape 1 | 2 | 3 | 4 | 8 | 64 | 1000""" % (abs(V_C - V_S), MU_C*(V_C - V_S)**2, T0, lhs, rhs, mu_crit))
mus = {}
for mu in (12000.0, 11000.0, 10000.0, 9000.0, 8000.0, 6000.0):
    row = [growth(m, 1e7, mu_s=mu) for m in (1, 2, 3, 4, 8, 64, 1000)]; mus[mu] = row
    P("  %8.0f    | %7.1f    | " % (mu, balance(mu)[1]/1e9) + " | ".join(tmin(g) for g in row))
P("  The longest shapes (1 and 2) grow at any casing mass: for them the cause is gravity, as in round 26.")
P("  Left out of this model, and it matters most for the short shapes: the casing's stiffness in bending, any damping, and the control of the levitation.  The bearing here is a plain spring.")
OUT["A3"] = dict(shapes=A3, shape0_periods=mo0["periods"], sim_err=errs, sweep=swp, short_test=dict(lhs=lhs, rhs=rhs), mu_crit=mu_crit, by_casing_mass=mus)

# ---------------------------------------------------------------------------------------------------------------------
P("\n" + "="*118 + "\nA4. The same with the lines as they hang, no control\n" + "="*118)
KAPV = N_LINES*KV_LINE/LR; KAPX = N_LINES*KX_LINE/LR; Q0 = N_LINES*V_LINE/LR
P("  The %.1f reaction lines of layout F2, with the stiffness of round 9's elastic hanging line as round 26 worked it out: %.3f N/m each against a rise, %.4f N/m along the ring, %.1f kN standing pull."
  % (N_LINES, KV_LINE, KX_LINE, V_LINE/1e3))
P("  Spread along the ring that is %.3e N/m2 against a rise and %.3e N/m2 along the ring, and %.2f N/m of standing pull.  The line's force was checked to be straight-line in round 26 (steps of 100 m and 1 km gave the same stiffness)." % (KAPV, KAPX, Q0))
LNK = dict(kap_v=KAPV, kap_x=KAPX, q0=Q0)
P("  [LIN] shape | e-fold time, no lines | with the lines as they hang | with the old 445 vertical lines as well")
NG = Y24["n_guide_lines"]; kvg = KAPV + NG*GUIDE["kzz"]/LR; kxg = KAPX + NG*GUIDE["kxx"]/LR; q0g = Q0 + NG*GUIDE["V"]/LR; A4 = {}
for m in range(1, 9):
    g0_ = modes(m, KB0)["growth"]; g1_ = modes(m, KB0, **LNK)["growth"]; g2_ = modes(m, KB0, kap_v=kvg, kap_x=kxg, q0=q0g)["growth"]; A4[m] = (g0_, g1_, g2_)
    P("        %d     | %s min            | %s min                  | %s min" % (m, tmin(g0_), tmin(g1_), tmin(g2_)))
S = Sim(49, KB0, **LNK); S.set_shapes({1: z0}); ts4, X4, _ = S.run(4500.0, 4500.0); L4 = lin_traj(1, z0, ts4, KB0, **LNK)
P("  [SIM, 49 masses, lines on] the 1 m shift after 75 minutes: %.2f m ; LIN %.2f m ; without the lines %.2f m.  The lines as they hang change the growth by %.2f %%."
  % (abs(cen(X4[1][-1])[1]), abs(cen(L4[-1])[1]), d_[-1], 100*(A4[1][1]/A4[1][0] - 1)))
OUT["A4"] = dict(kap_v=KAPV, kap_x=KAPX, q0=Q0, growth=A4, sim_75min=abs(cen(X4[1][-1])[1]), lin_75min=abs(cen(L4[-1])[1]))

# ---------------------------------------------------------------------------------------------------------------------
P("\n" + "="*118 + "\nA5. The uneven field as an option: the standing force and where the ring balances\n" + "="*118)
Cc = {}; Sc = {}; GM_E = A_E = None
with gzip.open(os.path.join(ROOT, "data", "egm2008_to_degree_360.gfc.gz"), "rt", encoding="utf-8") as fh:
    for l in fh:
        p = l.split()
        if not p: continue
        if p[0] == "earth_gravity_constant": GM_E = float(p[1])
        elif p[0] == "radius": A_E = float(p[1])
        elif p[0] == "gfc":
            n, m = int(p[1]), int(p[2])
            if m <= 8: Cc[(n, m)] = float(p[3].replace("d", "e").replace("D", "e")); Sc[(n, m)] = float(p[4].replace("d", "e").replace("D", "e"))
NMAX = max(n for n, m in Cc)
def pbar(nmax, x, mmax=8):
    """Fully normalized associated Legendre functions, the standard forward recursions (as in round 26)."""
    Pm = np.zeros((nmax + 2, nmax + 2)); u = math.sqrt(1 - x*x); Pm[0, 0] = 1.0; Pm[1, 1] = math.sqrt(3.0)*u
    for n in range(2, nmax + 1): Pm[n, n] = u*math.sqrt((2*n + 1)/(2.0*n))*Pm[n - 1, n - 1]
    for m in range(0, mmax + 1):
        for n in range(m + 1, nmax + 1):
            aa = math.sqrt((4.0*n*n - 1)/(n*n - m*m)); bb = math.sqrt(((n - 1.0)**2 - m*m)/(4.0*(n - 1)**2 - 1)) if n - 1 > m else 0.0
            Pm[n, m] = aa*(x*Pm[n - 1, m] - bb*(Pm[n - 2, m] if n >= 2 else 0.0))
    return Pm
P0 = pbar(NMAX, 0.0); FIELD = {}
for m in range(1, 9):
    Gr = Ge = 0j
    for n in range(max(2, m), NMAX + 1):
        f = (GM_E/a**2)*(A_E/a)**n; Gr += -(n + 1)*f*P0[n, m]*(Cc[(n, m)] - 1j*Sc[(n, m)]); Ge += f*P0[n, m]*m*(Sc[(n, m)] + 1j*Cc[(n, m)])
    FIELD[m] = (Gr, Ge)
ax = (FIELD[1][0].real + FIELD[1][1].imag)/2; ay = (-FIELD[1][0].imag + FIELD[1][1].real)/2; B4 = L26["B4"]["by_degree"]["360"]
assert abs(ax - B4["ax"]) < 1e-12 and abs(ay - B4["ay"]) < 1e-12
S = Sim(49, KB0, field=FIELD); Fn = grav(S)
P("  The field: EGM2008 to degree %d in the plane of the equator, the terms with 1 to 8 waves around the equator, taken at the ring's radius and turning with the Earth." % NMAX)
P("  [SIM, the ring centered, 49 masses] net pull on all the masses: %.2f MN toward %.2f deg E.  Round 26: %.2f MN toward %.2f deg E.  The standing force is there." % (abs(Fn)/1e6, math.degrees(np.angle(Fn)) % 360, B4["F_ring_MN"], B4["lon"]))
def forced(m, kb, **kw):
    M, C, K = mats(m, kb, **kw); lf = -1j*m*OM_E; Gr, Ge = FIELD[m]
    return np.linalg.solve(M*lf*lf + C*lf + K, np.array([MU_C*Gr, MU_C*Ge, kw.get("mu_s", MU_S)*Gr, kw.get("mu_s", MU_S)*Ge])), lf
P("""  [LIN] Where the ring is in balance under that field, standing still against the ground (the balance is the unstable one of A1 ; nothing holds the ring there).
  Round 26's rigid-hoop statics gave 63 m off-center.  With the cable and the casing as they are, the answer depends on what the casing can carry along its length:""")
P("  EA_s (N)   | casing's circle off-center | toward    | cable's circle off-center | casing's material bunched | largest pull in the casing along its length")
A5 = {}
for ea in EAS + (1e19,):
    x, lf = forced(1, KB0, ea_s=ea); dc, ds = cen(x); sc, ss = strch(x); es = abs(x[2] + 1j*x[3])/a
    A5["%.0e" % ea] = dict(d_s=abs(ds), lon=math.degrees(-np.angle(ds)) % 360, d_c=abs(dc), bunch_s=abs(ss), N_casing=ea*es)
    P("  %-10s | %10.1f m               | %5.1f E   | %10.1f m              | %10.1f m              | %s" % ("%.0e" % ea if ea < 1e18 else "no stretch", abs(ds), math.degrees(-np.angle(ds)) % 360, abs(dc), abs(ss), "%.1f MN" % (ea*es/1e6) if 0 < ea < 1e18 else "-"))
x19, _ = forced(1, 1e6, ea_s=1e19, ea_c=1e19); rig = abs(cen(x19)[1])
P("  With neither cable nor casing able to stretch LIN gives %.1f m: round 26's 63 m (its figure had the flattening and the lines in it)." % rig)
P("  [LIN] The standing shapes the same field presses into the ring, radial amplitude of the casing in meters (EA_s 0 ; EA_s 1e12):")
shp = {}
for m in range(2, 9):
    xa, _ = forced(m, KB0); xb, _ = forced(m, KB0, ea_s=1e12); shp[m] = (abs(xa[2]), abs(xb[2]))
P("     " + "  ".join("shape %d: %.0f ; %.0f" % (m, v[0], v[1]) for m, v in shp.items()))
P("  These are balances that nothing holds ; every one of them is unstable (A3).  They say how far from a circle about the Earth's center the place of balance is, not that the ring will sit there.")
# SIM: the field switched on with the ring centered, against LIN
S = Sim(49, KB0, field={1: FIELD[1]}); ts5, X5, _ = S.run(1500.0, 500.0)
xp, lf = forced(1, KB0); zp = np.concatenate((xp, lf*xp)); w_, V_ = np.linalg.eig(amat(1, KB0)); c_ = np.linalg.solve(V_, -zp)
P("  [SIM against LIN] the 1-wave terms switched on at t = 0 with the ring centered and at rest ; shift of the casing's circle:")
for i, t in enumerate(ts5):
    zl = zp*np.exp(lf*t) + (V_*np.exp(w_*t)) @ c_
    P("     %5.0f s: SIM %8.3f m, LIN %8.3f m" % (t, abs(cen(X5[1][i])[1]), abs(cen(zl)[1])))
OUT["A5"] = dict(F_MN=abs(Fn)/1e6, lon=math.degrees(np.angle(Fn)) % 360, balance=A5, rigid_m=rig, shapes=shp)
P("  (%.0f s so far)" % (time.time() - T_START))

# =====================================================================================================================
P("\n" + "#"*118 + "\nPART B.  The active hold\n" + "#"*118)
P("\nB0. What a spool at the anchorage does to a line (round 9's elastic hanging line)\n" + "="*118)
SRC9 = open(os.path.join(HERE, "round9_lines_array.py"), encoding="utf-8").read()
WANT_F = {"geff", "pot", "dia", "potv", "hang", "spring"}
WANT_A = {"mu", "RE", "W_E", "RHO", "S_OP", "S_BR", "S75", "E_CNT", "h_r", "h_a", "L", "La", "r_top", "dP_g", "TAPER", "NQ", "r_mid", "dr", "r_edge", "EXPO_mid", "EXPO_edge"}
ns = dict(np=np, math=math, R=R, root=root, brentq=brentq, P=lambda s="": None); got = set()
for node in ast.parse(SRC9).body:
    if isinstance(node, ast.FunctionDef) and node.name in WANT_F:
        exec(compile(ast.Module(body=[node], type_ignores=[]), "round9_lines_array.py", "exec"), ns); got.add(node.name)
    elif isinstance(node, ast.Assign) and all(isinstance(t, ast.Name) and t.id in WANT_A for t in node.targets):
        exec(compile(ast.Module(body=[node], type_ignores=[]), "round9_lines_array.py", "exec"), ns); got.update(t.id for t in node.targets)
assert got == WANT_F | WANT_A
hang = ns["hang"]; geff = ns["geff"]; mu9 = ns["mu"]; RE = ns["RE"]; W_E = ns["W_E"]; RHO = ns["RHO"]; S_OP = ns["S_OP"]; E_CNT = ns["E_CNT"]; r_top = ns["r_top"]
B9 = jl("round9_logs", "round9_lines_array.json")["reaction"]["cases"]["B. anchorage 404 km away (700 tan 30)"]
cd9 = hang(B9["F"], B9["beta_g"], want_path=True); LAMD = 1 + S_OP/E_CNT
def make(cd):
    r_e, ph_e, s_e, T_e = cd["path"]; s0_e = s_e/LAMD
    return dict(s0=s0_e, T=T_e, L0=s0_e[-1], Tg0=cd["T_g"], K0=cd["K"], phi0=cd["phi_top"], mass=float((0.5*(T_e[1:] + T_e[:-1])*np.diff(s0_e)).sum()*RHO*LAMD/S_OP), length=float(s_e[-1]))
def shoot(ln, Tg, Kk, cut=0.0, n=2000):
    """Round 26's integration of the elastic line from the ground to the top.  cut: meters of line (rest length) taken in at the ground by the spool ; negative lets line out."""
    s0_e = ln["s0"]; T_e = ln["T"]; h = (ln["L0"] - cut)/n
    def f(s0, y):
        r, ph, T = y; td = float(np.interp(s0, s0_e, T_e)); sb = Kk/(r*T)
        if abs(sb) >= 1.0: sb = math.copysign(0.999999, sb)
        cb = math.sqrt(1 - sb*sb); lam = 1 + (S_OP/E_CNT)*T/td
        return np.array([lam*cb, lam*sb/r, RHO*(td/S_OP)*LAMD*(mu9/r**2 - W_E*W_E*r)*cb])
    y = np.array([RE, 0.0, Tg]); s0 = cut
    for i in range(n):
        k1 = f(s0, y); k2 = f(s0 + h/2, y + h/2*k1); k3 = f(s0 + h/2, y + h/2*k2); k4 = f(s0 + h, y + h*k3)
        y = y + h/6*(k1 + 2*k2 + 2*k3 + k4); s0 += h
    return y
def top(ln, cut):
    def res(u):
        y = shoot(ln, u[0]*ln["Tg0"], u[1]*ln["K0"], cut); return [(y[0] - r_top)/1e3, (y[1] - ln["phi0"])*r_top/1e3]
    sol = root(res, [1.0, 1.0], method="hybr", tol=1e-11); assert sol.success
    Tg = sol.x[0]*ln["Tg0"]; Kk = sol.x[1]*ln["K0"]; y = shoot(ln, Tg, Kk, cut); H = Kk/r_top
    return dict(H=H, V=math.sqrt(y[2]**2 - H**2), T_top=y[2], T_g=Tg)
def reel(ln, c=50.0):
    o = top(ln, 0.0); p = top(ln, c); q = top(ln, -c)
    return dict(o, dV=(p["V"] - q["V"])/(2*c), dH=(p["H"] - q["H"])/(2*c), dT=(p["T_top"] - q["T_top"])/(2*c), dTg=(p["T_g"] - q["T_g"])/(2*c), mass=ln["mass"], length=ln["length"])
C_LINE = math.sqrt(E_CNT/RHO)
lnR = make(cd9); rR = reel(lnR); rR = {k: (v*S_F2 if k not in ("length",) else v) for k, v in rR.items()}
assert abs(rR["V"]/V_LINE - 1) < 2e-3, (rR["V"], V_LINE)
g0 = geff(0); T_g100 = 100e3*g0
bG = brentq(lambda b: hang(T_g100*RE*math.sin(math.radians(b))/r_top, b)["ground_km"] - 1.0, 0.001, 5.0, xtol=1e-12)
lnG = make(hang(T_g100*RE*math.sin(math.radians(bG))/r_top, bG, want_path=True)); rG = reel(lnG)
P("  A spool at the anchorage takes in or lets out line.  For each meter taken in, with the top held in its place:")
P("  line                                   | mass    | length  | top pull  | toward the Earth | along the ring | top pull rises | toward the Earth | along the ring | a change of pull reaches the top after")
for nm, r_ in (("reaction line of layout F2", rR), ("vertical line, 100 t at the tip", rG)):
    P("  %-38s | %5.1f t | %4.0f km | %6.1f kN | %6.1f kN        | %6.1f kN      | %6.2f N/m     | %6.2f N/m       | %6.2f N/m     | %.0f s"
      % (nm, r_["mass"]/1e3, r_["length"]/1e3, r_["T_top"]/1e3, r_["V"]/1e3, r_["H"]/1e3, r_["dT"], r_["dV"], r_["dH"], r_["length"]/C_LINE))
P("  The speed of a stretch wave in the line is sqrt(E / density) = %.0f m/s.  [from a formula ; the line's own swing and sag waves are slower and are not modeled]" % C_LINE)
P("  Where the device is: [ASSUMED] a spool at the anchorage on the ground, for both kinds of line.  The book has no spool at the top of a reaction line.  A device at the ring would act")
P("  without the delay, and would have to be carried by the casing ; it is not worked out here.")
OUT["B0"] = dict(reaction=rR, vertical=rG, c_line=C_LINE)

# ---------------------------------------------------------------------------------------------------------------------
P("\n" + "="*118 + "\nB1. How stiff the hold must be\n" + "="*118)
def s_min(m, K, radial=False, **kw):
    M, C, Km = mats(m, KB0, kap_v=K/LR, kap_x=0.0 if radial else K/LR, **kw); lf = -1j*m*OM_E; S_ = M*lf*lf + C*lf + Km
    S_ = (S_ + S_.conj().T)/2; d = np.sqrt(np.abs(np.diag(S_))); return np.linalg.eigvalsh(S_/np.outer(d, d)).min()
def thr(f, lo=1e4, hi=1e14):
    if not f(hi): return float("inf")
    for _ in range(50):
        mid = math.sqrt(lo*hi)
        if f(mid): hi = mid
        else: lo = mid
    return hi
P("""  The hold is modeled as each line changing its pull in proportion to how far the casing under it has moved from its place: outward (the pull toward the Earth rises) and along
  the ring (the pull along the ring rises against the move).  K is that stiffness added up over the whole ring, N for each meter.  Round 26's rigid-hoop figure was 2.9 MN/m.
  Two thresholds [LIN]:
    'steady while nothing takes energy out': above it no shape m grows, but the ring is kept there only by the cable's motion, the way a spinning top stays up.  Any damping on
        the casing, or any delay in the hold, makes it grow again.
    'steady in every case': above it the ring's energy seen from the ground is lowest at the held place.  Damping then makes motions die away.  This is the one to design to.""")
P("  shape | steady while nothing takes energy out | steady in every case | the same with lines that act only up and down (vertical lines), by the casing's stiffness along its length")
P("        |                                       |                      | " + " | ".join("EA_s %.0e" % e for e in EAS))
B1 = {}
for m in range(1, 9):
    ks = thr(lambda K: s_min(m, K) > 0); kg = thr(lambda K: all(growth(m, KB0, kap_v=k/LR, kap_x=k/LR) < 1e-9 for k in (K, 1.5*K, 2*K, 3*K, 5*K)))
    kr = [thr(lambda K: s_min(m, K, True, ea_s=e) > 0) for e in EAS]; B1[m] = dict(static=ks, gyro=kg, radial=kr)
    P("    %d   | %8.1f MN/m                         | %8.1f MN/m        | " % (m, kg/1e6, ks/1e6) + " | ".join(("%7.1f MN/m" % (k/1e6)) if k < 1e15 else "  cannot  " for k in kr))
K1 = 2*B1[1]["static"]; K2 = 2*B1[2]["static"]; K8 = 2*B1[8]["static"]
P("  The hold of the plain shift needs %.1f MN/m, about %.1f times round 26's 2.9 MN/m, because the ring is not rigid (A2).  The need rises as the square of the shape's number." % (B1[1]["static"]/1e6, B1[1]["static"]/K_GRAV26))
P("  Lines that act only up and down cannot hold a casing that is free to slide along the ring.  They can if the casing carries about 1e11 N or more along its length.")
OUT["B1"] = dict(thresholds=B1, K1=K1, K2=K2, K8=K8)

P("\n  With the reaction lines of layout F2 (%.1f lines in opposed pairs).  A pair pulling harder together lifts the pull toward the Earth ; one line harder and its partner softer pushes along the ring." % N_LINES)
P("  [ASSUMED] the hold is set at twice the threshold.  For each meter the casing under a line has moved:")
P("  hold of                   | K          | each line: toward the Earth | of its %.0f kN | line taken in | along the ring | of its %.1f kN | line taken in | top pull changes by | of its %.0f kN" % (rR["V"]/1e3, rR["H"]/1e3, rR["T_top"]/1e3))
B1L = {}
for nm, K in (("the shift (shape 1)", K1), ("shift and oval (1, 2)", K2), ("shapes 1 to 8", K8)):
    f = K/N_LINES; lv = f/rR["dV"]; lh = f/rR["dH"]; dT = max(lv, lh)*rR["dT"]
    B1L[nm] = dict(K=K, per_line_N=f, reel_v=lv, reel_h=lh, dT=dT, share=dT/rR["T_top"])
    P("  %-25s | %6.1f MN/m | %8.2f kN                 | %6.2f %%      | %7.0f m     | %8.2f kN    | %6.2f %%      | %7.0f m     | %8.2f kN         | %6.2f %%"
      % (nm, K/1e6, f/1e3, 100*f/rR["V"], lv, f/1e3, 100*f/rR["H"], lh, dT/1e3, 100*dT/rR["T_top"]))
P("  The reaction line is soft against the spool (it hangs in a curve), so the line travel is long: hundreds of meters of line for each meter of casing move.")
OUT["B1_lines"] = B1L

# ---- delay [LIN, with the bearing taken as rigid so that its own bounce is not in the loop]
PM = np.array([[1, 0, 0], [0, 1, 0], [1, 0, 0], [0, 0, 1]], complex)
def dde(m, K, Td, tau, T=300000.0, dt=10.0, radial=False, ea=0.0):
    """The hold acting on what the casing did tau seconds ago: pull = -K (move + Td x rate of move).  Returns the growth rate over the second half of the run."""
    M, C, Km = mats(m, KB0, ea_s=ea); M = PM.T @ M @ PM; C = PM.T @ C @ PM; Km = PM.T @ Km @ PM
    Mi = np.linalg.inv(M); A = np.block([[np.zeros((3, 3)), np.eye(3)], [-Mi @ Km, -Mi @ C]])
    ph = np.exp(-1j*m*OM_S*tau); gv = K/LR; gx = 0.0 if radial else K/LR; d0 = 1j*m*OM_S
    G = np.zeros((3, 6), complex); G[0, 0] = -gv*(1 + Td*d0); G[0, 3] = -gv*Td; G[2, 2] = -gx*(1 + Td*d0); G[2, 5] = -gx*Td
    B = np.zeros((6, 6), complex); B[3:, :] = Mi @ G*ph; AB = A + B
    n = int(T/dt); nd = int(round(tau/dt)); z = np.zeros(6, complex); z[:3] = [1, 1j, 1j] if m == 1 else [1, 0, 0]
    H = [z.copy()]*(nd + 1); out = []
    for i in range(n):
        zd = H[0]; f = (lambda y: A @ y + B @ zd) if nd > 0 else (lambda y: AB @ y)
        k1 = f(z); k2 = f(z + dt/2*k1); k3 = f(z + dt/2*k2); k4 = f(z + dt*k3); z = z + dt/6*(k1 + 2*k2 + 2*k3 + k4)
        H.append(z.copy()); H.pop(0)
        if i % 100 == 0: out.append(np.abs(z[:3]).max())
        if out[-1] > 1e9: break
    o = np.array(out); h = len(o)//2
    return math.log(max(o[h:].max(), 1e-300)/max(o[:h].max(), 1e-300))/(h*100*dt)
P("\n  The delay the hold can stand.  [LIN, one shape at a time, the hold acting on what the casing did 'delay' seconds ago ; the bearing taken as rigid so that its own bounce is not in the loop]")
P("  The pull follows the move plus T_d times the rate of the move (a damping term).  Printed: 'holds' if the motion dies away, 'steady' if it neither dies nor grows, or the e-fold time of its growth.")
TAUS = (0.0, 30.0, 45.0, 60.0, 90.0, 120.0) if not QUICK else (0.0, 60.0)
lab = lambda g: " holds  " if g < -2e-7 else (" steady " if g < 5e-6 else "%5.0f min" % (1/g/60))
P("  shape | K          | T_d    | delay: " + " | ".join("%5.0f s " % t for t in TAUS))
DL = {}
for m, K, Td in ((1, K1, 0.0), (1, K1, 100.0), (1, K1, 300.0), (1, K2, 100.0), (2, K2, 100.0), (2, K2, 300.0)):
    row = [dde(m, K, Td, t) for t in TAUS]; DL["%d,%.3g,%.0f" % (m, K, Td)] = row
    P("    %d   | %6.1f MN/m | %4.0f s |        " % (m, K/1e6, Td) + " | ".join(lab(g) for g in row))
P("  With no damping term the hold fails at any delay.  With one of 100 s it stands a delay of a minute and fails at a minute and a half.  The stretch wave alone takes %.0f to %.0f s to climb a line,"
  % (rG["length"]/C_LINE, rR["length"]/C_LINE))
P("  so a spool on the ground is at the edge of what the hold can stand.  A stiffer hold (for the higher shapes) stands less delay.  Not modeled: a filter that keeps the hold from")
P("  answering the bearing's bounce and the lines' own waves, which a real hold needs and which adds delay of its own.")
OUT["B1_delay"] = dict(taus=TAUS, rows=DL)

# ---- SIM: the hold at work, no delay
P("\n  [SIM, 49 masses, the hold with no delay, the bearing carrying shapes 1 and 2 only, K = %.1f MN/m, T_d = 100 s, casing free along the ring]" % (K2/1e6))
ctrl = dict(gv=K2/LR, gx=K2/LR, td=100.0, tau=0.0); TH = 3600.0 if QUICK else 4*3600.0
def held(field, start):
    S = Sim(49, KB0, ctrl=ctrl, field=field, mcut=2)
    if start is not None: S.set_shapes({1: start})
    rec = []
    def ex(S_):
        u = S_.uctl if hasattr(S_, "uctl") else np.zeros(S_.N, complex); q = S_.hist[-1][0] if S_.hist else np.zeros(S_.N, complex); return (0.0, np.abs(u.real).max(), np.abs(u.imag).max(), ctrl["gv"]*q.real + 1j*ctrl["gx"]*q.imag)
    ts_, X_, E_ = S.run(TH, 60.0, extra=ex)
    d = np.array([abs(cen(x)[1]) for x in X_[1]]); fr = np.array([e[1] for e in E_]); fx = np.array([e[2] for e in E_]); U = np.array([e[3] for e in E_])
    rate = np.abs(np.diff(U, axis=0)).max()/60.0
    return dict(d_max=float(d.max()), d_end=float(d[-1]), d_mean_last=float(d[len(d)//2:].mean()), f_r=float(fr.max()), f_x=float(fx.max()), rate=float(rate))
h1 = held(None, z0)
per = N_LINES/LR; fl1 = max(h1["f_r"], h1["f_x"])/per; v1 = h1["rate"]/per/min(rR["dV"], rR["dH"])
P("  (i) the ring let go 1 m off-center: over %.0f hours the casing's circle never moved more than %.2f m from its place (without the hold: kilometers, A1).  At the end %.2f m." % (TH/3600, h1["d_max"], h1["d_end"]))
P("      largest change asked of a line %.1f kN ; line taken in or let out %.0f m ; fastest change of the part that follows the move %.1f N/s, which is %.2f m/s of line at the spool ; power at the spool (ground pull %.0f kN x speed) %.0f kW for each line."
  % (fl1/1e3, fl1/min(rR["dV"], rR["dH"]), h1["rate"]/per, v1, rR["T_g"]/1e3, rR["T_g"]*v1/1e3))
P("      These are for a disturbance of 1 m and scale with its size.  The size of the real disturbances in the plane (launches, the Moon and the Sun) was not worked out.")
h2 = held({1: FIELD[1], 2: FIELD[2]}, None)
xs, _ = forced(1, KB0, kap_v=K2/LR, kap_x=K2/LR)
P("  (ii) the uneven field (1 and 2 waves) switched on at once with the ring centered: the casing's circle moves out to %.1f m at most and swings about %.1f m.  [LIN] its place of rest: %.1f m."
  % (h2["d_max"], h2["d_mean_last"], abs(cen(xs)[1])))
P("      largest change asked of a line: %.0f kN toward the Earth, %.0f kN along the ring.  Most of it is the field's 2-wave term pressing the ring oval against a hold tied to the design circle.  See B4."
  % (h2["f_r"]/per/1e3, h2["f_x"]/per/1e3))
gd = max(growth(m, KB0, kap_v=K2/LR, kap_x=K2/LR, dv=K2/LR*100, dx=K2/LR*100) for m in (1, 2))
P("  The swing dies slowly.  [LIN] with this hold the slowest motion of shapes 1 and 2 dies as exp(-t / %.0f days)." % (-1/gd/86400))
P("  The hold in this run answers shapes 1 and 2 only.  Shapes 3 and up are not held by it and grow as in A3 ; they are kept out of the run by the bearing carrying two shapes.")
OUT["B1_sim"] = dict(let_go=h1, field=h2, K=K2, Td=100.0, rest_lin=abs(cen(xs)[1]), per_line_kN=fl1/1e3, reel_m=fl1/min(rR["dV"], rR["dH"]), reel_speed=v1, power_kW=rR["T_g"]*v1/1e3, decay_days=-1/gd/86400)

# ---------------------------------------------------------------------------------------------------------------------
P("\n" + "="*118 + "\nB2. The hold with vertical anchor lines\n" + "="*118)
kV = rG["dV"]; EA_REF = 1e12
Kv1 = 2*thr(lambda K: s_min(1, K, True, ea_s=EA_REF) > 0); Kv2 = 2*thr(lambda K: s_min(2, K, True, ea_s=EA_REF) > 0)
P("  A vertical line pulls only toward the Earth, so by B1 it can hold the ring only if the casing carries load along its length.  [ASSUMED] EA_s = %.0e N for this section (the book gives no figure)." % EA_REF)
P("  The vertical line of round 23 (a pull of 100 t at the ground): %.1f t of line, top pull %.0f kN, %.2f N for each meter of line taken in at the ground (round 26: %.2f N for each meter its top rises).  A line ten times heavier has ten times each."
  % (rG["mass"]/1e3, rG["T_top"]/1e3, kV, GUIDE["kzz"]))
P("  [ASSUMED] hold at twice the threshold: %.1f MN/m for the shift, %.1f MN/m for the shift and the oval.  For each meter the casing under a line has moved:" % (Kv1/1e6, Kv2/1e6))
P("  lines                         | spacing  | line mass for each meter of ring | hold of the shift: change of pull | of its own pull | line taken in | hold of shift and oval: change | of its own | line taken in")
B2 = {}
for nm, n, sc in (("445, 100 t pull", 444.7, 1.0), ("1,779, 100 t pull", 1778.9, 1.0), ("3,558, 100 t pull", 3557.9, 1.0), ("445, ten times heavier", 444.7, 10.0), ("1,779, ten times heavier", 1778.9, 10.0), ("3,558, ten times heavier", 3557.9, 10.0)):
    f1 = Kv1/n; f2 = Kv2/n; B2[nm] = dict(n=n, kgm=n*sc*rG["mass"]/LR, f1=f1, share1=f1/(sc*rG["T_top"]), reel1=f1/(sc*kV), f2=f2, share2=f2/(sc*rG["T_top"]), reel2=f2/(sc*kV))
    P("  %-29s | %5.1f km | %8.2f kg/m                     | %8.1f kN                       | %7.2f %%       | %6.0f m      | %8.1f kN                    | %7.2f %%  | %6.0f m"
      % (nm, LR/n/1e3, n*sc*rG["mass"]/LR, f1/1e3, 100*f1/(sc*rG["T_top"]), f1/(sc*kV), f2/1e3, 100*f2/(sc*rG["T_top"]), f2/(sc*kV)))
P("  The line travel for each meter of casing move depends only on the total mass of line, not on how it is divided.  The same delay limit applies (B1): the stretch wave takes %.0f s to climb a vertical line." % (rG["length"]/C_LINE))
row = [dde(1, Kv1, 100.0, t, radial=True, ea=EA_REF) for t in TAUS]
P("  [LIN, delay, shape 1, vertical lines, T_d 100 s]  " + " | ".join("%.0f s: %s" % (t, lab(g).strip()) for t, g in zip(TAUS, row)))
OUT["B2"] = dict(K1=Kv1, K2=Kv2, EA_s=EA_REF, rows=B2, delay=row)

# ---------------------------------------------------------------------------------------------------------------------
P("\n" + "="*118 + "\nB3. A passive hold\n" + "="*118)
P("  A set of vertical lines holds the ring with no control if their own stiffness reaches the 'steady in every case' threshold of B1.  A vertical line gives %.2f N/m for each %.1f t of line, whatever its size." % (GUIDE["kzz"], rG["mass"]/1e3))
P("  casing's stiffness along its length | hold of the shift alone: threshold | lines (100 t pull) | line mass for each meter of ring | hold of shapes 1 to 8: threshold | line mass for each meter of ring")
B3 = {}
for i, e in enumerate(EAS):
    k1_ = B1[1]["radial"][i]; k8_ = B1[8]["radial"][i]
    if k1_ > 1e15: P("  %8.0e N                          | cannot be done with vertical lines: the casing slides along the ring" % e); B3["%.0e" % e] = None; continue
    n1 = k1_/GUIDE["kzz"]; n8 = k8_/GUIDE["kzz"]; B3["%.0e" % e] = dict(K1=k1_, n1=n1, kgm1=n1*rG["mass"]/LR, K8=k8_, kgm8=n8*rG["mass"]/LR)
    P("  %8.0e N                          | %6.1f MN/m                        | %8.0f           | %8.0f kg/m                    | %6.1f MN/m                      | %8.0f kg/m" % (e, k1_/1e6, n1, n1*rG["mass"]/LR, k8_/1e6, n8*rG["mass"]/LR))
P("  The casing is 12,000 kg/m.  A passive hold of the shift alone would take 300 to 1,800 kg of line for each meter of ring (3 to 15 % of the casing), if the casing can carry load along its length,")
P("  and it would leave the oval and every higher shape growing.  A passive hold of the first eight shapes takes more line than the casing's own mass, and the shapes above eight still grow.  So: in this model, no.")
P("  The reaction lines add %.3f MN/m along the ring as they hang, against the %.1f MN/m needed there.  They do not change this answer." % (N_LINES*KX_LINE/1e6, B1[1]["static"]/1e6))
OUT["B3"] = B3

# ---------------------------------------------------------------------------------------------------------------------
P("\n" + "="*118 + "\nB4. The standing force\n" + "="*118)
B4o = {}
P("  [LIN] The ring held about its design place by a hold of stiffness K (reaction lines, casing free along the ring), under the uneven field's 1-wave terms (the %.0f MN):" % B4["F_ring_MN"])
P("  K          | casing's circle rests off-center by | largest steady change asked of a line: toward the Earth | along the ring | line taken in or let out | the 2-wave terms: oval left, pull toward the Earth, along the ring")
for K in (K1, K2, K8):
    x, _ = forced(1, KB0, kap_v=K/LR, kap_x=K/LR); fr = K/N_LINES*abs(x[2]); fx = K/N_LINES*abs(x[3]); x2, _ = forced(2, KB0, kap_v=K/LR, kap_x=K/LR)
    B4o["%.3g" % K] = dict(d=abs(cen(x)[1]), f_r=fr, f_x=fx, oval_m=abs(x2[2]), oval_f_r=K/N_LINES*abs(x2[2]), oval_f_x=K/N_LINES*abs(x2[3]))
    P("  %6.1f MN/m | %8.2f m                          | %7.1f kN (%.1f %% of %.0f kN)                       | %7.1f kN (%.1f %% of %.1f kN) | %.1f km | %6.1f m, %6.1f kN, %6.1f kN"
      % (K/1e6, abs(cen(x)[1]), fr/1e3, 100*fr/rR["V"], rR["V"]/1e3, fx/1e3, 100*fx/rR["H"], rR["H"]/1e3, max(fr/rR["dV"], fx/rR["dH"])/1e3, abs(x2[2]), K/N_LINES*abs(x2[2])/1e3, K/N_LINES*abs(x2[3])/1e3))
P("  However stiff the hold, carrying the standing force costs each line more than 100 kN all the time, 15 % or more of its pull, and the field's 2-wave terms cost more again.  The lines stand at their working stress.")
P("  Letting the ring rest at its own place of balance (A5: the casing's circle 34 to 194 m off-center, by the casing's stiffness, and tens of meters out of round) costs nothing steady: the hold is then set about that")
P("  place and only answers what disturbs the ring.  The lines' tops stand up to a few hundred meters from the design place, which changes a reaction line's pull by about %.1f kN for 200 m of rise." % (200*KV_LINE/1e3))
P("  That is the easier of the two.  [from LIN statics ; the place of balance itself was not found by a held run]")
OUT["B4"] = B4o

# ---------------------------------------------------------------------------------------------------------------------
P("\n" + "="*118 + "\nB5. Damping the ring's shapes through lines to the ground\n" + "="*118)
P("  [LIN] A line worked as a damper pulls against the casing's speed past the ground.  Damping alone, with no added stiffness (c in N s/m for each meter of ring ; e-fold time of growth in minutes):")
P("  c         | " + " | ".join("shape %d" % m for m in range(1, 9)))
B5 = {}
for c in (0.0, 1.0, 10.0, 100.0, 1000.0):
    row = [growth(m, KB0, dv=c, dx=c) for m in range(1, 9)]; B5[c] = row
    P("  %8.0f  | " % c + " | ".join("%7s" % tmin(g).strip() for g in row))
P("  No amount of damping to the ground stops the growth.  Below the threshold of B1 the growing motions are ones whose energy, seen from the ground, falls as they grow ;")
P("  taking energy out through the lines does not stop them.  A hold that is only just stiff enough to be 'steady while nothing takes energy out' is made unsteady by damping:")
g_a = growth(2, KB0, kap_v=0.75*B1[2]["static"]/LR, kap_x=0.75*B1[2]["static"]/LR); g_b = growth(2, KB0, kap_v=0.75*B1[2]["static"]/LR, kap_x=0.75*B1[2]["static"]/LR, dv=0.75*B1[2]["static"]/LR*100, dx=0.75*B1[2]["static"]/LR*100)
P("     shape 2 with K = %.1f MN/m (between the two thresholds): no damping, %s ; with T_d = 100 s of damping, it grows with an e-fold time of %.0f minutes."
  % (0.75*B1[2]["static"]/1e6, "steady" if g_a < 1e-9 else "grows", 1/g_b/60))
P("  Above the 'steady in every case' threshold damping does take the motion out, slowly: e-fold times with the hold at twice the threshold and T_d swept [LIN]:")
B5d = {}
for Td in (30.0, 100.0, 300.0, 1000.0):
    r1 = growth(1, KB0, kap_v=K1/LR, kap_x=K1/LR, dv=K1/LR*Td, dx=K1/LR*Td); r2 = growth(2, KB0, kap_v=K2/LR, kap_x=K2/LR, dv=K2/LR*Td, dx=K2/LR*Td); B5d[Td] = (r1, r2)
    P("     T_d %5.0f s: shape 1 %6.1f days ; shape 2 %6.1f days" % (Td, -1/r1/86400, -1/r2/86400))
P("  So a line to the ground can take energy out of an in-plane motion only where the hold is already stiff enough, and then only over days.  It is not a damper for the shapes of A3.")
OUT["B5"] = dict(damping_only=B5, with_hold=B5d, between=dict(g_no_damp=g_a, g_damped=g_b))

P("""
What the model leaves out.
  - The casing's stiffness in bending, and any damping in the bearing or the structure.  The shortest shapes depend on them.
  - The control of the levitation.  The bearing is a plain spring between the cable and the casing.  A bearing that is controlled is the first place to look for what steadies the short shapes.
  - The LIMs.  They act along the ring between cable and casing and were not put in.
  - Motion out of the plane, the Earth's flattening in the growth rates, the Moon and the Sun, launches.
  - The lines' own motion: they are springs with the stiffness of round 9's hanging line, spread evenly along the ring.  Their waves, their swing and the 25 km between pairs are not in it.
  - The spool: no model of the machine, only the line travel, speed and pull it would need.""")

def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items() if not isinstance(v, np.ndarray)}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return float(o)
    if isinstance(o, complex): return [o.real, o.imag]
    return o
P("\nRun time %.0f s." % (time.time() - T_START))
json.dump(clean(OUT), open(os.path.join(LOG_DIR, "round27_ring_in_plane.json"), "w", encoding="utf-8"), indent=1)
open(os.path.join(LOG_DIR, "round27_ring_in_plane.txt"), "w", encoding="utf-8").write(_buf.getvalue())
