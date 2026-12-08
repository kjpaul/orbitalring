#!/usr/bin/env python3
"""Round 28: what steadies the ring's shapes.

Brief: Vol_III/Claude_Code_instructions_round28_what_steadies_the_ring_2026-12-08.md.  Report: docs/round28_what_steadies_2026-12.md.
No default is changed, no earlier tool or log is edited, and nothing is written outside runs/round28_logs/.

It builds on round 27's two models (tools/round27_ring_in_plane.py), which it loads without running that tool's main program:
  LIN  the equations of small motions of the cable and the casing, one shape (m waves around the ring) at a time.   [from a formula]
  SIM  the time simulation with lumped masses in the plane of the equator.                                           [simulated]
and it adds
  FLAT a straight stretch of cable and casing, with no curve and no gravity, for the short shapes.                   [from a formula]
Every table says which it comes from.  Figures that the book does not give are named as assumptions and swept.

Run:  python tools/round28_what_steadies.py            (about 1 minute)
"""
import io, json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import numpy as np
import scipy.linalg as sl
from scipy.optimize import brentq

T_START = time.time()
# ---------------------------------------------------------------------------------------------------------------------
# round 27's models: the text of its tool up to its tables, run here as it stands (constants, balance, mats, amat, eig, growth, lin_traj, Sim)
R27_FILE = os.path.join(HERE, "round27_ring_in_plane.py")
R27_PRE = open(R27_FILE, encoding="utf-8").read().split("# helpers for the tables")[0].replace('"round27_logs"); os.makedirs', '"round28_logs"); os.makedirs')
def r27_namespace():
    ns = {"__file__": R27_FILE, "__name__": "round27_models"}
    exec(compile(R27_PRE, R27_FILE, "exec"), ns)
    return ns
NS = r27_namespace()
R = NS["R"]; GM = NS["GM"]; a = NS["a"]; LR = NS["LR"]; MU_C = NS["MU_C"]; MU_S = NS["MU_S"]; V_C = NS["V_C"]; V_S = NS["V_S"]
OM_C = NS["OM_C"]; OM_S = NS["OM_S"]; OM_E = NS["OM_E"]; EA_C = NS["EA_C"]; G_A = NS["G_A"]; M_RING = NS["M_RING"]
balance = NS["balance"]; mats = NS["mats"]; Sim = NS["Sim"]

LOG_DIR = os.path.join(ROOT, "runs", "round28_logs"); os.makedirs(LOG_DIR, exist_ok=True)
_buf = io.StringIO()
def P(s=""):
    print(s); _buf.write(s + "\n"); sys.stdout.flush()
OUT = {}
W = 118
def head(s): P("\n" + "="*W + "\n" + s + "\n" + "="*W)
def part(s): P("\n" + "#"*W + "\n" + s + "\n" + "#"*W)

P0, T0 = balance()
VREL = V_S - V_C                       # the cable's speed past the casing, m/s
MT = MU_C + MU_S
C_WAVE = math.sqrt(T0/MU_C)            # the speed of a sideways wave along the cable at rest
# ---- figures from the book and the repository, and the assumptions of this round
EI_S0 = 8.82e12                        # [REPOSITORY] the casing in bending, N m2: sled_passage_simulation.truss(10 m deep, a tenth of the mass in the chords, CNT)
EA_S0 = 4*EI_S0/10.0**2                # [ASSUMED, swept] the casing along its length, N: the same truss's two chords, E A = EI / (h/2)^2 = 3.53e11
EI_C0 = R.E_CNT*R.CABLE_SIDE**4/12     # [BOOK, Section 3.3; ASSUMED solid] the cable in bending: 500 GPa x a^4 / 12 for the 7.39 m square, 1.244e14 N m2
KB0 = 1.0e7                            # [ASSUMED, swept] the stiffness of a bearing that holds the gap, N/m for each meter of gap and each meter of ring
K_MAG = -1.04e6                        # [REPOSITORY LOG] the two support tracks' own stiffness at constant current: -0.52 kN/m per mm each (runs/bearing_electrical.txt)
GAP = 0.100; GAP_PLAN = 0.015; GAP_LAUNCH = 0.013; GAP_FAIL = 0.048      # [BOOK, 7.5] the gap ; the 15 mm switch ; a launch ; the worst single failure
F_COMP = 2*199e3                       # [BOOK, 7.6] what the two compensation tracks of one kind can pull in a launch, N/m (their rating is 2 x 287 kN/m)
F_SUP_CAP = 2*245.5e3                  # [BOOK, 7.6] the two support tracks at their cap, N/m (2.6 times the casing's weight each)
T_COIL = 0.010                         # [BOOK, 7.5] a compensation coil's current comes up in 10 ms
LIM_N = 2*1230.0/500.0                 # [BOOK, 9.5] two LIMs of 1,230 N peak at each site, sites 500 m apart: N along the ring for each meter

E0 = np.array([1, 0, 0, 0], complex); E1 = np.array([0, 1, 0, 0], complex); E2 = np.array([0, 0, 1, 0], complex); E3 = np.array([0, 0, 0, 1], complex)
EG = E0 - E2                           # the gap's change is -(U_c - U_s) ; EG picks U_c - U_s
BR = np.array([-1, 0, 1, 0], complex)  # a force across the gap: outward on the casing, inward on the cable
BT = np.array([0, -1, 0, 1], complex)  # a force along the ring (the LIMs): eastward on the casing, westward on the cable

# =====================================================================================================================
# LIN with bending.  The turn of a cross-section is (u' - w)/a and the change of curvature is its rate along the ring, (u'' - w')/a2, for a body
# that can stretch (the ring-beam of Euler and Bernoulli ; shear is left out).  The energy EI (change of curvature)^2 / 2 gives the four terms below.
# A plain shift of the circle (U, W) = (1, i) for m = 1 costs nothing, as it must.
def bend(m, ei, aa=None):
    m = float(m); return ei/(aa or a)**4*np.array([[m**4, 1j*m**3], [-1j*m**3, m**2]])
def mats28(m, kb, ei_s=EI_S0, ei_c=EI_C0, ea_s=EA_S0, cb=0.0, cs=0.0, cc=0.0, normal="cable", ns=None, **kw):
    """Round 27's M, C, K with bending added.  cb: a damper across the gap (N s/m2), acting on the gap's rate at a fixed place on the casing.
    cs, cc: damping inside the casing's and the cable's structure, as a share of the bending stiffness times seconds (EI x cs x rate of bending).
    normal='casing': the bearing's standing push follows the casing's curve (as in SIM) ; 'cable': each body's own curve (round 27's LIN)."""
    n_ = ns or NS; M, C, K = n_["mats"](m, kb, ea_s=ea_s, **kw); aa = n_["a"]
    bc = bend(m, ei_c, aa); bs = bend(m, ei_s, aa)
    K[0:2, 0:2] += bc; K[2:4, 2:4] += bs
    if cb:
        pat = np.zeros((4, 4), complex); pat[0, 0] = pat[2, 2] = 1; pat[0, 2] = pat[2, 0] = -1
        C += cb*pat; K += cb*1j*m*n_["OM_S"]*pat
    if cs: C[2:4, 2:4] += cs*bs; K[2:4, 2:4] += cs*1j*m*n_["OM_S"]*bs
    if cc: C[0:2, 0:2] += cc*bc; K[0:2, 0:2] += cc*1j*m*n_["OM_C"]*bc
    if normal == "casing":
        p0 = n_["balance"](kw.get("mu_s", n_["MU_S"]), kw.get("q0", 0.0))[0]; x = 1j*m*p0/aa
        K[0, 1] -= x; K[1, 0] += x; K[1, 2] -= x; K[2, 1] += x
    return M, C, K
def first_order(M, C, K):
    Mi = np.linalg.inv(M); return np.block([[np.zeros((4, 4)), np.eye(4)], [-Mi @ K, -Mi @ C]]), Mi
def lam28(m, kb, **kw): return np.linalg.eigvals(first_order(*mats28(m, kb, **kw))[0])
def g28(m, kb, **kw): return float(lam28(m, kb, **kw).real.max())
GROWS = 1e-7                           # a shape is called growing when its rate is above this, 1/s (an e-fold time under 116 days) ; below it the eigenvalue solver's noise shows
def efold(g, unit="min"):
    if g < GROWS: return "   none"
    t = 1/g
    return ("%7.1f" % (t/60)) if unit == "min" else ("%7.2f" % t)
def tfmt(g):
    """An e-fold time with its unit."""
    if g < GROWS: return "none"
    t = 1/g
    return "%.0f ms" % (t*1e3) if t < 1 else "%.1f s" % t if t < 120 else "%.1f min" % (t/60) if t < 7200 else "%.1f h" % (t/3600) if t < 172800 else "%.1f d" % (t/86400)
def lam_fmt(L):
    return "%.0f m" % L if L < 1e4 else "%.1f km" % (L/1e3) if L < 1e6 else "%.0f km" % (L/1e3)

# FLAT.  mu_c (d/dt + v d/dx)^2 u_c - T u_c'' + EI_c u_c'''' = -F ;  mu_s u_s_tt + EI_s u_s'''' = F ;  F = k_b (u_c - u_s) for a spring.
def flat_rigid(k, ei, mu_s=None, T=None, mu_c=None, v=None):
    """Growth, 1/s, of a wave of wavenumber k when the cable and the casing move as one across the gap."""
    mu_s = MU_S if mu_s is None else mu_s; T = T0 if T is None else T; mu_c = MU_C if mu_c is None else mu_c; v = VREL if v is None else v
    d = mu_c*mu_s*v*v - (T + ei*k*k)*(mu_c + mu_s)
    return k*math.sqrt(d)/(mu_c + mu_s) if d > 0 else 0.0
def flat_spring(k, kb, ei_s=EI_S0, ei_c=EI_C0, mu_s=None, T=None, mu_c=None, v=None):
    mu_s = MU_S if mu_s is None else mu_s; T = T0 if T is None else T; mu_c = MU_C if mu_c is None else mu_c; v = VREL if v is None else v
    A = np.zeros((4, 4), complex); A[0, 2] = A[1, 3] = 1
    A[2, 0] = -(mu_c*(1j*k*v)**2 + T*k*k + ei_c*k**4 + kb)/mu_c; A[2, 1] = kb/mu_c; A[2, 2] = -2j*k*v
    A[3, 0] = kb/mu_s; A[3, 1] = -(ei_s*k**4 + kb)/mu_s
    return float(np.linalg.eigvals(A).real.max())
def cut_rigid(ei, mu_s=None, T=None, mu_c=None, v=None):
    """The wavelength below which nothing grows with the cable and the casing moving as one, m (None if nothing grows at any wavelength)."""
    mu_s = MU_S if mu_s is None else mu_s; T = T0 if T is None else T; mu_c = MU_C if mu_c is None else mu_c; v = VREL if v is None else v
    d = mu_c*mu_s*v*v - T*(mu_c + mu_s)
    if d <= 0: return None
    if ei <= 0: return 0.0
    return 2*math.pi*math.sqrt(ei*(mu_c + mu_s)/d)

# =====================================================================================================================
# SIM with bending and with a controlled bearing: round 27's Sim, two things added, nothing in it changed.
class Sim28(Sim):
    def __init__(self, N, kb, ei_s=0.0, ei_c=0.0, law=None, **kw):
        super().__init__(N, kb, **kw); self.ei_s = ei_s; self.ei_c = ei_c; self.law = law; self.ch = 2*a*math.sin(math.pi/N); self.al0 = 2*math.pi/N
    def _bend(self, z, ei):
        """Bending of the chain of masses: the energy is EI (turn at a mass - the circle's turn)^2 / (2 x piece length), summed over the masses."""
        d = np.roll(z, -1) - z; al = np.angle(d*np.conjugate(np.roll(d, 1))); mom = ei/self.ch*(al - self.al0)
        G = (mom - np.roll(mom, -1))*1j*d/np.abs(d)**2
        return G - np.roll(G, 1)
    def _bearing(self):
        if self.law is None: return super()._bearing()
        # the same geometry as round 27's bearing, with a commanded force F (outward on the casing, inward on the cable) added to the standing push
        N = self.N; Ch = self.Wm @ self.zs/N; Cv = self.Wm @ self.vs/N; kk = 2j*math.pi*self.k/N; s = self.s; Pz = self.zc
        for _ in range(4):
            E = np.exp(np.outer(s, kk)); Cz = E @ Ch; Cp = E @ (kk*Ch)
            s = s - (Pz.conjugate()*Cz).imag/(Pz.conjugate()*Cp).imag
        E = np.exp(np.outer(s, kk)); Cz = E @ Ch; Cp = E @ (kk*Ch); self.s = s
        rs = np.abs(Cz); rc = np.abs(Pz); gap = rs - rc; ch = Cz/rs; rh = Pz/rc
        us = rs - a; usd = (ch.conjugate()*(E @ Cv)).real            # the casing's move outward at that place, and its rate following the casing
        F = -self.law["ka"]*us - self.law["ca"]*usd; self.Fctl = F
        Vp = self.l*(-self.p0 + self.kb*gap - F)
        drs = (ch.conjugate()*Cp).real; cross = (Cz.conjugate()*Cp).imag; rsp = drs*rs*rs/cross
        Fc = -Vp*(rsp/rc*1j*rh - rh)
        G = -Vp*(ch + drs/(Pz.conjugate()*Cp).imag*(-1j*Pz))
        Fs = np.conjugate((np.conjugate(G) @ E) @ self.Wm)/N
        self.gap = gap
        return Fc, Fs
    def forces(self):
        ac, as_ = super().forces()
        if self.ei_c: ac = ac + self._bend(self.zc, self.ei_c)/self.mc
        if self.ei_s: as_ = as_ + self._bend(self.zs, self.ei_s)/self.ms
        return ac, as_
def traj(A, z0, ts):
    w, V = np.linalg.eig(A); c = np.linalg.solve(V, z0)
    return (V[None, :, :]*np.exp(np.outer(ts, w))[:, None, :]) @ c

# =====================================================================================================================
# The controlled bearing in LIN.  D_s is the rate seen at a fixed place on the casing, D_c the rate seen riding on the cable, k = m / a.
#   F = k_g (U_c - U_s)                      what is left of a spring across the gap (the magnets' own, or a loop that holds the gap)
#       - k_a (U_s - r) - c_a D_s U_s        the casing held softly to a reference r that does not move with the cable (its place against the Earth), with damping
#       + eta(k) D_c U_c                     a damper that rides with the cable: it pushes the casing with the cable's sideways rate as the cable itself sees it
#   D_s r = (U_c - U_s) / t_i                optional: the reference creeps toward the cable so that the gap centers itself
#   Q = - k_t W_s - c_t D_s W_s              the LIMs holding the casing's place along the ring (where used)
# The force can be late by tau: a Pade form of the delay, of the order given.
WA = 0.03; ZETA = 0.7                  # the soft hold: 0.03 rad/s (a period of 3.5 minutes), damping 0.7 of critical
KA = MU_S*WA**2; CA = 2*ZETA*MU_S*WA
ETA2 = 1.0e11                          # the riding damper: eta = ETA2 k^2 between the two cut-offs, N s
K_LO = 3.0e-5                          # no riding damper for waves longer than 2 pi / K_LO = 209 km
K_HI = 1.0e-3                          # the whole law fades for waves shorter than 2 pi / K_HI = 6.3 km
P_HI = 4                               # how sharply it fades: as (k / K_HI)^(-2 P_HI)
def eta_of(k, eta2=ETA2, k_lo=K_LO, k_hi=K_HI):
    return eta2*k*k*(k*k/(k*k + k_lo*k_lo))**2*hold_of(k, k_hi) if eta2 else 0.0
def hold_of(k, k_hi=K_HI):
    """The law acts on the long waves only: its share at wavenumber k."""
    return 1.0/(1 + (k/k_hi)**2)**P_HI
def pade(tau, n):
    """State-space form of a delay tau (the Pade form of order n)."""
    c = [math.factorial(2*n - j)*math.factorial(n)/(math.factorial(2*n)*math.factorial(j)*math.factorial(n - j)) for j in range(n + 1)]
    den = np.array([c[j]*tau**j for j in range(n, -1, -1)]); num = np.array([c[j]*(-tau)**j for j in range(n, -1, -1)])
    num = num/den[0]; den = den/den[0]
    Ap = np.zeros((n, n)); Ap[0, :] = -den[1:]; Ap[1:, :-1] = np.eye(n - 1); Bp = np.zeros(n); Bp[0] = 1.0
    Dp = num[0]; Cp = num[1:] - num[0]*den[1:]
    return Ap, Bp, Cp, Dp
def closed(m, kb=0.0, ka=KA, ca=CA, eta2=ETA2, k_lo=K_LO, k_hi=K_HI, kg=0.0, ti=0.0, kt=0.0, ct=0.0, tau=0.0, npade=6, eta_on_gap=False, normal="casing", **kw):
    """The closed loop for shape m as z' = A z.  z = (x, x', r if t_i, the delay's states if tau).  Also returns the rows that give F from z."""
    M, C, K = mats28(m, kb, normal=normal, **kw); ds = 1j*m*OM_S; dc = 1j*m*OM_C; eta = eta_of(m/a, eta2, k_lo, k_hi); A8, Mi = first_order(M, C, K)
    hf = hold_of(m/a, k_hi); ka = ka*hf; ca = ca*hf
    sig = EG if eta_on_gap else E0
    fx = np.concatenate((kg*EG - (ka + ca*ds)*E2 + eta*dc*sig, -ca*E2 + eta*sig))          # F = fx . (x, x') + ka r
    qx = np.concatenate((-(kt + ct*ds)*E3, -ct*E3))
    nr = 1 if ti > 0 else 0; npd = npade if tau > 0 else 0; n = 8 + nr + 2*npd; A = np.zeros((n, n), complex); A[:8, :8] = A8
    bF = np.concatenate((np.zeros(4), Mi @ BR)); bQ = np.concatenate((np.zeros(4), Mi @ BT))
    rowF = np.zeros(n, complex); rowF[:8] = fx; rowQ = np.zeros(n, complex); rowQ[:8] = qx
    if nr:
        rowF[8] = ka; A[8, :4] = EG/ti; A[8, 8] = -ds
    if npd:
        Ap, Bp, Cp, Dp = pade(tau, npd)
        for j, (row, b) in enumerate(((rowF, bF), (rowQ, bQ))):
            i0 = 8 + nr + j*npd; A[i0:i0 + npd, i0:i0 + npd] = Ap; A[i0:i0 + npd, :] += np.outer(Bp, row)
            A[:8, i0:i0 + npd] += np.outer(b, Cp); A[:8, :] += Dp*np.outer(b, row)
    else:
        A[:8, :] += np.outer(bF, rowF) + np.outer(bQ, rowQ)
    return A, rowF, rowQ
def rates(A):
    """Eigenvalues with the share of each motion that is across the ring (U_c, U_s) and not along it."""
    w, V = np.linalg.eig(A); x = V[:4, :]; sh = (np.abs(x[0])**2 + np.abs(x[2])**2)/np.maximum((np.abs(x)**2).sum(axis=0), 1e-300)
    return w, sh
def worst(m, **kw):
    """The fastest growth of any motion of shape m, and the slowest decay among the motions that are across the ring."""
    w, sh = rates(closed(m, **kw)[0]); t = w[sh > 0.5]
    return float(w.real.max()), (float(t.real.max()) if len(t) else float("nan"))

# The law that needs the least force (in the mean square) to turn every growing motion of a shape into a decaying one.  It mirrors each growing root
# to the other side and leaves every other motion as it is.  [the standard least-effort result of linear control]
def least_force(m, B4, kb=KB0, tmul=8.0, nt=4000, tau=0.0, **kw):
    A, Mi = first_order(*mats28(m, kb, **kw)); B4 = np.atleast_2d(B4.T).T; nb = B4.shape[1]
    B = np.vstack([np.zeros((4, nb)), Mi @ B4]); w, VL, VR = sl.eig(A, left=True, right=True)
    iu = np.where(w.real > GROWS)[0]
    if len(iu) == 0: return None
    Y = VL[:, iu]; L = w[iu]; Bu = Y.conj().T @ B
    Wg = (Bu @ Bu.conj().T)/(L[:, None] + L.conj()[None, :])
    Kg = B.conj().T @ Y @ np.linalg.solve(Wg, Y.conj().T)            # the forces are -Kg z
    Acl = A - B @ Kg; i0 = iu[np.argmax(w[iu].real)]; z0 = VR[:, i0]/VR[2, i0]; sig = w[i0].real; ts = np.linspace(0, tmul/sig, nt)
    Z = traj(Acl, z0, ts); F = -(Z @ Kg.T); gap = Z[:, 0] - Z[:, 2]
    out = dict(n=len(iu), sig=float(sig), lam=w[i0], F=np.abs(F).max(axis=0), gap=float(np.abs(gap).max()), us=float(np.abs(Z[:, 2]).max()), ws=float(np.abs(Z[:, 3]).max()),
               slip=float(np.abs(Z[:, 3] - Z[:, 1]).max()), cl=float(np.linalg.eigvals(Acl).real.max()), A=A, B=B, Kg=Kg, coup=float(np.abs(Bu).max()/np.linalg.norm(Y[:, np.argmax(w[iu].real)])))
    return out
def delayed(A, B, Kg, tau, npd=6, slow=None):
    """The fastest growth with the forces -Kg z late by tau (Pade form).  slow: count only the motions slower than this, rad/s."""
    n = A.shape[0]; nb = B.shape[1]; Ap, Bp, Cp, Dp = pade(tau, npd); N = n + nb*npd; AA = np.zeros((N, N), complex); AA[:n, :n] = A
    for j in range(nb):
        i0 = n + j*npd; row = np.zeros(N, complex); row[:n] = -Kg[j]
        AA[i0:i0 + npd, i0:i0 + npd] = Ap; AA[i0:i0 + npd, :] += np.outer(Bp, row); AA[:n, i0:i0 + npd] += np.outer(B[:, j], Cp); AA[:n, :] += Dp*np.outer(B[:, j], row)
    w = np.linalg.eigvals(AA)
    if slow: w = w[np.abs(w) < slow]
    return float(w.real.max())

# FLAT in space: a straight strip of cable and casing of length Ls with N points, the ends joined, derivatives taken with Fourier sums.
# The law can differ from place to place, which the one-shape-at-a-time models cannot do.
class Strip:
    def __init__(self, Ls=192.5e3, N=385):
        assert N % 2 == 1                                                # an odd count, so that every wave on the grid has its mirror
        self.Ls = Ls; self.N = N; self.x = np.arange(N)*Ls/N; self.k = 2*np.pi*np.fft.fftfreq(N, Ls/N); I = np.eye(N)
        self.op = lambda f: np.real(np.fft.ifft(f[:, None]*np.fft.fft(I, axis=0), axis=0))
        k = self.k
        self.D1 = self.op(1j*k); self.D2 = self.op(-k*k); self.D4 = self.op(k**4)
    def matrix(self, kb_x, on_x, ka=KA, ca=CA, eta2=ETA2, k_lo=K_LO, k_hi=K_HI, ei_s=EI_S0, ei_c=EI_C0, v=None):
        """z = (u_c, u_c', u_s, u_s').  kb_x: the gap spring at each point.  on_x: 1 where the law (soft hold and riding damper) acts, 0 where it is dead."""
        N = self.N; v = VREL if v is None else v; Z = np.zeros((N, N)); I = np.eye(N)
        H = self.op(np.array([eta_of(abs(kk), eta2, k_lo, k_hi) for kk in self.k])); KB = np.diag(kb_x); ON = np.diag(on_x)
        HF = self.op(np.array([hold_of(abs(kk), k_hi) for kk in self.k]))
        # F = KB (u_c - u_s) + ON [ HF (-ka u_s - ca u_s') + H (u_c' + v D1 u_c) ]
        Fuc = KB + ON @ H @ (v*self.D1); Fvc = ON @ H; Fus = -KB - ka*(ON @ HF); Fvs = -ca*(ON @ HF)
        Lc = -(MU_C*v*v - T0)*self.D2 - ei_c*self.D4                    # mu_c u_c'' = Lc u_c - 2 mu_c v D1 u_c' - F
        A = np.block([[Z, I, Z, Z], [(Lc - Fuc)/MU_C, (-2*MU_C*v*self.D1 - Fvc)/MU_C, -Fus/MU_C, -Fvs/MU_C],
                      [Z, Z, Z, I], [Fuc/MU_S, Fvc/MU_S, (-ei_s*self.D4 + Fus)/MU_S, Fvs/MU_S]])
        return A
    def growth(self, *a_, **kw): return float(np.linalg.eigvals(self.matrix(*a_, **kw)).real.max())

# =====================================================================================================================
MSCAN = sorted(set(int(round(x)) for x in np.logspace(0, 6.5, 300)))
def scan(kb, **kw):
    """Growth over the shapes 1 to 3 million.  Returns the grid's rates, the shortest growing shape (refined), and the fastest."""
    g = np.array([g28(m, kb, **kw) for m in MSCAN]); iu = np.where(g > GROWS)[0]
    if len(iu) == 0: return g, None, None
    i = iu[-1]; lo = MSCAN[i]; hi = MSCAN[i + 1] if i + 1 < len(MSCAN) else lo
    while hi - lo > max(1, lo//2000):
        mid = (lo + hi)//2
        if g28(mid, kb, **kw) > GROWS: lo = mid
        else: hi = mid
    j = int(np.argmax(g)); ms_ = np.unique(np.linspace(MSCAN[max(j - 1, 0)], MSCAN[min(j + 1, len(MSCAN) - 1)], 41).astype(int)); gf = [g28(m, kb, **kw) for m in ms_]; jj = int(np.argmax(gf))
    return g, lo, (int(ms_[jj]), float(gf[jj]))
SHOW = (1, 2, 3, 4, 8, 16, 64, 250, 1000, 4000, 16000, 64000, 250000, 1000000)

def part_a():
    part("PART A.  Bending stiffness and damping")
    head("A0. Checks before anything is added")
    r27 = [g28(m, 1e3, ei_s=0, ei_c=0, ea_s=0) for m in range(1, 9)]
    P("  [LIN] With no bending and the casing free along the ring this tool gives round 27's figures: the shift's e-fold time %.1f s (round 27: 943 s) ; shapes 1 to 8: %s minutes"
      % (1/r27[0], ", ".join("%.1f" % (1/g/60) for g in r27)))
    assert abs(1/r27[0] - 943.4) < 0.5 and [round(1/g/60, 1) for g in r27] == [15.7, 11.2, 9.9, 9.2, 8.7, 8.3, 7.9, 7.5]
    lhs = T0*MT; rhs = MU_C*MU_S*VREL**2
    P("  [LIN] The short-shape test: T (m_cable + m_casing) = %.3e against m_cable m_casing (relative speed)^2 = %.3e (round 27: 7.893e16 against 9.727e16).  It fails by %.0f %%." % (lhs, rhs, 100*(rhs/lhs - 1)))
    chk = []
    for m, kb in ((4000, 1e13), (64000, 1e13), (200000, 1e13), (4000, 1e7), (16000, 1e7), (30000, 1e7)):
        gl = g28(m, kb); gf = flat_spring(m/a, kb); chk.append((m, kb, gl, gf))
    P("  [LIN against FLAT] growth in 1/s, with bending (casing %.2e, cable %.3e N m2): " % (EI_S0, EI_C0) + " ; ".join("shape %d, k_b %.0e: %.4g and %.4g" % c for c in chk))
    P("     FLAT is the straight string the book session used, with the bearing's spring and bending added.  The two agree where the wave is short against the ring's radius.")
    assert all(abs(c[2] - c[3]) < 0.02*max(c[3], 1e-3) for c in chk)
    # SIM against LIN with bending.  The masses can hold shapes up to 16 waves, where the real stiffness does nothing, so the test uses a stiffness made large enough to matter.
    EIT = 2e23; amp = {m: np.array([1, 0, 1, 0, 0, 0, 0, 0], complex) for m in range(2, 9)}; errs = {}; ts3 = np.arange(0, 1500.1, 300.0)
    lin = {m: traj(first_order(*mats28(m, 1e3, ei_s=EIT, ei_c=EIT, ea_s=0))[0], amp[m], ts3) for m in amp}
    lin0 = {m: traj(first_order(*mats28(m, 1e3, ei_s=0, ei_c=0, ea_s=0))[0], amp[m], ts3) for m in amp}
    for N in (49, 99):
        S = Sim28(N, 1e3, ei_s=EIT, ei_c=EIT); S.set_shapes(amp); S.forces(); e0 = np.abs(np.concatenate(S.forces())).max(); _, X3, _ = S.run(1500.0, 300.0, ms_=tuple(range(2, 9)))
        errs[N] = {m: float(np.abs(X3[m] - lin[m][:, :4]).max()/np.abs(X3[m]).max()) for m in amp}
    off = {m: float(np.abs(lin0[m][:, :4] - lin[m][:, :4]).max()/np.abs(lin[m][:, :4]).max()) for m in amp}
    P("  [SIM against LIN, bending on] A bending stiffness of %.0e N m2 in both bodies (far above the real one, so that it matters at the shapes 99 masses can hold)." % EIT)
    P("     Shapes 2 to 8 started together at 1 m, 25 minutes.  Largest difference between SIM and LIN, as a share of the largest amplitude:")
    for N, e in errs.items(): P("       %d masses: " % N + "  ".join("shape %d %.2f %%" % (m, 100*v) for m, v in e.items()))
    P("     The same run in LIN without the bending differs from LIN with it by: " + "  ".join("shape %d %.0f %%" % (m, 100*v) for m, v in off.items()))
    P("     So the bending terms are in SIM and LIN alike, and SIM would have shown an error in them.  With the real stiffness the test is blind: the real bending acts only at")
    P("     shapes of 100,000 waves and more, and 99 masses cannot hold those.  Every bending result below with the real stiffness is [LIN], checked against FLAT.")
    OUT["A0"] = dict(r27_efold_s=[1/g for g in r27], short_test=dict(lhs=lhs, rhs=rhs), lin_flat=chk, sim_err=errs, bending_matters=off)
    P("  (%.0f s so far)" % (time.time() - T_START))

    head("A1. The figures for bending")
    import sled_passage_simulation as sps
    tr = sps.truss(10.0, 0.1); cab = sps.cable_properties()
    P("""  Casing: %.3e N m2.  [REPOSITORY] It is the figure of sled_passage_simulation.truss(10 m deep, a tenth of the casing's 12,000 kg/m in the two chords, CNT at 500 GPa):
     E x (chord area %.3f m2) x (5 m)^2.  docs/sideways_hold_track_straightness_2026-12.md uses it as 8.82e12.  The book gives no figure for the casing's stiffness (Chapter 16: not computed).
     The same truss carries E x chord area = %.3e N along its length.  [ASSUMED, swept] This round pairs the two, because a casing whose pieces are free to slide along the ring
     (round 27's base case) cannot also bend as one beam: in LIN it gets out of bending by sliding.  With the casing free along the ring the shapes 1 to 8 grow in %s minutes ;
     with %.2e N they grow in %s minutes.  The truss is also soft in shear (%.2e N), which the model leaves out ; it matters for waves shorter than about %.0f m.
  Cable: %.3e N m2.  [BOOK, Section 3.3: E I with I = a^4 / 12 = %.0f m4 for the 7.39 m square, 500 GPa]  The repository's cable_properties() gives the same.
     [ASSUMED] That is a solid section.  A cable laid up from yarns that can slide over one another would bend far more easily.  Swept from 0 to this figure."""
      % (tr["EI"], 0.1*12000/1700, tr["EI"]/25.0, ", ".join("%.1f" % (1/g28(m, 1e3, ea_s=0, ei_s=0, ei_c=0)/60) for m in range(1, 9)), EA_S0,
         ", ".join("%.1f" % (1/g28(m, 1e3)/60) for m in range(1, 9)), tr["GA"], 2*math.pi*math.sqrt(tr["EI"]/tr["GA"]), cab["EI"], cab["I"]))
    assert abs(tr["EI"]/EI_S0 - 1) < 1e-3 and abs(cab["EI"]/EI_C0 - 1) < 1e-9
    OUT["A1"] = dict(EI_s=EI_S0, EA_s=EA_S0, EI_c=EI_C0, GA_truss=tr["GA"])

    head("A2. A bearing that holds the gap rigidly: the wavelength below which bending steadies the ring  [FLAT formula, checked against LIN]")
    P("  With the cable and the casing moving as one, a wave of wavenumber k grows when  m_cable m_casing v^2 > (T + EI k^2)(m_cable + m_casing), EI being the two stiffnesses added.")
    P("  Shorter than the cut-off nothing grows.  Longer, everything does.  The fastest growth is at 1.41 times the cut-off wavelength.")
    P("  casing EI (N m2) | cable EI (N m2) | steady below this wavelength | waves around the ring | fastest growth: e-fold time | at wavelength")
    A2 = {}
    for es, ec, tag in ((0, 0, ""), (EI_S0, 0, ""), (0.1*EI_S0, EI_C0, ""), (EI_S0, 0.01*EI_C0, ""), (EI_S0, 0.1*EI_C0, ""), (EI_S0, EI_C0, "   the figures as they stand"), (10*EI_S0, EI_C0, ""), (100*EI_S0, EI_C0, ""), (1000*EI_S0, EI_C0, "")):
        lc = cut_rigid(es + ec); kf = (2*math.pi/lc)/math.sqrt(2) if lc else None; gf = flat_rigid(kf, es + ec) if lc else None
        A2["%.2e,%.2e" % (es, ec)] = dict(cut_m=lc, fastest=gf)
        P("  %14.2e   | %13.3e   | %s | %s | %s | %s%s" % (es, ec, ("%10.0f m" % lc).rjust(28) if lc else "nothing is steady".rjust(28), ("%12.0f" % (LR/lc)).rjust(21) if lc else " "*21,
                                                     ("%.0f ms" % (1e3/gf)).rjust(27) if lc else "faster without limit".rjust(27), ("%.0f m" % (2*math.pi/kf)) if lc else "-", tag))
    lc0 = cut_rigid(EI_S0 + EI_C0); m0 = LR/lc0
    gl = [g28(int(m0*f), 1e14) for f in (0.90, 0.97, 1.03, 1.10)]
    P("  [LIN, k_b 1e14] around the cut-off of the figures as they stand (%.0f waves): growth at 0.90, 0.97, 1.03 and 1.10 times that many waves: %s 1/s.  LIN puts the cut-off in the same place." % (m0, ", ".join("%.3g" % g for g in gl)))
    assert gl[1] > GROWS and gl[2] < GROWS
    P("  So bending does steady the shortest shapes, and only those: waves shorter than about %.0f m.  The casing's truss adds little to the cable's own stiffness (%.0f m with the cable's alone)." % (lc0, cut_rigid(EI_C0)))
    P("  To bring the cut-off up to 10 km the two together would have to be %.0f times stiffer ; to reach the oval, %.1e times." % ((10e3/lc0)**2, (LR/2/lc0)**2))
    OUT["A2"] = dict(table=A2, cut_m=lc0, cut_waves=m0)

    head("A3. A bearing that holds the gap with a spring: the bearing's stiffness sets the cut-off before bending does  [LIN]")
    P("""  The bearing's stiffness has no figure in the book.  [ASSUMED, swept] k_b, N/m for each meter of gap and each meter of ring.  For scale: the two support tracks' own
  stiffness is about %.2e N/m2 (negative, the pull falls as the gap opens ; from the log of bearing_electrical.py, not recomputed here), and a loop that holds the gap
  to %.0f mm under the %.0f kN/m of a launch needs about %.0e N/m2.
  A soft spring lets the cable's short waves run under the casing without taking the casing along, and those shapes do not grow.  Stiffer, and more of them grow, and faster.
  k_b (N/m2) | shortest shape that grows: waves | wavelength | fastest growth: e-fold time | at wavelength | shapes that grow""" % (K_MAG, 1e3*GAP_LAUNCH, F_COMP/1e3, F_COMP/GAP_LAUNCH))
    A3 = {}
    for kb in (1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e14):
        g, mc, (mf, gf) = scan(kb); A3["%.0e" % kb] = dict(cut_waves=mc, cut_m=LR/mc, fastest=gf, fastest_waves=mf, rates=g.tolist())
        P("  %9.0e  | %31d | %10s | %27s | %13s | %s" % (kb, mc, lam_fmt(LR/mc), tfmt(gf), lam_fmt(LR/mf), "every shape from the shift down to that wavelength" if (g[:np.where(g > GROWS)[0][-1] + 1] > GROWS).all() else "with gaps (see the log)"))
    OUT["A3"] = A3
    P("  The longest wavelength that is steady with no control is therefore not one figure.  It is %s if the bearing is as stiff as 1e7 N/m2, %s at 1e5, and %.0f m if the bearing"
      % (lam_fmt(A3["1e+07"]["cut_m"]), lam_fmt(A3["1e+05"]["cut_m"]), lc0))
    P("  is rigid.  Everything longer grows.  A bearing loose enough to steady the shapes of a few kilometers is too loose to hold a 100 mm gap through a launch.")
    P("  (At 1e9 the cut-off is shorter than the rigid bearing's: there the casing's bounce on the spring keeps time with the cable's waves, and bending has to work against both.)")
    P("  (%.0f s so far)" % (time.time() - T_START))

    head("A4. The growth time of each shape, with the bending as it stands  [LIN]")
    P("  e-fold times.  'none' = does not grow.  Casing %.2e N m2 and %.2e N along its length, cable %.3e N m2." % (EI_S0, EA_S0, EI_C0))
    P("  waves around the ring | wavelength | " + " | ".join("k_b %.0e" % kb for kb in (1e5, 1e6, 1e7, 1e8, 1e14)) + " | no bending, k_b 1e7 | casing free along the ring, k_b 1e7")
    A4 = {}
    for m in SHOW:
        row = [g28(m, kb) for kb in (1e5, 1e6, 1e7, 1e8, 1e14)] + [g28(m, 1e7, ei_s=0, ei_c=0), g28(m, 1e7, ea_s=0)]; A4[m] = row
        P("  %21d | %10s | " % (m, lam_fmt(LR/m)) + " | ".join(tfmt(g).rjust(8) for g in row[:5]) + " | " + tfmt(row[5]).rjust(19) + " | " + tfmt(row[6]).rjust(10))
    P("  The long shapes are not touched by bending or by the bearing's stiffness.  The last column shows the sliding casing getting out of bending: slow growth at every short shape.")
    OUT["A4"] = {str(k): v for k, v in A4.items()}

    head("A5. Damping in the bearing and in the structure  [LIN]")
    P("  A damper across the gap: a force against the rate at which the gap changes, as measured at a fixed place on the casing.  c_b in N s/m2: N on each meter of ring for each m/s of gap rate.")
    P("  For scale, the damper that would just stop the casing bouncing on a 1e7 N/m2 spring is %.1e N s/m2.  k_b = 1e7.  e-fold times:" % (2*math.sqrt(1e7*MU_C*MU_S/MT)))
    msd = (1, 2, 4, 8, 64, 1000, 8000, 16000, 30000, 64000, 250000)
    P("  c_b (N s/m2) | " + " | ".join(("%d" % m).rjust(8) for m in msd))
    A5 = {}
    for cb in (0.0, 1e1, 1e3, 1e5, 1e6, 1e7, 1e8):
        row = [g28(m, 1e7, cb=cb) for m in msd]; A5["%.0e" % cb] = row
        P("  %11.0e  | " % cb + " | ".join(tfmt(g).rjust(8) for g in row))
    P("  The same with a soft bearing, k_b = 1e5:")
    for cb in (0.0, 1e3, 1e5, 1e7):
        row = [g28(m, 1e5, cb=cb) for m in msd]; A5["soft,%.0e" % cb] = row
        P("  %11.0e  | " % cb + " | ".join(tfmt(g).rjust(8) for g in row))
    P("""  A damper in the bearing does nothing for the long shapes, slows the fastest ones a little, and makes every short shape that was steady grow.  It is round 27's finding
  for the lines over again.  The cable's slow wave runs past the casing at %.0f m/s, slower than the cable itself (%.0f m/s).  Seen from the casing it is a wave whose energy
  falls as it grows, so a damper that takes energy out, fixed to the casing, feeds it.  Above the wave speed (%.0f m/s) every damper fixed to the casing does this.""" % (VREL - C_WAVE, VREL, C_WAVE))
    P("  Damping inside the structure, as (stiffness in bending) x (time) x (rate of bending).  k_b = 1e7.  e-fold times:")
    P("  where, time            | " + " | ".join(("%d" % m).rjust(8) for m in msd))
    for nm, kw in (("casing, 1 ms", dict(cs=1e-3)), ("casing, 0.1 s", dict(cs=0.1)), ("cable, 1 ms", dict(cc=1e-3)), ("cable, 0.1 s", dict(cc=0.1)), ("both, 0.1 s", dict(cs=0.1, cc=0.1))):
        row = [g28(m, 1e7, **kw) for m in msd]; A5[nm] = row
        P("  %-22s | " % nm + " | ".join(tfmt(g).rjust(8) for g in row))
    P("  Damping in one body's bending alone makes the steady short shapes grow, slowly: each body's waves are the falling-energy kind when seen from the other.  With both, the")
    P("  short shapes stay steady.  It acts only at wavelengths where bending matters at all.  No damping of any kind tried here steadies a shape that grows without it.")
    OUT["A5"] = A5

    head("A6. Where 9,529 kg/m against 10,665 kg/m comes from")
    Tb = R.CABLE_TENSION; mu_fixed = Tb*MU_C/(MU_C*VREL**2 - Tb)
    f = lambda mu: balance(mu)[1]*(MU_C + mu) - MU_C*mu*VREL**2
    mu_bal = brentq(f, 6000.0, 12000.0); mu_lin = brentq(lambda mu: g28(1000, 1e7, mu_s=mu, ei_s=0, ei_c=0, ea_s=0) - GROWS, 6000.0, 12000.0, xtol=0.5)
    P("""  The test is T (m_cable + m_casing) > m_cable m_casing v^2.  Solved for the casing's mass it is  m_casing < T m_cable / (m_cable v^2 - T).
  With the tension held at the book's %.1f GN while the casing is made lighter:        %.0f kg/m.   (the book session's hand figure: 9,529)
  With the tension recomputed from the cable's own balance at the same speed:          %.0f kg/m.   (LIN's own threshold at 1,000 waves, which is round 27's figure: %.0f ;
                                                                                                    the %.0f kg/m between them is the ring's curve, which the test leaves out)
  A lighter casing presses less on the cable, and at the same speed the cable's tension has to take up the difference: T = a [ m_cable (v_cable^2 / a - g) - m_casing g_net ].
  At 10,665 kg/m that is %.1f GN, not %.1f GN.  Both figures are the same test.  Neither is a design: the first leaves the ring out of balance, the second takes the cable
  to %.1f GPa, above its 12.5 GPa.  Part C does it properly, with the cable resized by the book's quadratic."""
      % (Tb/1e9, mu_fixed, mu_bal, mu_lin, mu_bal - mu_lin, balance(mu_lin)[1]/1e9, Tb/1e9, balance(mu_lin)[1]/R.CABLE_AREA/1e9))
    assert abs(mu_fixed - 9529) < 3 and abs(mu_lin - 10665) < 3 and abs(mu_bal - 10673) < 3
    OUT["A6"] = dict(fixed_T=mu_fixed, balanced_T=mu_bal, lin=mu_lin, T_at_limit=balance(mu_bal)[1])

# =====================================================================================================================
MB = (1, 2, 3, 4, 5, 6, 8, 16, 64, 250, 1000, 4000)
MLAW = (1, 3, 5, 6, 16, 64, 250, 1000, 2500, 4000, 16000, 64000, 250000)
MALL = sorted(set(int(round(x)) for x in np.logspace(0, 6, 61)))
KB_B1 = 1.0e5                          # the spring under the one-shape-at-a-time law of B1 (the gap swings do not depend on it ; the sums are better behaved with a soft one)
def lam_small(x):
    return "%.2f mm" % (1e3*x) if x < 0.01 else "%.0f mm" % (1e3*x) if x < 1 else "%.1f m" % x
def grow_all(lo=100, **kw):
    """The fastest growth over the shapes from lo waves to a million, and where."""
    return max((worst(m, **kw)[0], m) for m in MALL if m >= lo)
def law_row(**kw): return [worst(m, **kw) for m in MLAW]
def resp(m, z0, **kw):
    """The closed loop's answer to a start z0 (8 numbers): the largest force, gap change and casing move, and the time for the slowest motion across the ring to fall to half."""
    A, rowF, _ = closed(m, **kw); w, sh = rates(A); t = w[sh > 0.5]; slow = -t.real.max()
    T = 6/max(slow, 1e-4); ts = np.linspace(0, T, 6000); Z = traj(A, z0, ts); F = Z @ rowF
    return dict(F=float(np.abs(F).max()), gap=float(np.abs(Z[:, 0] - Z[:, 2]).max()), us=float(np.abs(Z[:, 2]).max()), half=math.log(2)/slow if slow > 0 else float("inf"))

def part_b():
    part("PART B.  The levitation as a controlled force")
    head("B0. What the book's bearing is rated for (read from Chapters 7 and 9 ; nothing here is computed)")
    P("""  Casing weight on the bearing: %.1f kN/m.  Gap: %.0f mm.  A launch moves the casing up to %.0f mm ; the worst single failure simulated moves it %.0f mm ; beyond %.0f mm the protection acts.  [7.5, 7.7]
  Support tracks: two, each built for 245.5 kN/m, which is 2.6 times the casing's whole weight ; rating 341 kN/m.  The spare is a local allowance for a parked load ; it cannot be used
     all around the ring at once.  Their coils are persistent loops a kilometer long, trimmed slowly.  Two loops to a track, four in all.  [7.5, 7.6]
  Compensation tracks: two that pull the casing up and two that pull it down, 199 kN/m each in the heaviest launch, rating 287 kN/m.  Coils 25 m long in twenty staggered sets,
     current up in %.0f ms, 'at the kilohertz rate of the gap sensors'.  Their leads are sized for pulses.  [7.5, 7.6, 7.7]
  No figure in the book for: the gap sensors' accuracy, the loop's bandwidth, the bearing's stiffness or damping, a sensor of the casing's own position or acceleration.  [7.7: 'beyond the scope']
  LIMs: 88,946 sites 500 m apart, two LIMs each, peak thrust about 1,230 N each: %.2f N along the ring for each meter, at the most.  Their force across the gap is an open item.  [9.5, 7.5]
  [ASSUMED] In what follows the fast loop of the coils is taken to give the force that is asked of it, after a delay.  The magnets' own pull-in is inside that loop.
  [ASSUMED, both shown where it matters] The bearing's standing push follows the casing's curve, as in SIM.  Round 27's LIN had it follow each body's own curve.  With a spring
  across the gap the two are the same to four digits.  With the gap left free they differ, and SIM sides with the first (B4)."""
      % (P0/1e3, 1e3*GAP, 1e3*GAP_LAUNCH, 1e3*GAP_FAIL, 1e3*GAP_PLAN, 1e3*T_COIL, LIM_N))

    head("B1. What a force between the cable and the casing can reach, one shape at a time  [LIN]")
    P("""  A force between the cable and the casing pushes the two apart or together.  It cannot push the ring as a whole: the two pushes are equal and opposite.  It can steady a shape
  only by changing where the cable and the casing sit against each other, which changes what gravity and the cable's motion then do.  Across the gap that room is %.0f mm.
  Along the ring (the LIMs) there is no such limit: the casing can slide along the cable.
  The table takes each shape's growing motion at 1 m of casing amplitude, on a bearing that holds the gap with a spring, and applies the law that turns the growth into decay
  with the least force (it mirrors the growing root and touches nothing else).  It is one law for each shape, and it uses the whole state of that shape.
  shape | e-fold   | BEARING (a force across the gap)                                 | LIMs (a force along the ring)
        | time     | gap swing for 1 m | largest amplitude it can catch within       | thrust for 1 m | casing slides  | largest amplitude  | delay it
        |          |                   | %.0f mm of gap ; within %.0f mm                 |                | along, for 1 m | within %.2f N/m    | stands""" % (1e3*GAP, 1e3*GAP_PLAN, 1e3*GAP_FAIL, LIM_N))
    B1 = {}
    for m in MB:
        r = least_force(m, BR, kb=KB_B1, normal="casing"); t = least_force(m, BT, kb=KB_B1, normal="casing"); assert r["cl"] < 1e-6 and t["cl"] < 1e-6
        dl = "-"
        if m <= 8:
            ok = [tau for tau in (1.0, 3.0, 10.0, 30.0, 60.0, 120.0, 300.0) if delayed(t["A"], t["B"], t["Kg"], tau, slow=0.05) < GROWS]; dl = ("%.0f s" % max(ok)) if ok else "under 1 s"
        B1[m] = dict(efold=1/r["sig"], F_gap=float(r["F"][0]), gap=r["gap"], F_lim=float(t["F"][0]), slide=t["ws"], delay=dl)
        P("  %5d | %8s | %11.3g m     | %12s ; %12s                 | %10.3g N/m | %9.1f m    | %18s | %s"
          % (m, tfmt(r["sig"]), r["gap"], lam_small(GAP_PLAN/r["gap"]), lam_small(GAP_FAIL/r["gap"]), t["F"][0], t["ws"], lam_small(LIM_N/t["F"][0]), dl))
    ro = least_force(1, BR, kb=KB_B1, normal="cable"); r7 = least_force(64, BR, kb=1e7, normal="casing")
    P("""  Read it this way.  To steady 1 m of the shift with the bearing, the gap would have to swing %.0f m.  The bearing has %.0f mm.  For the shapes of 64 waves and more the gap has to
  swing about 1.6 to 1.9 times the amplitude being caught, so the bearing can catch a short shape only while it is under about %.0f mm (or %.0f mm with the whole failure allowance).
  The force is not the limit.  It is close to the spring's own force over that swing: the law works by letting go of the gap.
  The LIMs are the other way round.  They hold the long shapes with little thrust, by sliding the casing tens of meters along the ring for each meter of shape, and they run
  out as the square of the number of waves.  'Delay it stands' counts only the slow motions (under 0.05 rad/s) ; a real loop needs a filter to keep it off the fast ones.  [not modeled]
  [swept] The spring under the law: %.0e N/m2 here.  With 1e7 the swing at 64 waves is %.2f m against %.2f m.  With the standing push along each body's own curve the shift needs %.0f m."""
      % (B1[1]["gap"], 1e3*GAP, 1e3*GAP_PLAN/1.7, 1e3*GAP_FAIL/1.7, KB_B1, r7["gap"], B1[64]["gap"], ro["gap"]))
    OUT["B1"] = {str(k): v for k, v in B1.items()}
    P("  (%.0f s so far)" % (time.time() - T_START))

    head("B2. Laws that are the same at every place on the ring  [LIN]")
    P("""  The law above is a different sum for every shape.  A bearing is built of controllers that each see their own stretch of ring, so the search was for one law that is the same
  everywhere.  The family searched (it is written out in the tool, above 'def closed'):
     a spring across the gap ; a damper across the gap ; a soft hold of the casing to its place against the Earth, with damping ; a damper that rides with the cable ;
     a reference that creeps toward the cable so that the gap centers itself.
  Each row gives, by shape, the e-fold time of the fastest growth ('none' = nothing grows).
  law                                                        | """ + " | ".join(("%d" % m).rjust(8) for m in MLAW))
    rows = (("1. spring across the gap, 1e7 N/m2 (holds the gap)", dict(kb=1e7, ka=0, ca=0, eta2=0)),
            ("2. the same with a gap damper, 1e5 N s/m2", dict(kb=1e7, ka=0, ca=0, eta2=0, cb=1e5)),
            ("3. no stiffness at all (a constant push)", dict(ka=0, ca=0, eta2=0)),
            ("4. soft hold of the casing, nothing on the gap", dict(eta2=0)),
            ("5. soft hold and the riding damper  (THE LAW)", dict()),
            ("6. THE LAW, push along each body's own curve", dict(normal="cable")),
            ("7. THE LAW, the damper on the gap's rate instead", dict(eta_on_gap=True)),
            ("8. THE LAW with a spring of 1 N/m2 left on the gap", dict(kg=1.0)),
            ("9. THE LAW with 100 N/m2 left on the gap", dict(kg=100.0)),
            ("10. THE LAW with 1e4 N/m2 left on the gap", dict(kg=1e4)),
            ("11. THE LAW with -10 N/m2 left on the gap", dict(kg=-10.0)),
            ("12. THE LAW with -100 N/m2 left on the gap", dict(kg=-100.0)),
            ("13. THE LAW, gap centered over 3 hours", dict(ti=1e4)),
            ("14. THE LAW, gap centered over 12 days", dict(ti=1e6)))
    B2 = {}
    for nm, kw in rows:
        r = law_row(**kw); B2[nm] = [x[0] for x in r]
        P("  %-58s | " % nm + " | ".join(tfmt(x[0]).rjust(8) for x in r))
    r = law_row()
    P("  THE LAW: the slowest motion across the ring dies away in   | " + " | ".join((tfmt(-x[1]) if x[1] < -GROWS else "-").rjust(8) for x in r))
    B2["decay"] = [x[1] for x in r]
    g15 = sorted((worst(m)[0] for m in (1, 2, 3, 4, 5)), reverse=True); g664 = sorted(worst(m)[0] for m in (6, 8, 16, 32, 64)); assert grow_all()[0] < GROWS
    P("""  THE LAW is:  F = - k_a (the casing's move outward from its place) - c_a (its rate) + eta (the cable's sideways rate as seen riding on the cable),
  with k_a = %.1f N/m2 and c_a = %.0f N s/m2 (the casing on a hold of period %.1f minutes, damping %.1f of critical), and eta = %.0e N s x (wavenumber)^2 for waves between
  %.1f km and %.0f km, fading outside.  F pushes the casing outward and the cable inward.  The whole law fades for waves shorter than %.1f km.
  What it does:
    - Shapes of 100 waves and more (%.0f km and shorter) do not grow.  Between about 1,000 and 4,000 waves (11 to 44 km) the cable's waves die away in minutes.
    - Shapes of 6 to 64 waves grow over %s to %s, where the sprung bearing has them growing in 1.5 to 8 minutes.  With the standing push along each body's own
      curve they do not grow at all (row 6).  Which of the two the real magnets do is not known here.  [ASSUMED]
    - Shapes 1 to 5 still grow, in %s to %s.  They are the cable's own, under gravity, and no push against the casing reaches them (B1).
    - It does not hold the gap.  Rows 8 to 14: any spring left on the gap, of either sign, and any centering of the gap brings growth back, the faster the stronger.
  The reason is in rows 1 and 3.  The growth of the short shapes is made by the casing's mass being tied to the cable across the gap.  Untie it and that growth is gone.  What is
  left is a cable that carries its own waves and a casing that drifts (row 3: the free casing slides downhill along a tilted cable).  The law holds the casing to the Earth
  instead of to the cable, and uses the casing's inertia to damp the cable."""
      % (KA, CA, 2*math.pi/WA/60, ZETA, ETA2, 2*math.pi/K_HI/1e3, 2*math.pi/K_LO/1e3, 2*math.pi/K_HI/1e3, LR/100/1e3, tfmt(g664[-1]), tfmt(g664[0]), tfmt(g15[0]), tfmt(g15[-1])))
    P("  [swept] The law's own figures.  'ok' = no shape from 100 waves to a million grows ; otherwise the fastest growth and its shape.")
    B2s = {}
    for nm, kws in (("hold period", [("%.0f s" % (2*math.pi/w), dict(ka=MU_S*w*w, ca=2*ZETA*MU_S*w)) for w in (0.003, 0.01, 0.03, 0.1, 0.3, 1.0)]),
                    ("hold damping", [("%.1f" % z, dict(ca=2*z*MU_S*WA)) for z in (0.0, 0.1, 0.3, 0.7, 2.0)]),
                    ("riding damper, N s", [("%.0e" % e, dict(eta2=e)) for e in (1e9, 1e10, 1e11, 1e12, 1e13)]),
                    ("damper's long limit", [("%.0f km" % (2*math.pi/k/1e3), dict(k_lo=k)) for k in (1e-5, 3e-5, 1e-4, 3e-4)]),
                    ("law's short limit", [("%.1f km" % (2*math.pi/k/1e3), dict(k_hi=k)) for k in (3e-4, 1e-3, 3e-3, 1e-2)])):
        out = []
        for tag, kw in kws:
            g, m = grow_all(**kw); out.append("%s: %s" % (tag, "ok" if g < GROWS else "%s at %d waves" % (tfmt(g), m))); B2s["%s %s" % (nm, tag)] = g
        P("     %-20s " % nm + " | ".join(out))
    OUT["B2"] = dict(rows=B2, shapes=MLAW, sweep=B2s, ka=KA, ca=CA, eta2=ETA2, k_lo=K_LO, k_hi=K_HI)
    P("""  How the family was searched: by hand from the flat-string algebra, and with a blind search over twelve gains on the casing's move and on the gap (their rates, and their
  slopes along the ring).  The blind search was run outside this tool.  Its measure of success turned out to be blunt (motions along the ring that no law across the gap touches
  sat at its floor), so it proves nothing either way.  The laws it settled on were laws with nothing on the gap.  Whether some law of this kind holds the gap and steadies the
  ring is not known.  B1's law for one shape at a time says that any such law has to let the gap swing by more than the amplitude it is correcting.""")
    P("  (%.0f s so far)" % (time.time() - T_START))

    head("B3. What THE LAW needs  [LIN]")
    P("  How much force and how much gap, for a wave 10 mm high on the cable under a casing that sits in its place.")
    P("  shape | wavelength | riding damper | largest force | of the casing's weight | of the compensation tracks' %.0f kN/m | largest gap change | casing moves | the wave halves in" % (F_COMP/1e3))
    B3 = {}; fmax = gmax = 0.0
    for m in (1000, 2500, 4000, 6000):
        for e2 in (1e10, 1e11, 1e12):
            r = resp(m, np.array([0.01, 0, 0, 0, -1j*m*OM_C*0.01, 0, 0, 0], complex), eta2=e2); B3["%d,%.0e" % (m, e2)] = r
            if e2 == ETA2: fmax = max(fmax, r["F"]); gmax = max(gmax, r["gap"])
            P("  %5d | %10s | %9.0e N s%s | %7.1f N/m | %19.3f %%  | %33.4f %%  | %15.1f mm | %9.1f mm | %s"
              % (m, lam_fmt(LR/m), e2, "*" if e2 == ETA2 else " ", r["F"], 100*r["F"]/P0, 100*r["F"]/F_COMP, 1e3*r["gap"], 1e3*r["us"], tfmt(math.log(2)/r["half"])))
    P("""  (* the law as set.)  The force is small: %.2f %% of the casing's weight at the most for a 10 mm wave.  The law uses almost none of the bearing's spare lift.
  The cost is in the gap.  The damper works by moving the casing against the cable's wave, and the casing has nothing else to push on.  Damp the wave quickly and the casing moves
  more than the wave is high.  At the setting marked, a 10 mm wave costs up to %.0f mm of gap.  The gap is not held at any setting: the wave is in the gap until it has died away.
  It is slow.  Its fastest part is the cable's wave at the law's short limit: %.1f rad/s, %.1f Hz.""" % (100*fmax/P0, 1e3*gmax, K_HI*(VREL + C_WAVE), K_HI*(VREL + C_WAVE)/2/math.pi))
    P("\n  What delay it stands.  The force arrives late by the time shown.  [the delay in its Pade form of order 6 ; order 4 gives the same answers]")
    P("  the law's short limit | " + " | ".join(("%.0f ms" % (1e3*t)).rjust(9) for t in (0.003, 0.01, 0.03, 0.1, 0.3, 1.0)))
    B3d = {}; TAUS = (0.003, 0.01, 0.03, 0.1, 0.3, 1.0)
    for khi in (3e-3, 1e-3, 3e-4):
        row = []
        for tau in TAUS:
            g, m = grow_all(k_hi=khi, tau=tau); g4, _ = grow_all(k_hi=khi, tau=tau, npade=4); row.append(g); assert (g < GROWS) == (g4 < GROWS)
        B3d["%.0e" % khi] = row
        P("  %18.1f km | " % (2*math.pi/khi/1e3) + " | ".join(("holds" if g < GROWS else "grows").rjust(9) for g in row))
    ok = [t for t, g in zip(TAUS, B3d["%.0e" % K_HI]) if g < GROWS]; bad = [t for t, g in zip(TAUS, B3d["%.0e" % K_HI]) if g >= GROWS]
    P("  ('holds' = no shape from 100 waves to a million grows.)  With the law reaching down to %.1f km it stands %.0f ms and fails at %.0f ms.  A coil's current comes up in %.0f ms."
      % (2*math.pi/K_HI/1e3, 1e3*max(ok), 1e3*min(bad), 1e3*T_COIL))
    P("  That is no margin.  A law that stops at 21 km stands 30 ms.  The delay bites at the short end, where the cable's waves pass fastest, so the reach of the law and the")
    P("  speed of the coils trade against each other.")
    P("\n  How well the spring on the gap has to be cancelled: rows 8 to 12 of B2.  With 1 N/m2 left on the gap the shapes of 6 to 64 waves grow in 2 to 3 hours ; with 100 N/m2, in")
    P("  1.5 to 9 minutes, as if there were no law.  The magnets' own stiffness is about %.1e N/m2.  The fast loop would have to cancel it to about one part in a million at the" % abs(K_MAG))
    P("  long wavelengths, and keep doing so.  The book's bearing is built to do the opposite: to hold the gap.")
    P("\n  What it has to measure.  The casing's place against the Earth, to a small share of the gap (millimeters), all around the ring, and its rate.  The cable's place, which is")
    P("  that plus the gap.  The slope of the cable's shape along the ring, to form the rate as the cable sees it.  The gap sensors alone are not enough.")
    P("  The place the casing is held to has to follow the cable's standing shape (tens of meters out of round, round 27) without being tied to the gap.  Rows 13 and 14 are the")
    P("  simple way to do that, and they bring the growth back.  How to do it is not solved here.")
    OUT["B3"] = dict(resp=B3, delay=B3d)
    P("  (%.0f s so far)" % (time.time() - T_START))

    head("B4. The soft hold in the time simulation  [SIM against LIN]")
    law = dict(ka=KA, ca=CA); ms_ = (3, 6, 7, 8); amp = {m: np.array([1, 0, 1, 0, 0, 0, 0, 0], complex) for m in ms_}; ts = np.arange(0, 3000.1, 500.0); B4 = {}
    lin = {nm: {m: traj(closed(m, eta2=0, normal=nm)[0], amp[m], ts) for m in ms_} for nm in ("casing", "cable")}
    free = {m: traj(first_order(*mats28(m, 1e3))[0], amp[m], ts) for m in ms_}
    NS_ = (49, 99, 199)
    for N in NS_:
        S = Sim28(N, 0.0, law=law, ea_s=EA_S0, mcut=16); S.set_shapes(amp); _, X, _ = S.run(3000.0, 500.0, ms_=ms_); B4[N] = X
    P("  Bearing: no spring, the soft hold of the casing (k_a %.1f N/m2, c_a %.0f N s/m2).  Shapes 3, 6, 7 and 8 started together at 1 m in cable and casing.  50 minutes." % (KA, CA))
    P("  Printed: the cable's amplitude in each shape, in meters.  'spring' is LIN with a 1e3 N/m2 spring across the gap and no law, for comparison.")
    P("  time    | " + " | ".join("shape %d: SIM %d, LIN, spring  " % (m, NS_[-1]) for m in ms_))
    for i, t in enumerate(ts):
        P("  %5.0f s | " % t + " | ".join("%8.3f %8.3f %9.2f       " % (abs(B4[NS_[-1]][m][i][0]), abs(lin["casing"][m][i][0]), abs(free[m][i][0])) for m in ms_))
    err = {nm: {N: {m: float(np.abs(B4[N][m] - lin[nm][m][:, :4]).max()/np.abs(B4[N][m]).max()) for m in ms_} for N in NS_} for nm in lin}
    for nm, lab in (("casing", "the bearing's standing push taken along the casing's curve"), ("cable", "along each body's own curve, as round 27's LIN has it")):
        P("  Largest difference between SIM and LIN (%s), as a share of the largest amplitude:" % lab)
        for N in NS_: P("     %3d masses: " % N + "  ".join("shape %d %.2f %%" % (m, 100*v) for m, v in err[nm][N].items()))
    P("""  With the push along the casing's curve the difference falls by four each time the masses are doubled.  With the other form it does not.  So SIM's bearing pushes along the
  casing's curve, and LIN in that form is the one that matches it when the gap is free.
  SIM confirms the main point.  With the casing held to its place and nothing tied across the gap, shapes 6, 7 and 8 swing between 1 and 7 m for the 50 minutes and do not run
  away, where the sprung bearing has them 600 to 1,500 times larger.  Shape 3 grows in both.  The slow growth over days that LIN gives for shapes 6 to 64 is too slow to see in
  50 minutes.  The riding damper acts only at wavelengths the masses cannot hold, so everything about it is [LIN] and [FLAT] only.""")
    OUT["B4"] = dict(err={nm: {str(N): {str(m): v for m, v in e.items()} for N, e in d.items()} for nm, d in err.items()}, sim={str(m): np.abs(B4[NS_[-1]][m][:, 0]).tolist() for m in ms_}, lin={str(m): np.abs(lin["casing"][m][:, 0]).tolist() for m in ms_})
    P("  (%.0f s so far)" % (time.time() - T_START))

    head("B5. One loop of a support track lost, and one LIM site lost  [FLAT in space, and from the ratings]")
    S = Strip(); on = np.ones(S.N); z = np.zeros(S.N); B5 = {}
    g0 = S.growth(1e6*on, z); gf = max(flat_spring(abs(k), 1e6) for k in S.k); g1 = S.growth(z, on)
    P("  A straight strip %.1f km long with %d points, where the law can differ from place to place.  Check: with a 1e6 N/m2 spring everywhere and no law the strip's fastest growth is" % (S.Ls/1e3, S.N))
    P("  %.4f 1/s ; the FLAT formula over the same waves gives %.4f.  With THE LAW everywhere the strip's fastest growth is %.1e 1/s%s." % (g0, gf, g1, " (nothing grows)" if g1 < GROWS else " (an e-fold time of %s)" % tfmt(g1)))
    P("  A stretch where something has gone wrong, with THE LAW still working everywhere else:")
    P("  stretch | the force there is frozen at the casing's weight | the stretch falls back to holding the gap, spring 1e6 N/m2 | the same, 1e7 N/m2")
    for Lp in (1e3, 5e3, 20e3):
        bad = (np.abs(S.x - S.Ls/2) < Lp/2).astype(float); r = (S.growth(z, 1 - bad), S.growth(1e6*bad, 1 - bad), S.growth(1e7*bad, 1 - bad)); B5["%.0f" % Lp] = r
        P("  %4.0f km | %48s | %58s | %s" % (Lp/1e3, tfmt(r[0]) if r[0] > max(GROWS, 2*g1) else "no growth", "grows, e-fold " + tfmt(r[1]), "grows, e-fold " + tfmt(r[2])))
    S2 = Strip(Ls=48.125e3, N=385); bad = (np.abs(S2.x - S2.Ls/2) < 500.0).astype(float); r2 = (S2.growth(np.zeros(S2.N), 1 - bad), S2.growth(1e6*bad, 1 - bad), S2.growth(1e7*bad, 1 - bad)); B5["fine_1km"] = r2
    P("  The 1 km stretch again on a finer strip (%.0f m between points, %d points in the stretch): frozen: %s ; holding the gap at 1e6: e-fold %s ; at 1e7: %s."
      % (S2.Ls/S2.N, int(bad.sum()), "no growth" if r2[0] < 1e-6 else tfmt(r2[0]), tfmt(r2[1]), tfmt(r2[2])))
    P("""  One loop of a support track lost.  The book has the loop beside it and the compensation tracks take the load within milliseconds, and the other three loops within seconds.
     The law's own force is a fraction of 1 %% of the casing's weight (B3), so the lost lift does not take the law's authority away.  What matters is what the stretch does to
     the gap.  If its force is simply carried by the others (frozen), nothing changes.  If the stretch goes over to holding the gap by itself, which is what the book's
     protection does when the gap is off by more than 15 mm, that kilometer ties the casing to the cable again and growth starts there, with an e-fold time of seconds.  [FLAT]
     So under this law the gap protection and the steadying work against each other.  That is a finding of the model, not a design.
     Not resolved: a stretch of 25 m (one compensation coil section).  The strip's points are 125 m apart at the finest.
  One LIM site lost.  The LIMs' part is the long shapes (B1), where each site gives 1 part in %d of the thrust.  Losing a site, or a hundred, changes nothing that this
     model can show.  [from the count of sites ; not simulated]""" % round(LR/500.0))
    OUT["B5"] = dict(check=(g0, gf, g1), patches=B5)
    P("  (%.0f s so far)" % (time.time() - T_START))

    head("B6. Which shapes can be steadied, and by what")
    lc = cut_rigid(EI_S0 + EI_C0)
    P("""  waves around the ring | wavelength         | the bearing's force across the gap                                    | what else
  1 to 5                | 8,900 km and up    | cannot: the gap would have to swing %.0f to %.0f m for each meter of shape | the LIMs, sliding the casing along the ring: %.1f to %.1f N/m for each meter,
                        |                    |                                                                       | of the %.2f N/m they have.  Lines to the ground (round 27).  [LIN]
  6 to about 100        | 450 to 7,400 km    | can slow the growth from minutes to days by not tying the casing to   | the LIMs up to about 8 waves (%.0f N/m for each meter at 8 waves, %.0f at 16).
                        |                    | the cable (the soft hold).  Cannot damp the cable's waves there.      | Beyond that nothing in the book reaches them.
  about 100 to %-5d    | %.1f to 450 km     | the soft hold and the riding damper: nothing grows, and between 11    | none needed in the model
                        |                    | and 44 km the waves die away.  Costs gap ; needs the spring cancelled.|
  %-5d to %-7d      | %.0f m to %.1f km    | leave alone: steady as long as nothing ties casing to cable there     | none
  more than %-7d     | under %.0f m        | steady by bending, with any bearing                                   | none
  In every row the bearing does it by not holding the gap.  No law was found that holds the gap and steadies any shape longer than the bearing's own cut-off (A3).
  [SPECULATIVE] Thrusters on the casing were not modeled.  They push on the casing from outside, so they could give the soft hold something to hold to, and could reach the
  shapes of 6 to 100 waves.  The thrust and the propellant were not worked out."""
      % (B1[5]["gap"], B1[1]["gap"], B1[1]["F_lim"], B1[5]["F_lim"], LIM_N, B1[8]["F_lim"], B1[16]["F_lim"], round(LR*K_HI/2/math.pi), 2*math.pi/K_HI/1e3, round(LR*K_HI/2/math.pi), round(LR/lc), lc, 2*math.pi/K_HI/1e3, round(LR/lc), lc))

# =====================================================================================================================
def ring_of(alt_km=None, m_load=None, m_hw=None, sigma=None, retro=True, E=None, quadratic="rising"):
    """The book's sizing for another choice, from ring_altitude.py's own quadratic and energy functions.  Nothing in that file is changed ; its functions are called with arguments.
    quadratic: 'rising' = the ring is built unstressed on the lower orbit r0 = r / (1 + stress / E) and rises (the default since 2026-11-06) ; 'fixed' = the October 2026 form."""
    alt_km = R.ALTITUDE_KM if alt_km is None else alt_km; m_load = R.M_LOAD_M if m_load is None else m_load; m_hw = R.M_HARDWARE_M if m_hw is None else m_hw
    sigma = R.SIGMA_CABLE if sigma is None else sigma; E = R.E_CNT if E is None else E
    r = R.R_EARTH_EQ + alt_km*1e3; v_orb = math.sqrt(GM/r); v_g = R.OMEGA_SIDEREAL*r; g = GM/r**2; g_net = g - v_g**2/r
    strain = sigma/E; r0 = r/(1 + strain); v_mom = math.sqrt(GM*r0)/r if quadratic == "rising" else v_orb; dv = v_mom + v_g if retro else v_mom - v_g
    m_s = R.cable_mass_structural(m_load, m_hw, dv, v_orb, g_net, r, R.RHO_CNT, sigma, v_mom); m_c = m_s + m_hw; v_c = v_mom + m_load*dv/m_c
    v_rel = v_c + v_g if retro else v_c - v_g; T = sigma*m_s/R.RHO_CNT
    E_dep, _ = R.deployment_energy(m_c, m_load, v_c, T, r=r, r0=r0, v_build=math.sqrt(GM/r0), v_ground=v_g, quadratic=quadratic, strain=strain)
    return dict(alt_km=alt_km, m_load=m_load, m_hw=m_hw, sigma=sigma, E=E, retro=retro, quadratic=quadratic, r=r, m_struct=m_s, m_cable=m_c, v_cable=v_c, v_rel=v_rel, v_ground=v_g, v_mom=v_mom, v_orbit=v_orb,
                g=g, tension=T, area=m_s/R.RHO_CNT, c_wave=math.sqrt(T/m_c), ratio=T*(m_c + m_load)/(m_c*m_load*v_rel**2), M_ring=(m_c + m_load)*2*math.pi*r, E_deploy=E_dep)
def ring_models(d):
    """Round 27's LIN for another ring: its text run again, with the ring's figures put in place of the design point's."""
    ns = r27_namespace(); r = d["r"]
    ns.update(a=r, LR=2*math.pi*r, MU_C=d["m_cable"], MU_S=d["m_load"], V_C=(-1 if d["retro"] else 1)*d["v_cable"], V_S=d["v_ground"], EA_C=d["E"]*d["area"], G_A=GM/r**2)
    ns.update(OM_C=ns["V_C"]/r, OM_S=ns["V_S"]/r, M_RING=d["M_ring"])
    return ns
def part_c():
    part("PART C.  Design points that are steady with no control")
    d0 = ring_of(); dd = R.design(); df = ring_of(quadratic="fixed"); ddf = R.design(quadratic="fixed")
    assert all(abs(d0[k]/dd[k] - 1) < 1e-12 for k in ("m_cable", "v_cable", "tension", "v_rel", "E_deploy")) and all(abs(df[k]/ddf[k] - 1) < 1e-12 for k in ("m_cable", "v_cable", "tension", "v_rel", "E_deploy"))
    head("C1. The short-shape test over the sizing choices  [from the book's quadratic in ring_altitude.py, and the test]")
    P("""  The test: steady if  T (m_cable + m_casing) > m_cable m_casing v^2, v the cable's speed past the casing.  Written with the cable's wave speed c = sqrt(T / m_cable) it is
       v / c  <  sqrt(1 + m_cable / m_casing).
  At the design point v / c = %.3f and the right side is %.3f.  'Margin' below is the left side of the first form over the right ; above 1 passes.
  Each row changes one choice and resizes the cable with the book's quadratic (the rising form, the default).  The design point is marked.""" % (d0["v_rel"]/d0["c_wave"], math.sqrt(1 + d0["m_cable"]/d0["m_load"])))
    hdr = "  %-34s | cable kg/m | of it hardware | cable speed | past the casing | tension  | wave speed c | v / c | sqrt(1 + m_c/m_s) | margin  | passes | ring mass | deployment energy"
    def row(tag, d, mark=""):
        P("  %-34s | %10.0f | %14.0f | %7.0f m/s | %11.0f m/s | %5.0f GN | %8.0f m/s | %5.2f | %17.2f | %7.4f | %-6s | %6.2f Gt | %6.1f EJ%s"
          % (tag, d["m_cable"], d["m_hw"], d["v_cable"], d["v_rel"], d["tension"]/1e9, d["c_wave"], d["v_rel"]/d["c_wave"], math.sqrt(1 + d["m_cable"]/d["m_load"]), d["ratio"], "yes" if d["ratio"] > 1 + 1e-9 else "no", d["M_ring"]/1e12, d["E_deploy"]/1e18, mark))
    C = {}
    for nm, key, vals, fmt in (("working stress", "sigma", (5e9, 7.5e9, 10e9, 12.5e9, 15e9, 20e9, 25e9), lambda v: "%.1f GPa" % (v/1e9)),
                               ("casing", "m_load", (3000.0, 6000.0, 9000.0, 12000.0, 16000.0, 24000.0), lambda v: "%.0f kg/m" % v),
                               ("cable hardware", "m_hw", (0.0, 2000.0, 5000.0, 10686.0, 20000.0), lambda v: "%.0f kg/m" % v),
                               ("altitude", "alt_km", (300.0, 500.0, 700.0, 1000.0, 2000.0, 5000.0), lambda v: "%.0f km" % v),
                               ("cable's modulus", "E", (250e9, 500e9, 1000e9, 2000e9, 1e13), lambda v: "%.0f GPa" % (v/1e9))):
        P("\n" + hdr % ("by " + nm)); C[nm] = {}
        for v in vals:
            d = ring_of(**{key: v}); C[nm][fmt(v)] = d; row("%s %s" % (nm, fmt(v)), d, "   the design point" if abs(d["ratio"] - d0["ratio"]) < 1e-12 else "")
    P("\n" + hdr % "by direction and by quadratic")
    dp = ring_of(retro=False); dpf = ring_of(retro=False, quadratic="fixed"); C["prograde"] = dp; C["fixed"] = df; C["prograde fixed"] = dpf
    row("retrograde, rising quadratic", d0, "   the design point"); row("prograde, rising quadratic", dp); row("retrograde, October 2026 quadratic", df); row("prograde, October 2026 quadratic", dpf)
    grid = [ring_of(sigma=s_, m_load=ml, m_hw=mh, alt_km=al, retro=rt)["ratio"] for s_ in (5e9, 12.5e9, 25e9) for ml in (3000.0, 12000.0, 24000.0) for mh in (0.0, 10686.0, 20000.0) for al in (300.0, 700.0, 2000.0, 5000.0) for rt in (True, False)]
    gridf = [ring_of(sigma=s_, m_load=ml, m_hw=mh, alt_km=al, retro=rt, quadratic="fixed")["ratio"] for s_ in (5e9, 12.5e9, 25e9) for ml in (3000.0, 12000.0, 24000.0) for mh in (0.0, 10686.0, 20000.0) for al in (300.0, 700.0, 2000.0, 5000.0) for rt in (True, False)]
    P("\n  All the choices crossed (3 stresses x 3 casings x 3 hardware masses x 4 altitudes x 2 directions = %d rings):  margin from %.3f to %.3f with the rising quadratic ;" % (len(grid), min(grid), max(grid)))
    P("  from %.6f to %.6f with the October 2026 quadratic.  No ring of this kind passes the test." % (min(gridf), max(gridf)))
    OUT["C1"] = dict(design=d0, sweeps=C, grid_rising=(min(grid), max(grid)), grid_fixed=(min(gridf), max(gridf)))

    head("C2. Why no ring of this kind passes  [algebra, checked by the table]")
    x = d0["m_cable"]/d0["m_load"]; lost = x*(d0["v_orbit"]**2 - d0["v_mom"]**2)
    P("""  The book's sizing rests on two statements.  The cable's balance:   T = m_cable (v_cable^2 - g r) - m_casing g_net r.
  And the ring's momentum:  the cable's and the casing's momentum together are what the same mass had on the orbit it was built on.
  Take the October 2026 form first, where that orbit is the design radius itself, and call u = (orbital speed + ground speed).  The casing gives up u, the cable gains
  u m_casing / m_cable, and the two statements together give, with no approximation,
        T (m_cable + m_casing)  =  m_cable m_casing v^2          for every stress, casing, hardware, altitude and direction.
  The table shows it: margin 1.0000 in both October rows, and %.6f to %.6f over the crossed choices.  The ring sits exactly on the edge of the test.
  A way to read it [a reading, not proved here]: a ring made by sharing an orbit's momentum between a cable and a casing has, in all, the momentum of a free orbit.  Tied
  together across the gap, the two move as one body that is still in orbit as far as short waves can tell, and a body in orbit neither springs back from them nor runs away.
  The rising quadratic builds the ring on a lower orbit and lets it rise as the cable stretches.  The ring then carries the lower orbit's angular momentum, less than a
  free orbit at the design radius has, and the edge is crossed to the wrong side.  At the design point the shortfall takes %.2e m2/s2 out of T / m_casing = %.2e,
  and the margin is %.3f.  The shortfall goes as (m_cable / m_casing) x (stress / modulus), and the first factor goes as 1 / stress, so the stress cancels: the margin is
  nearly the same from 5 to 25 GPa.  Only a stiffer cable material helps (the modulus rows), and it only brings the margin back up to 1, never past it.
  So: no ring sized by the book's quadratic passes the test.  It is on the edge at best, and with the build orbit below the design radius it is %.0f %% short.
  [SPECULATIVE] What would take a ring past the edge is angular momentum from outside: thrust on the casing, or lines to the ground that carry load during the spin-up,
  so that the finished ring has more than a free orbit's momentum.  This was not worked out.  It would change the cable, its speed and its tension."""
      % (min(gridf), max(gridf), lost, d0["tension"]/d0["m_load"], d0["ratio"], 100*(1 - d0["ratio"])))
    OUT["C2"] = dict(shortfall=lost, T_over_ms=d0["tension"]/d0["m_load"])

    head("C3. The ring on the edge, in LIN  [LIN]")
    ns = ring_models(df); p0_, T_ = ns["balance"](df["m_load"]); eic = df["E"]*df["area"]**2/12
    P("  The October 2026 ring (cable %.0f kg/m at %.0f m/s, %.1f GN): margin exactly 1 on the test.  Its tension from the cable's own balance in LIN is %.1f GN."
      % (df["m_cable"], df["v_cable"], df["tension"]/1e9, T_/1e9))
    ms_ = (1, 2, 3, 4, 8, 16, 64, 250, 1000, 4000, 16000, 64000, 250000)
    gro = lambda m, kb=1e7, **kw: float(np.linalg.eigvals(first_order(*mats28(m, kb, ns=ns, mu_s=df["m_load"], ei_c=eic, **kw))[0]).real.max())
    rowr = [gro(m, 1e13) for m in ms_]; rowp = [gro(m) for m in ms_]; rowd = [gro(m, cb=1e5) for m in ms_]; row0 = [g28(m, 1e13) for m in ms_]
    P("  e-fold times:")
    P("  waves around the ring                              | " + " | ".join(("%d" % m).rjust(8) for m in ms_))
    P("  the design point (margin %.3f), rigid bearing      | " % d0["ratio"] + " | ".join(tfmt(g).rjust(8) for g in row0))
    P("  the October 2026 ring (margin 1.000), rigid bearing | " + " | ".join(tfmt(g).rjust(8) for g in rowr))
    P("  the same, bearing spring 1e7 N/m2                   | " + " | ".join(tfmt(g).rjust(8) for g in rowp))
    P("  the same, spring 1e7 and a gap damper, 1e5 N s/m2   | " + " | ".join(tfmt(g).rjust(8) for g in rowd))
    P("""  On the edge, with a rigid bearing, the shapes down to about 1,000 waves still grow, at about the same slow pace whatever the number of waves, and the shorter ones are
  steady.  What is left is the ring's curve and gravity, which the flat test leaves out.  A bearing with some give in it is worse than a rigid one: the test is for a rigid
  tie, and with a spring of 1e7 N/m2 the short shapes grow in seconds again.  So the edge is not safety.  At best it turns a growth of fractions of a second into one of minutes.""")
    OUT["C3"] = dict(ring=df, shapes=ms_, design=row0, edge_rigid=rowr, edge_spring=rowp, edge_damped=rowd)

# =====================================================================================================================
def part_d():
    part("PART D.  Figures for the book's statements (the reading of the literature and of the book is in the report)")
    head("D1. The speeds  [from a formula]")
    v1 = C_WAVE*math.sqrt(1 + MU_C/MU_S); teff = MU_C*VREL**2 - T0
    P("""  The cable's sideways wave speed at rest, sqrt(T / m_cable): %.0f m/s (the book: 2,568).  The cable passes the casing at %.0f m/s, %.2f times that.
  With the casing's mass riding on the cable and nothing taking energy out, the short shapes are steady up to  c sqrt(1 + m_cable / m_casing) = %.0f m/s.  The ring runs %.0f %% above it.
  With any damper fixed to the casing they are steady only up to c itself, %.0f m/s (A5, and Doare 2010 for pipes).
  The 'effective tension' m v^2 - T is %.0f GN.  It is the same quantity that the test weighs: the test fails when (m v^2 - T) m_casing > T m_cable, %.3e against %.3e."""
      % (C_WAVE, VREL, VREL/C_WAVE, v1, 100*(VREL/v1 - 1), C_WAVE, teff/1e9, teff*MU_S, T0*MU_C))
    head("D2. A parked load: where the ring would balance under it  [LIN statics, about a balance that nothing holds]")
    Fp = 5.0e6*R.G_NET; b = 124.0
    def defl(kb, F=Fp, width=b, mmax=3.0e6, **kw):
        """The moves of the cable and the casing at the middle of a load F spread over 'width' of ring and standing on the casing: LIN's balance, summed over the shapes, by ranges."""
        def um(m):
            M, C, K = mats28(m, kb, **kw); lf = -1j*m*OM_E; x = m*width/(2*a); q = (2.0 if m else 1.0)*F/LR*(math.sin(x)/x if x else 1.0)
            y = np.linalg.solve(M*lf*lf + C*lf + K, np.array([0, 0, -q, 0], complex)); return y[0].real, y[2].real
        ex = np.array([um(m) for m in range(0, 3001)]); mg = np.unique(np.round(np.logspace(math.log10(3000), math.log10(mmax), 6000)).astype(np.int64)); ug = np.array([um(int(m)) for m in mg])
        tail = (0.5*(ug[1:] + ug[:-1])*np.diff(mg)[:, None]).sum(axis=0)
        return dict(m1=ex[1].tolist(), m2_8=ex[2:9].sum(axis=0).tolist(), m9_3000=ex[9:].sum(axis=0).tolist(), tail=tail.tolist(), total=(ex[1:].sum(axis=0) + tail).tolist())
    D2 = {}
    P("  A 5,000 t spacecraft parked on %.0f m of ring: %.1f MN.  The book's string figures: %.2f mm on the static tension (F b / 8T), and under a fifth of a millimeter on the effective tension." % (b, Fp/1e6, 1e3*Fp*b/(8*T0)))
    P("  LIN's balance: the cable's move at the middle of the load (outward is positive ; the load pushes inward), by the shapes that make it up, and the gap's change there.")
    P("  The even part (the whole ring a little lower) is left out: it depends on how the cable's and the casing's speeds answer, which a balance at fixed speeds does not give.")
    P("  bearing spring | casing along its length | shape 1    | shapes 2 to 8 | shapes 9 to 3,000 | shorter than 15 km | total      | the gap closes by")
    for kb, ea in ((1e7, EA_S0), (1e9, EA_S0), (1e7, 1e10), (1e7, 1e13)):
        r = defl(kb, ea_s=ea); D2["%.0e,%.1e" % (kb, ea)] = r
        P("  %10.0e     | %19.2e N   | %8.3f m | %11.3f m | %15.3f m | %15.2f mm | %8.3f m | %7.1f mm" % (kb, ea, r["m1"][0], r["m2_8"][0], r["m9_3000"][0], 1e3*r["tail"][0], r["total"][0], 1e3*(r["total"][0] - r["total"][1])))
    r = D2["%.0e,%.1e" % (1e7, EA_S0)]
    P("""  Three things.
  First, 40 MN at one place is a force on the whole ring, and the ring's long shapes are soft.  The balance moves by meters, not by fractions of a millimeter.  It is the same
  softness that puts the ring's balance under the uneven field 34 to 194 m out (round 27, A5).  The figure depends on what the casing carries along its length.
  Second, the sign.  The cable under the load moves outward, toward the load, in every range of shapes.  A string in ordinary tension sags away
  from a load.  A cable passing faster than its wave speed answers a standing load the other way.  That is what the effective tension's sign means.
  Third, there is no local sag to speak of.  The part from shapes shorter than 15 km is %.1f mm, and it is not a dip under the load: the response is spread around the ring.
  And none of these balances holds.  Each is a place where the forces cancel, and the growth of Part A leaves it at once.
  So the 7,400 GN does not act as a stiffness that holds a parked load.  It is the measure of how far the ring is past the speed at which a riding mass is steady.
  With a casing free to slide along the ring LIN finds no balance at all under a local load: the casing slides off along the cable."""
      % (1e3*r["tail"][0]))
    OUT["D"] = dict(c_wave=C_WAVE, v_rel=VREL, v_steady_no_damping=v1, T_eff=teff, parked=D2, F_parked=Fp)

def _js(o):
    if isinstance(o, (np.floating, np.integer)): return float(o)
    if isinstance(o, np.ndarray): return o.tolist()
    if isinstance(o, complex): return [o.real, o.imag]
    return str(o)
def main():
    P("Round 28.  What steadies the ring's shapes.")
    P("=" * W)
    P("""The ring: radius %.0f km, length %.0f km.  Cable %.1f kg/m at %.1f m/s retrograde, casing %.0f kg/m turning with the Earth ; the cable passes the casing at %.1f m/s.
The bearing passes %.1f N for each meter.  The cable's tension from its own balance is %.2f GN (the book: %.1f GN).  Gravity is a point mass.
LIN = the formula for small motions, one shape at a time (round 27's, with this round's additions).  SIM = the time simulation with lumped masses.  FLAT = a straight stretch.
Shape m = m waves around the ring ; its wavelength is %.0f km / m.  An e-fold time is the time in which a growing motion grows 2.72 times.
A shape is called growing when its rate is above %.0e 1/s (an e-fold time under %.0f days).  Below that the sums cannot tell slow growth from none."""
      % (a/1e3, LR/1e3, MU_C, -V_C, MU_S, VREL, P0, T0/1e9, R.CABLE_TENSION/1e9, LR/1e3, GROWS, 1/GROWS/86400))
    OUT["ring"] = dict(a=a, L=LR, mu_c=MU_C, mu_s=MU_S, v_rel=VREL, p0=P0, T0=T0, EI_s=EI_S0, EI_c=EI_C0, EA_s=EA_S0)
    part_a(); part_b(); part_c(); part_d()
    P("\n" + "="*W + "\nDone in %.0f s.  Log: runs/round28_logs/round28_what_steadies.txt and .json" % (time.time() - T_START))
    OUT["run_seconds"] = time.time() - T_START
    with open(os.path.join(LOG_DIR, "round28_what_steadies.txt"), "w", encoding="utf-8") as fh: fh.write(_buf.getvalue())
    with open(os.path.join(LOG_DIR, "round28_what_steadies.json"), "w", encoding="utf-8") as fh: json.dump(OUT, fh, indent=1, default=_js)

if __name__ == "__main__":
    main()
