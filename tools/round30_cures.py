#!/usr/bin/env python3
"""Round 30: Paul's cures for the ring's shapes.

Brief: Vol_III/Claude_Code_instructions_round30_cures_2026-12-08.md.  Report: docs/round30_cures_2026-12.md.
No default is changed, no earlier tool or log is edited, and nothing is written outside runs/round30_logs/.

It uses, as they stand:
  LIN   round 27's equations of small motions with round 28's additions (tools/round28_what_steadies.py, loaded as a module ; its tables are not run).   [from a formula]
  SIM   round 27's time simulation with lumped masses, extended here by subclassing (nothing in it is changed).                                       [simulated]
  R29   round 29's own equations (tools/round29_independent_check.py), for the checks and the formulas.                                              [from a formula]
and it adds
  MODAL a time simulation of LIN's equations: one row for each shape, all rows stepped together, with true delays and outside loads that move.        [simulated]
  FLAT-T the same on a straight strip (round 29's two equations of Part 1), for the near field of a load.                                             [simulated]
Every table says which it comes from.  Figures that the book does not give are named as assumptions and swept.

Run:  python tools/round30_cures.py            (all parts, about 16 minutes)
      python tools/round30_cures.py B F        (the parts named)
"""
import collections, csv, io, json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
import numpy as np
import scipy.linalg as sl
_argv = sys.argv; sys.argv = [_argv[0]]
import round28_what_steadies as r28          # loads round 27's models too ; runs none of the tables
import round29_independent_check as r29      # functions only
sys.argv = _argv
R = r28.R; NS = r28.NS
GM = r28.GM; a = r28.a; LR = r28.LR; MU_C = r28.MU_C; MU_S = r28.MU_S; V_C = r28.V_C; V_S = r28.V_S; OM_C = r28.OM_C; OM_S = r28.OM_S; OM_E = r28.OM_E
EA_C = r28.EA_C; G_A = r28.G_A; P0 = r28.P0; T0 = r28.T0; VREL = r28.VREL; MT = r28.MT; C_WAVE = r28.C_WAVE; EA_S0 = r28.EA_S0; EI_S0 = r28.EI_S0; EI_C0 = r28.EI_C0
E0, E2, E3, EG, BR, BT = r28.E0, r28.E2, r28.E3, r28.EG, r28.BR, r28.BT
BV = np.array([0, 0, 1, 0], complex)       # an outside force, outward on the casing
BX = np.array([0, 0, 0, 1], complex)       # an outside force, eastward on the casing
U_REL = abs(VREL)                          # 8,847 m/s, the cable's speed past the casing (westward)
MU_RED = MU_C*MU_S/MT
K_EFF = MU_C*U_REL**2 - T0                 # the book's 'effective tension', 7,423 GN
GROWS = r28.GROWS; tfmt = r28.tfmt; lam_fmt = r28.lam_fmt

LOG_DIR = os.path.join(ROOT, "runs", "round30_logs"); os.makedirs(LOG_DIR, exist_ok=True)
T_START = time.time()
_buf = io.StringIO()
def P(s=""):
    print(s); _buf.write(s + "\n"); sys.stdout.flush()
OUT = {}
W = 118
def head(s): P("\n" + "="*W + "\n" + s + "\n" + "="*W)
def part(s): P("\n" + "#"*W + "\n" + s + "\n" + "#"*W)
def clock(): P("  (%.0f s so far)" % (time.time() - T_START))
def save(name):
    """Each part writes its own log, so that a part can be run by itself."""
    global _buf
    with open(os.path.join(LOG_DIR, name + ".txt"), "w", encoding="utf-8") as fh: fh.write(_buf.getvalue())
    _buf = io.StringIO()
def _js(o):
    if isinstance(o, (np.floating, np.integer)): return float(o)
    if isinstance(o, np.ndarray): return o.tolist()
    if isinstance(o, complex): return [o.real, o.imag]
    return str(o)

# ---------------------------------------------------------------------------------------------------------------------
# figures from the book (read in this round ; nothing here is computed)
F_COMP_LAUNCH = 2*199e3      # [BOOK, Table 7.6] what the two lift compensation tracks pull together in the design launch at 30 km/s, N/m
F_COMP_RATED = 2*287e3       # [BOOK, Table 7.3] the two tracks of one kind at their rating, N/m
T_COIL = 0.010               # [BOOK, 7.5] a compensation coil's current comes up in 10 ms
L_COIL = 25.0                # [BOOK, 7.5] a compensation coil is 25 m long
GAP = 0.100; GAP_PLAN = 0.015; GAP_LAUNCH = 0.013     # [BOOK, 7.5, Table 7.6] the gap ; the 15 mm at which the protection acts ; what a launch moves the casing
M_CRAFT = 5.0e6; M_SLED = 5.25e6; L_SLED = 10000.0; L_CRAFT = 124.0      # [BOOK, 10.1, 16.2] the design launch: a 5,000 t spacecraft (on 124 m) on a 5,250 t sled 10 km long
F_THRUST = 83.3e6; P_LAUNCH = 416e9; V_END = 30000.0                    # [BOOK, 10.3] the motor's peak thrust, the power above 5 km/s, the release speed over the casing
LIM_N = r28.LIM_N            # [BOOK, 9.5] 4.92 N along the ring for each meter, at the most
LINE_MASS = 147.5e3; LINE_TOP = 2255.3e3; LINE_DV = 87.87; LINE_KZZ = 85.49; LINE_LEN = 700e3; C_LINE = 17150.0
#   [ROUND 27, B0, from round 9's elastic hanging line] the vertical line of round 23 (100 t pull at the ground): 147.5 t of line, top pull 2,255.3 kN,
#   87.87 N more pull at the top for each meter of line taken in at the ground, 85.49 N for each meter its top rises, and a stretch wave at 17,150 m/s (41 s to climb).

# =====================================================================================================================
# LIN with the holds of this round.  Channels (all for one shape m ; D_s is the rate at a fixed place on the casing, which is also the rate past the ground ;
# D_c is the rate seen riding on the cable):
#   the bearing, a force F across the gap (outward on the casing, inward on the cable):   F = k_b (U_c - U_s)  +  [ eta D_c U_c - k_a U_s - c_a D_s U_s ]
#        the first term is a spring on the gap (never delayed) ; the bracket is round 28's law, commanded through the compensation tracks (delay tau_b, filter wf_b)
#   the vertical lines, an OUTSIDE force on the casing along the radius:                   V = - k_v U_s - d_v D_s U_s      (delay tau_l, filter wf_l)
#   the LIMs, a force along the ring between cable and casing:                             Q = - k_t W_s - c_t D_s W_s
NST = 12       # states for each shape: 8 of the ring, 2 for the lines' filter, 2 for the bearing law's filter
def ring_system(ms, cfg, tau_l=0.0, tau_b=0.0, wf_l=0.0, wf_b=0.0, ea_s=EA_S0, normal="casing", ns=None, pade=0, **kw):
    """cfg(m) -> dict(kb, cb, eta, ka, ca, kv, dv, kt, ct) ; cb is a damper across the gap (round 28's, at a fixed place on the casing).  Returns A (12 x 12 for each shape), the delayed channels (b, row, tau) and the outside-force columns
    (outward on the casing, eastward on the casing, outward on the cable).  A filter is second order with damping 0.7.
    pade > 0: the delays are put into A in their Pade form of that order, for the roots ; the list of channels is then empty."""
    n_ = ns or NS; A = []; cb = [[], []]; rb = [[], []]; Bf = []; zf = 0.7
    for m in ms:
        c = dict(kb=0.0, cb=0.0, eta=0.0, ka=0.0, ca=0.0, kv=0.0, dv=0.0, kt=0.0, ct=0.0); c.update(cfg(m))
        M, C, K = r28.mats28(m, 0.0, ea_s=ea_s, normal=normal, ns=ns, cb=c["cb"], **kw); A8, Mi = r28.first_order(M, C, K)
        ds = 1j*m*n_["OM_S"]; dc = 1j*m*n_["OM_C"]; z4 = np.zeros(4)
        bR = np.concatenate((z4, Mi @ BR)); bV = np.concatenate((z4, Mi @ BV)); bT = np.concatenate((z4, Mi @ BT)); bX = np.concatenate((z4, Mi @ BX)); bC = np.concatenate((z4, Mi @ E0))
        rowS = np.concatenate((c["kb"]*EG, z4))
        rowL = np.concatenate((c["eta"]*dc*E0 - (c["ka"] + c["ca"]*ds)*E2, c["eta"]*E0 - c["ca"]*E2))
        rowV = np.concatenate((-(c["kv"] + c["dv"]*ds)*E2, -c["dv"]*E2))
        rowQ = np.concatenate((-(c["kt"] + c["ct"]*ds)*E3, -c["ct"]*E3))
        Am = np.zeros((NST, NST), complex); Am[:8, :8] = A8 + np.outer(bR, rowS) + np.outer(bT, rowQ)
        for j, (bF, row, tau, wf) in enumerate(((bV, rowV, tau_l, wf_l), (bR, rowL, tau_b, wf_b))):
            i0 = 8 + 2*j; r12 = np.zeros(NST, complex); r12[:8] = row; b12 = np.zeros(NST, complex)
            if wf > 0:                                   # y'' + 2 zf wf y' + wf2 y = wf2 u(t - tau) ; the force is y
                Am[i0, i0 + 1] = 1.0; Am[i0 + 1, i0] = -wf*wf; Am[i0 + 1, i0 + 1] = -2*zf*wf; Am[:8, i0] += bF; b12[i0 + 1] = wf*wf
            else: b12[:8] = bF
            if tau > 0: cb[j].append(b12); rb[j].append(r12)
            else: Am += np.outer(b12, r12)
        A.append(Am); B3 = np.zeros((NST, 3), complex); B3[:8, 0] = bV; B3[:8, 1] = bX; B3[:8, 2] = bC; Bf.append(B3)
    A = np.array(A); chans = []
    if tau_l > 0: chans.append((np.array(cb[0]), np.array(rb[0]), tau_l))
    if tau_b > 0: chans.append((np.array(cb[1]), np.array(rb[1]), tau_b))
    if pade and chans:
        out = []
        for i, m in enumerate(ms):
            nd = pade*len(chans); Ab = np.zeros((NST + nd, NST + nd), complex); Ab[:NST, :NST] = A[i]; i0 = NST
            for (b, row, tau) in chans:
                Ap, Bp, Cp, Dp = r28.pade(tau, pade); ph = np.exp(-1j*m*n_["OM_S"]*tau); rw = np.zeros(NST + nd, complex); rw[:NST] = row[i]*ph
                Ab[i0:i0 + pade, i0:i0 + pade] = Ap; Ab[i0:i0 + pade, :] += np.outer(Bp, rw); Ab[:NST, i0:i0 + pade] += np.outer(b[i], Cp); Ab[:NST, :] += Dp*np.outer(b[i], rw); i0 += pade
            out.append(Ab)
        return out, [], np.array(Bf)
    idx = list(range(8)) + ([8, 9] if wf_l > 0 else []) + ([10, 11] if wf_b > 0 else [])          # the filters' states are carried only where a filter is used
    return A[:, idx][:, :, idx], [(b[:, idx], row[:, idx], tau) for (b, row, tau) in chans], np.array(Bf)[:, idx, :]
def lin_rate(m, cfg, pade=8, **kw):
    """[LIN] the fastest growth of shape m from the roots, any delay in its Pade form."""
    A, _, _ = ring_system([m], cfg, pade=pade, **kw); return float(np.linalg.eigvals(A[0]).real.max())

# =====================================================================================================================
# MODAL: the same equations stepped in time.
def batch_expm(M):
    try: return sl.expm(M)
    except Exception: return np.array([sl.expm(x) for x in M])
class Modal:
    """z' = A z + sum_j b_j [row_j . z(t - tau_j)] e^{-i m Om tau_j} + Bf f(t), one row for each shape.  The step is exact for the part without delay ; a delayed
    signal is held over the step ; the outside force f is taken as a straight line over the step."""
    def __init__(self, ms, A, chans, Bf, dt, phase_rate=None):
        self.ms = np.asarray(ms); nm = len(self.ms); ns = A.shape[1]; nf = Bf.shape[2]; self.dt = dt; nc = len(chans)
        N = ns + nc + 2*nf; Mx = np.zeros((nm, N, N), complex); Mx[:, :ns, :ns] = A
        for j, (b, row, tau) in enumerate(chans): Mx[:, :ns, ns + j] = b
        Mx[:, :ns, ns + nc:ns + nc + nf] = Bf
        for i in range(nf): Mx[:, ns + nc + i, ns + nc + nf + i] = 1.0
        E = batch_expm(Mx*dt)
        self.Phi = np.ascontiguousarray(E[:, :ns, :ns]); self.Gc = [E[:, :ns, ns + j].copy() for j in range(nc)]
        self.G0 = np.ascontiguousarray(E[:, :ns, ns + nc:ns + nc + nf]); self.G1 = np.ascontiguousarray(E[:, :ns, ns + nc + nf:]/dt)
        self.rows = [row for (b, row, tau) in chans]; self.d = [int(round(tau/dt)) for (b, row, tau) in chans]
        pr = phase_rate if phase_rate is not None else np.zeros(nm)
        self.ph = [np.exp(-1j*pr*d*dt) for d in self.d]
        self.z = np.zeros((nm, ns), complex); self.hist = collections.deque([self.z]*(max(self.d + [0]) + 1), maxlen=max(self.d + [0]) + 1); self.t = 0.0
    def set(self, z):
        self.z = z.copy(); self.hist = collections.deque([self.z]*self.hist.maxlen, maxlen=self.hist.maxlen)
    def step(self, f0=None, f1=None):
        zn = (self.Phi @ self.z[:, :, None])[:, :, 0]
        for j in range(len(self.rows)):
            zd = self.hist[-1 - self.d[j]]; u = (self.rows[j]*zd).sum(axis=1)*self.ph[j]; zn += self.Gc[j]*u[:, None]
        if f0 is not None: zn += (self.G0 @ f0[:, :, None])[:, :, 0] + (self.G1 @ (f1 - f0)[:, :, None])[:, :, 0]
        self.z = zn; self.hist.append(zn); self.t += self.dt
def sim_rate(ms, cfg, T=40000.0, dt=1.0, **kw):
    """[MODAL] the growth rate of each shape over the second half of a run started with 1 m in the cable and the casing."""
    ms = np.asarray(ms); A, ch, Bf = ring_system(ms, cfg, **kw); S = Modal(ms, A, ch, Bf, dt, phase_rate=ms*OM_S); z = np.zeros((len(ms), A.shape[1]), complex); z[:, 0] = 1; z[:, 2] = 1; S.set(z)
    n = int(T/dt); amp = []
    for i in range(n):
        S.step()
        if i % 500 == 499: amp.append(np.abs(S.z[:, :4]).max(axis=1))
    amp = np.array(amp); h = len(amp)//2
    with np.errstate(all="ignore"): return np.log(amp[h:].max(axis=0)/amp[:h].max(axis=0))/(T/2)

# =====================================================================================================================
# SIM with this round's holds: a subclass of round 27's Sim (through round 28's namespace of it, or a fresh one for another state of the ring).
def sim_class(ns=None):
    n_ = ns or NS; Base = n_["Sim"]
    class Sim30(Base):
        """Round 27's Sim with:
           n_tie      the bearing's spring acts only on the part of the gap with n_tie waves or fewer (None: on all of it, as round 27)
           hold       dict(kv={m: N/m2}, td, tau, wf): worked vertical lines.  The pull on the casing, outward, for each meter, is -kv_m (u_m + td x rate of u_m), shape by shape,
                      of the casing's move outward at a place fixed to the ground, late by tau and through a filter with corner wf (0 = none)
           ext        a function (sim) -> outside force on each casing mass, N, as (outward, eastward) at the mass's own place
           tension_only  the cable's springs (and the casing's) carry tension and cannot push"""
        def __init__(self, N, kb, n_tie=None, hold=None, ext=None, tension_only=False, **kw):
            super().__init__(N, kb, **kw); self.n_tie = n_tie; self.hold = hold; self.ext = ext; self.tension_only = tension_only
            self.aa = n_["a"]; self.oms = n_["OM_S"]; self.hq = collections.deque(); self.fy = np.zeros(N); self.fyd = np.zeros(N); self.Fhold = np.zeros(N); self.slack = 0.0
        def _low(self, g):
            G = np.fft.rfft(g); G[self.n_tie + 1:] = 0; return np.fft.irfft(G, len(g))
        def _bearing(self):
            if self.n_tie is None: return super()._bearing()
            N = self.N; Ch = self.Wm @ self.zs/N; kk = 2j*math.pi*self.k/N; s = self.s; Pz = self.zc      # the geometry is round 27's, line for line
            for _ in range(4):
                E = np.exp(np.outer(s, kk)); Cz = E @ Ch; Cp = E @ (kk*Ch)
                s = s - (Pz.conjugate()*Cz).imag/(Pz.conjugate()*Cp).imag
            E = np.exp(np.outer(s, kk)); Cz = E @ Ch; Cp = E @ (kk*Ch); self.s = s
            rs = np.abs(Cz); rc = np.abs(Pz); gap = rs - rc; ch = Cz/rs; rh = Pz/rc
            Vp = self.l*(-self.p0 + self.kb*self._low(gap))             # the one change: the spring sees only the long part of the gap
            drs = (ch.conjugate()*Cp).real; cross = (Cz.conjugate()*Cp).imag; rsp = drs*rs*rs/cross
            Fc = -Vp*(rsp/rc*1j*rh - rh)
            G = -Vp*(ch + drs/(Pz.conjugate()*Cp).imag*(-1j*Pz))
            Fs = np.conjugate((np.conjugate(G) @ E) @ self.Wm)/N
            self.gap = gap
            return Fc, Fs
        def _spr(self, z, ea, lr):
            if not self.tension_only: return super()._spr(z, ea, lr)
            d = np.roll(z, -1) - z; ln = np.abs(d); e = np.maximum(ln/lr - 1, 0.0); f = ea*e*d/ln
            if ea == n_["EA_C"]: self.slack = float((ln < lr).mean())
            return f - np.roll(f, 1), ea*e
        def forces(self):
            ac, as_ = super().forces()
            rh = np.exp(1j*(self.th0 + self.oms*self.t)); F = np.zeros(self.N, complex)
            if self.hold:
                h = self.hold; q = self.zs*rh.conjugate() - self.aa; qd = (self.vs - 1j*self.oms*self.aa*rh)*rh.conjugate() - 1j*self.oms*q
                Qr = np.fft.rfft(q.real); Qd = np.fft.rfft(qd.real); C = np.zeros_like(Qr); td = h["td"]
                for m, k in h["kv"].items(): C[m] = -k*(Qr[m] + (td[m] if isinstance(td, dict) else td)*Qd[m])
                cmd = np.fft.irfft(C, self.N); self.hq.append(cmd); nd = int(round(h.get("tau", 0.0)/self.dt))
                while len(self.hq) > nd + 1: self.hq.popleft()
                u = self.hq[0]; wf = h.get("wf", 0.0)
                if wf > 0:
                    self.fyd += self.dt*(wf*wf*(u - self.fy) - 1.4*wf*self.fyd); self.fy += self.dt*self.fyd; u = self.fy
                self.Fhold = u; F += self.l*u*rh
            if self.ext is not None:
                fr, fe = self.ext(self); F += (fr + 1j*fe)*self.zs/np.abs(self.zs)
            self.Fext = F
            return ac, as_ + F/self.ms
    return Sim30
Sim30 = sim_class()
def cen(x): return (x[0] - 1j*x[1])/2, (x[2] - 1j*x[3])/2          # the part of shape 1 that is a plain shift of the circle: cable, casing (round 27's)
def samp(m, x): return abs(cen(x)[1]) if m == 1 else abs(x[2])    # the casing's amplitude in shape m: the shift of its circle for shape 1, its move outward for the others

# =====================================================================================================================
# the holds
def static_threshold(m, ea_s=EA_S0, kb=1e7, ns=None, **kw):
    """[LIN] The least outside stiffness along the radius on the casing, N/m2 (N for each meter the casing moves outward and each meter of ring), for which shape m of the
    ring with the gap held is steady in every case: the ring's stiffness as the turning ground sees it is positive.  It is round 27's second threshold (its B1)."""
    n_ = ns or NS
    def ok(k):
        M, C, K = r28.mats28(m, kb, ea_s=ea_s, kap_v=k, ns=ns, **kw); lf = -1j*m*n_["OM_S"]; S = M*lf*lf + C*lf + K; S = (S + S.conj().T)/2
        d = np.sqrt(np.abs(np.diag(S))); return np.linalg.eigvalsh(S/np.outer(d, d)).min() > 0
    lo, hi = 1e-5, 1e8
    if not ok(hi): return float("inf")
    for _ in range(70):
        mid = math.sqrt(lo*hi)
        if ok(mid): hi = mid
        else: lo = mid
    return hi
N_TIE = 5                     # the shapes whose gap is held and that the lines hold: 1 to 5 (the brief's ; round 28's B6)
TH = {m: static_threshold(m) for m in range(1, 17)}
HOLD_F = 2.0                  # [ASSUMED, swept] the lines' hold is set at twice the threshold, as in round 27
HOLD_TD = 100.0               # [ASSUMED, swept] the damping term of the lines' hold: the pull follows the move plus 100 s times its rate (round 27's)
HOLD_WF = 0.1                 # [ASSUMED, swept] the corner of the filter on the lines' pull, rad/s: it keeps the hold off the bearing's own bounce
TAU_GROUND = LINE_LEN/C_LINE  # 41 s: the time a change of pull at a spool on the ground takes to climb a vertical line
KV_PLACE = 10.8               # [ASSUMED, swept] the hold of the casing to its place for the shapes whose gap is free, N/m2 (round 28's k_a, here from outside)
CV_PLACE = 504.0              # and its damping, N s/m2 (round 28's c_a)
N_LINE_REACH = 100            # [ASSUMED, swept] the shortest shape the lines are asked to act on: 100 waves, 445 km, four or more lines to a wave at 100 km between lines
KB_TIE = 1.0e7                # [ASSUMED, as round 28] the bearing's spring where the gap is held, N/m2
CB_TIE = 1.0e3                # [ASSUMED, swept] a damper across the gap for the shapes whose gap is held, N s/m2: it takes out the casing's bounce on the bearing's spring
def law_cfg(m):
    """Round 28's law (its B2, row 5) for shape m: the soft hold of the casing to its place and the damper that rides with the cable, through the bearing."""
    h = r28.hold_of(m/a); return dict(ka=r28.KA*h, ca=r28.CA*h, eta=r28.eta_of(m/a))
def combo(m, lines="ring", tie=N_TIE, reach=N_LINE_REACH, f=HOLD_F, td=HOLD_TD):
    """The combination of this round, shape by shape.
       shapes 1 to tie:        the gap held by the bearing's spring, with a damper across it ; worked vertical lines hold the casing with f times the threshold
       shapes tie+1 to reach:  the gap free ; lines == 'ring': the lines hold the casing to its place (no delay) ; lines == 'ground': round 28's law through the bearing
       shorter shapes:         round 28's law through the compensation tracks
       shape 0 (the even swelling): the gap held, no hold from outside"""
    if m == 0: return dict(kb=KB_TIE, cb=CB_TIE)
    if m <= tie: return dict(kb=KB_TIE, cb=CB_TIE, kv=f*TH[m] if m in TH else f*static_threshold(m), dv=f*(TH[m] if m in TH else static_threshold(m))*td)
    if m <= reach and lines == "ring": return dict(kv=KV_PLACE, dv=CV_PLACE)
    return law_cfg(m)
def book_cfg(m): return dict(kb=KB_TIE)     # the book's bearing: it holds the gap at every shape

# =====================================================================================================================
def part_0():
    part("PART 0.  The models and their checks")
    P("""  LIN    round 27's equations of small motions with round 28's additions, one shape (m waves around the ring) at a time.                 [from a formula]
  SIM    round 27's time simulation with lumped masses, with this round's holds added by subclassing.                                  [simulated]
  MODAL  LIN's equations stepped in time, every shape together, with true delays and loads that move.                                  [simulated]
  FLAT-T the two equations of round 29's Part 1 on a straight strip, stepped in time the same way.                                     [simulated]
  The ring: cable %.0f kg/m at %.0f m/s retrograde, casing %.0f kg/m, %.0f m/s past each other, tension %.2f GN, bearing load %.0f N/m, radius %.0f m."""
      % (MU_C, -V_C, MU_S, U_REL, T0/1e9, P0, a))
    head("0.1 Round 29's equations against round 28's LIN  [from a formula, two separate writings]")
    Pr = r29.params(EA_s=EA_S0, EA_c=EA_C + T0); rows = []
    for m, kb in ((1, 1e7), (8, 1e7), (64, 1e7), (1000, 1e7), (1000, 1e5), (16000, 1e7)):
        g9 = r29.ring_growth(m, Pr, gap="spring", kappa=kb)[0]; g8 = r28.g28(m, kb, ei_s=0, ei_c=0, normal="cable"); rows.append((m, kb, g9, g8))
        P("  shape %6d, bearing spring %.0e N/m2: growth %.6e 1/s (round 29's equations) ; %.6e 1/s (round 28's LIN, standing push along each body's own curve)" % (m, kb, g9, g8))
    assert all(abs(x[2] - x[3]) < 2e-3*max(x[3], 1e-6) for x in rows)
    P("  They agree.  (Round 29's own figures took the cable's stiffness as E A ; round 27 takes E A + T for a cable already stretched.  With the same figure in both the roots are the same.)")
    head("0.2 MODAL against the roots, with a delay  [simulated, against a formula]")
    ms = np.arange(1, 6); cfg = lambda m: dict(kb=KB_TIE, kv=HOLD_F*TH[int(m)], dv=HOLD_F*TH[int(m)]*HOLD_TD); chk = {}
    P("  Shapes 1 to 5, the gap held, the lines' hold at %.0f times the threshold, damping term %.0f s, filter %.1f rad/s.  Growth rate, 1/s (negative: it dies away):" % (HOLD_F, HOLD_TD, HOLD_WF))
    for tau in (0.0, TAU_GROUND, 60.0, 90.0):
        g = sim_rate(ms, cfg, tau_l=tau, wf_l=HOLD_WF); lin = [lin_rate(int(m), cfg, tau_l=tau, wf_l=HOLD_WF) for m in ms]; chk[tau] = (g.tolist(), lin)
        P("  delay %3.0f s:  MODAL, true delay: " % tau + " ".join("%+.2e" % x for x in g) + "    roots, the delay in its Pade form: " + " ".join("%+.2e" % x for x in lin))
    P("  Where a shape grows the two agree to a few percent.  Where it does not, MODAL shows the start dying away and the roots show the slowest motion left (see B3).")
    OUT["0"] = dict(lin_check=rows, delay_check={str(k): v for k, v in chk.items()})

# =====================================================================================================================
def run_hold(N, T, start, n_tie=N_TIE, kv=None, td=HOLD_TD, tau=0.0, wf=HOLD_WF, ea_s=EA_S0, mcut=None, kb=1e5, dt=0.25, every=600.0, ms_=None, Cls=None, ext=None, both=False):
    """[SIM] a run with the lines' hold.  Returns the times, the casing's amplitude in each shape, the largest pull of the hold (N for each meter of ring) and its fastest change."""
    Cls = Cls or Sim30; ms_ = ms_ or tuple(sorted(start)); mcut = mcut or max(max(ms_), n_tie or 1)
    S = Cls(N, kb, n_tie=n_tie, hold=(dict(kv=kv, td=td, tau=tau, wf=wf) if kv else None), ea_s=ea_s, mcut=mcut, dt=dt, ext=ext); S.set_shapes(start)
    rec = dict(f=0.0, r=0.0, prev=None, gap=0.0)
    def ex(s):
        f = np.abs(s.Fhold).max(); rec["f"] = max(rec["f"], f)
        return f
    # the fastest change of the pull is taken between steps
    ts = []; X = {m: [] for m in ms_}; n = int(round(T/dt)); ev = int(round(every/dt)); prev = None
    for i in range(n + 1):
        if i % ev == 0:
            ts.append(S.t); sh = S.shapes(ms_)
            for m in ms_: X[m].append((samp(m, sh[m]), abs(cen(sh[m])[0]) if m == 1 else abs(sh[m][0])) if both else samp(m, sh[m]))
        if i < n:
            S.step(); f = S.Fhold
            if prev is not None: rec["r"] = max(rec["r"], float(np.abs(f - prev).max())/dt)
            prev = f.copy(); rec["f"] = max(rec["f"], float(np.abs(f).max())); rec["gap"] = max(rec["gap"], float(np.abs(S.gap - S.gap.mean()).max()))
            if not np.isfinite(S.zc).all() or np.abs(S.zs).max() > 2*S.aa: break
    return np.array(ts), {m: np.array(v) for m, v in X.items()}, rec
LINE_SETS = (("445 lines, 100 km apart", 444.7, 1.0), ("1,779 lines, 25 km apart", 1778.9, 1.0), ("3,558 lines, 12.5 km apart", 3557.9, 1.0),
             ("445 lines, ten times heavier", 444.7, 10.0), ("3,558 lines, ten times heavier", 3557.9, 10.0), ("3,558 lines, a hundred times heavier", 3557.9, 100.0))
def part_b():
    part("PART B.  Vertical anchor lines for the long shapes")
    head("B0. The line, and what it can do from the ground and from the ring")
    P("""  The line is round 23's vertical line as round 27 worked it (its B0): a pull of 100 t at the ground, %.1f t of line, %.0f km long, top pull %.1f kN.  For each meter of line
  taken in at the ground the top pull rises %.2f N.  A line ten times heavier has ten times each.  [ROUND 27, from round 9's elastic hanging line ; not recomputed]
  Worked from the ground: a spool at the anchorage.  The change of pull reaches the ring after the stretch wave has climbed the line, %.0f s.  [from a formula: 700 km at %.0f m/s]
  Worked from the ring: a winch at the top of the line, on the casing.  It acts at once.  The line travel is the same to within the line's own stretch (the line is a spring
  of %.2f N/m whichever end is reeled).  The winch, its motor and its store of line then ride on the casing.  [ASSUMED: no delay ; the machine is not designed here]
  A line only pulls.  It holds a shape by pulling harder where the casing is high and easing where it is low, so it needs a standing pull to ease from: its own %.0f kN."""
      % (LINE_MASS/1e3, LINE_LEN/1e3, LINE_TOP/1e3, LINE_DV, TAU_GROUND, C_LINE, LINE_DV, LINE_TOP/1e3))

    head("B1. How stiff the hold must be  [LIN]")
    P("  The gap is held for these shapes (bearing spring %.0e N/m2), so the casing takes the cable with it.  The threshold is round 27's 'steady in every case':" % KB_TIE)
    P("  the least stiffness of the lines, added up over the ring, for which the ring's stiffness as the turning ground sees it is positive.  In MN for each meter the casing moves.")
    P("  casing along its length | " + " | ".join("shape %d" % m for m in range(1, 9)))
    B1 = {}
    for ea in (0.0, 1e10, 1e11, EA_S0, 1e12, 1e13):
        row = [static_threshold(m, ea_s=ea) for m in range(1, 9)]; B1["%.3g" % ea] = row
        P("  %s | " % (("%.2e N" % ea).rjust(23) if ea else "free to slide (joints)".rjust(23)) + " | ".join(("%7.1f" % (k*LR/1e6)) if k < 1e7 else " cannot" for k in row))
    P("  With the casing's pieces free to slide along the ring, lines that pull only along the radius cannot hold any shape, at any stiffness (round 27's finding, confirmed).")
    P("  With %.2e N along its length (round 28's figure) the thresholds for shapes 1 to 5 are %s MN/m.  From shape 3 up the threshold is close to" % (EA_S0, ", ".join("%.1f" % (TH[m]*LR/1e6) for m in range(1, 6))))
    P("  (m v2 - T) x (waves)^2 / (radius)^2 x (the ring's length) = %.2f MN/m x (waves)^2: the %.0f GN of the 'hypersonic stiffness', which the lines have to out-pull." % (K_EFF/a**2*LR/1e6, K_EFF/1e9))
    OUT["B1"] = dict(thresholds_N_m2=B1, TH={str(k): v for k, v in TH.items()})

    head("B2. A set of worked lines for shapes 1 to 5  [from a formula, from B1 and the line's figures]")
    P("  [ASSUMED, swept in B3] The hold is set at %.0f times the threshold, shape by shape: the control sorts the casing's move into shapes 1 to 5 and gives each its own stiffness." % HOLD_F)
    P("  For each meter of amplitude of the shape, at the line where the shape is highest:")
    P("  the set of lines                      | line mass for each | standing pull, all lines  | shape | change of pull | of the line's | line taken in or let out")
    P("                                        | meter of ring      | for each meter of ring    |       | at a line      | own top pull  | for each meter")
    B2 = {}
    for nm, n, sc in LINE_SETS:
        kgm = n*sc*LINE_MASS/LR; q0 = n*sc*LINE_TOP/LR; B2[nm] = dict(n=n, scale=sc, kg_m=kgm, q0=q0, rows={})
        for m in (1, 2, 3, 5):
            f = HOLD_F*TH[m]*LR/n; B2[nm]["rows"][m] = dict(f=f, share=f/(sc*LINE_TOP), reel=f/(sc*LINE_DV))
            P("  %-37s | %s | %s | %5d | %11.1f kN | %10.1f %%  | %9.0f m" % (nm if m == 1 else "", ("%10.1f kg/m" % kgm) if m == 1 else " "*15, ("%7.0f N/m (%.2f %% of the casing's weight)" % (q0, 100*q0/P0)) if m == 1 else " "*45,
                                                                           m, f/1e3, 100*f/(sc*LINE_TOP), f/(sc*LINE_DV)))
    mtot = HOLD_F*TH[5]*LR/LINE_DV*LINE_MASS
    P("""  The line travel for each meter depends only on the total mass of line: (hold stiffness) x (%.1f t) / (%.2f N/m) / (mass of all the lines).  For shape 5 that is
  %.2e kg m for each meter, so 1 km of line for each meter takes %.0f kg of line on each meter of ring and 100 m for each meter takes %.0f kg/m.
  A line can ease only as far as slack.  So a set can hold shape 5 only while its amplitude is under (the line's top pull) / (change of pull for each meter):
  %s.
  The standing pull of the lines is weight the cable has to carry.  It lowers the cable's tension by (standing pull for each meter) x (radius): %.1f GN for each 100 N/m."""
      % (LINE_MASS/1e3, LINE_DV, mtot, mtot/1000/LR, mtot/100/LR, " ; ".join("%s: %.0f m" % (nm, 1/B2[nm]["rows"][5]["share"]) for nm, _, _ in LINE_SETS), 100*a/1e9))
    OUT["B2"] = B2

    head("B3. The delay the hold stands, from the ground and from the ring  [LIN roots, and MODAL with the true delay]")
    P("  Shapes 1 to 5, gap held (%.0e N/m2), casing %.2e N along its length.  The lines' pull is late by the delay and goes through a filter (corner %.1f rad/s)." % (KB_TIE, EA_S0, HOLD_WF))
    P("  'holds' = no motion of shapes 1 to 5 grows faster than 3e-6 1/s (an e-fold time of four days).  Otherwise the shape that grows fastest and its e-fold time.")
    taus = (0.0, 20.0, TAU_GROUND, 50.0, 60.0, 90.0)
    P("  hold (x threshold) | damping term | " + " | ".join(("delay %.0f s" % t).rjust(22) for t in taus))
    B3 = {}
    for f in (1.2, 2.0, 3.0):
        for td in (30.0, 100.0, 300.0):
            cfg = lambda m: dict(kb=KB_TIE, kv=f*TH[m], dv=f*TH[m]*td); row = []
            for tau in taus:
                g = [lin_rate(m, cfg, tau_l=tau, wf_l=HOLD_WF) for m in range(1, 6)]; bad = [(m + 1, x) for m, x in enumerate(g) if x > 3e-6]
                row.append("holds" if not bad else "shape %d: %s" % (max(bad, key=lambda b: b[1])[0], tfmt(max(b[1] for b in bad)))); B3["%.1f,%.0f,%.0f" % (f, td, tau)] = g
            P("  %18.1f | %10.0f s | " % (f, td) + " | ".join(x.rjust(22) for x in row))
    P("""  (A growth slower than 3e-6 1/s, four days, is counted as 'holds' here.  What is left under it is the bearing's own bounce, which the filtered pull still reaches a little:
  e-fold times of %s days at shapes 1 to 5 with the hold as set.  A damper across the gap for these shapes removes it: with %.0e N s/m2 the slowest motion of each of
  shapes 1 to 5 dies away, at %s 1/s.  The combination of this round carries that damper.)"""
      % (", ".join("%.0f" % (1/max(lin_rate(m, lambda m_: dict(kb=KB_TIE, kv=HOLD_F*TH[m_], dv=HOLD_F*TH[m_]*HOLD_TD), wf_l=HOLD_WF), 1e-12)/86400) for m in range(1, 6)), CB_TIE,
         ", ".join("%.1e" % lin_rate(m, combo, wf_l=HOLD_WF) for m in range(1, 6))))
    ms = np.arange(1, 6); cfg = lambda m: dict(kb=KB_TIE, kv=HOLD_F*TH[int(m)], dv=HOLD_F*TH[int(m)]*HOLD_TD)
    P("  [MODAL, the true delay, the hold as set: %.0f x threshold, %.0f s]  growth rate of shapes 1 to 5, 1/s:" % (HOLD_F, HOLD_TD))
    for tau in (0.0, TAU_GROUND, 60.0):
        g = sim_rate(ms, cfg, tau_l=tau, wf_l=HOLD_WF); B3["modal,%.0f" % tau] = g.tolist()
        P("     delay %3.0f s: " % tau + " ".join("%+.2e" % x for x in g) + "   " + ("every shape dies away" if (g < 0).all() else "shape %d grows, e-fold %s" % (int(np.argmax(g)) + 1, tfmt(g.max()))))
    P("  So a spool on the ground (%.0f s) holds shapes 1 to 5 with the hold as set, and a delay of 60 s does not.  The margin is %.0f s, and the filter a real hold needs is part of it." % (TAU_GROUND, 50 - TAU_GROUND))
    P("  [swept] the filter's corner, the hold as set, delay %.0f s: " % TAU_GROUND + " ; ".join("%.2f rad/s: %s" % (w, "holds" if max(lin_rate(m, cfg, tau_l=TAU_GROUND, wf_l=w) for m in range(1, 6)) < 3e-6 else "grows") for w in (0.02, 0.05, 0.1, 0.2, 0.5)))
    OUT["B3"] = B3
    clock()

    head("B4. The hold in the time simulation  [SIM, 99 masses]")
    kv = {m: HOLD_F*TH[m] for m in range(1, 6)}; start = {m: np.array([1, 1j, 1, 1j, 0, 0, 0, 0], complex) if m == 1 else np.array([1, 0, 1, 0, 0, 0, 0, 0], complex) for m in range(1, 6)}
    P("  Shapes 1 to 5 started together at 1 m in the cable and the casing.  The bearing holds the gap for shapes 1 to 5 (spring 1e5 N/m2 in SIM, so that the time step can be 0.25 s).")
    P("  Casing %.2e N along its length.  Printed: the casing's amplitude in each shape, in meters (for shape 1 the shift of its circle)." % EA_S0)
    B4 = {}
    cases = (("no lines", None, 0.0, EA_S0, 3600.0), ("lines worked from the ring (no delay)", kv, 0.0, EA_S0, 14400.0), ("lines worked from the ground (%.0f s)" % TAU_GROUND, kv, TAU_GROUND, EA_S0, 14400.0),
             ("a delay of 90 s", kv, 90.0, EA_S0, 14400.0), ("from the ring, casing's joints free to slide", kv, 0.0, 0.0, 14400.0))
    for nm, k, tau, ea, T in cases:
        ts, X, rec = run_hold(99, T, start, kv=k, tau=tau, ea_s=ea, every=T/4); B4[nm] = dict(t=ts.tolist(), amp={str(m): v.tolist() for m, v in X.items()}, f=rec["f"], rate=rec["r"])
        P("  %s:" % nm)
        for i, t in enumerate(ts): P("     %5.0f min: " % (t/60) + "  ".join("shape %d %9.3g" % (m, X[m][i]) for m in X))
        if len(ts) < 5: P("     the run was stopped here: the ring had run away.")
        elif k:
            n, sc = 3557.9, 10.0; fl = rec["f"]*LR/n
            P("     largest pull asked of the lines %.1f N for each meter of ring ; fastest change %.2f N/m each second.  With 3,558 lines ten times heavier that is %.0f kN at a line"
              % (rec["f"], rec["r"], fl/1e3))
            P("     (%.1f %% of its top pull), %.0f m of line, and %.1f m/s of line at the fastest." % (100*fl/(sc*LINE_TOP), fl/(sc*LINE_DV), rec["r"]*LR/n/(sc*LINE_DV)))
    lin = [r28.g28(m, 1e5) for m in range(1, 6)]
    P("  [LIN] the same shapes with no lines grow with e-fold times of " + ", ".join("%.1f" % (1/g/60) for g in lin) + " minutes.")
    OUT["B4"] = B4
    clock()

    head("B5. The casing's joints free to slide  [LIN]")
    P("""  With the joints free the casing passes nothing along the ring.  A stretch of casing on a cable that is tilted by the shape is then pulled along the ring by its own
  weight, %.0f N for each meter and each unit of slope, and slides downhill.  Vertical lines do not touch that.  What can:""" % P0)
    msl = (1, 2, 3, 4, 5, 8, 16, 64, 250, 1000, 4000, 16000)
    P("  e-fold time of the fastest growth, by shape.  The combination of Part A (lines from the ring) otherwise.")
    P("  what holds the casing along the ring".ljust(64) + " | " + " | ".join(("%d" % m).rjust(8) for m in msl))
    B5 = {}
    def rowp(nm, fn):
        g = [fn(m) for m in msl]; B5[nm] = g; P("  %-62s | " % nm + " | ".join(tfmt(x).rjust(8) for x in g))
    rowp("joints locked, %.2e N" % EA_S0, lambda m: lin_rate(m, combo))
    rowp("joints free, nothing", lambda m: lin_rate(m, combo, ea_s=0.0))
    for kt, ct in ((0.1, 10.0), (1.0, 30.0), (10.0, 100.0), (100.0, 300.0)):
        rowp("joints free, the LIMs hold its place: %.1f N/m2, %.0f N s/m2" % (kt, ct), lambda m: lin_rate(m, lambda m_: dict(combo(m_), kt=kt, ct=ct), ea_s=0.0))
    for ea in (1e9, 1e10, 1e11):
        rowp("joints that carry %.0e N along the ring" % ea, lambda m: lin_rate(m, combo, ea_s=ea))
    slope = LIM_N/P0
    P("""  The LIMs' hold is a thrust that answers the casing's move along the ring from its place.  It steadies the long shapes and not the short ones: the pull along the ring
  grows with the slope, and the slope of a short shape is steep.  The LIMs have %.2f N/m.  That holds the casing only on slopes under %.1e, which is %.0f m of
  amplitude at shape 1, %.0f m at shape 5, %.1f m at 100 waves, %.2f m at 1,000 waves and %.0f mm at 16,000 waves.  [from the book's thrust figure ; the LIMs as machines are not modeled]
  A casing that carries load along its length does it at every shape.  1e10 N is enough for shapes 3 and up ; the hold of shapes 1 and 2 by vertical lines wants %.0e N or more.
  So with the joints free, vertical lines cannot hold the long shapes, and nothing in the book's hardware holds the short ones.  The joints have to carry load along the ring
  for motions of seconds to hours, whatever they do over a day.  [what a real joint does is not known here ; see the report]"""
      % (LIM_N, slope, slope*a, slope*a/5, slope*a/100, slope*a/1000, 1e3*slope*a/16000, 1e11))
    OUT["B5"] = B5

    head("B6. The lines beside the LIMs sliding the casing along the ring  [LIN ; the LIM figures are round 28's least-force law, recomputed]")
    P("  shape | lines: stiffness (2 x threshold) | pull for 1 m, each meter of ring | delay stood | LIMs: thrust for 1 m | casing slides | largest amplitude in %.2f N/m | delay stood" % LIM_N)
    B6 = {}
    for m in range(1, 9):
        t = r28.least_force(m, BT, kb=r28.KB_B1, normal="casing")
        okd = [tau for tau in (1.0, 3.0, 10.0, 30.0, 60.0, 120.0, 300.0) if r28.delayed(t["A"], t["B"], t["Kg"], tau, slow=0.05) < GROWS]
        cfg = lambda m_: dict(kb=KB_TIE, kv=HOLD_F*TH[m_], dv=HOLD_F*TH[m_]*HOLD_TD)
        okl = [tau for tau in (0.0, 20.0, 41.0, 50.0, 60.0, 90.0) if lin_rate(m, cfg, tau_l=tau, wf_l=HOLD_WF) < 3e-6]
        B6[m] = dict(K=HOLD_F*TH[m]*LR, pull=HOLD_F*TH[m], lim=float(t["F"][0]), slide=t["ws"], lim_delay=max(okd) if okd else 0.0, line_delay=max(okl) if okl else -1)
        P("  %5d | %10.1f MN/m                  | %8.2f N/m                       | %7s     | %10.2f N/m       | %8.0f m    | %14.2f m              | %s"
          % (m, HOLD_F*TH[m]*LR/1e6, HOLD_F*TH[m], ("%.0f s" % max(okl)) if okl else "none", t["F"][0], t["ws"], LIM_N/t["F"][0], ("%.0f s" % max(okd)) if okd else "under 1 s"))
    P("""  The two are different tools.  The lines push on the ring from outside, hold the gap, and need the casing to carry load along its length.  Their pull is small
  for each meter of ring and large at each line.  The LIMs push the cable and the casing against each other along the ring ; they hold a shape by sliding the casing tens of
  meters along the cable, which works only if the casing is free to slide that far, and their law here is the best case (it knows every position and speed of the shape).
  The LIMs run out of thrust at 7 m of shape 1 and at half a meter of shape 5.  A hold by LIMs was not put through SIM in any round.  [LIN only]""")
    OUT["B6"] = {str(k): v for k, v in B6.items()}

    head("B7. Can the lines give the measurement of the casing's place?  [from a formula]")
    dr = 1e-3; dT = LINE_KZZ*dr
    P("""  A line is a spring of %.2f N/m between the ground and the casing.  Its top pull is %.0f kN.  To see the casing move %.0f mm from the line's own pull, the pull would have to be
  read to %.3f N, which is %.1e of itself.  The line also stretches with its own temperature and swings in the wind of the lower atmosphere, and its news of the top
  is %.0f s old when it reaches the ground.  So the line's pull and length do not give the casing's place to millimeters.  They give it to about the line's own stretch under
  its disturbances, which was not worked out.  [not computed: the line's thermal stretch and swing]
  What the lines do give is a place for a ranging station: every anchorage sits under its line's top, %.0f km below it, on bedrock whose place is known.  A range measured
  along the line's path takes %.1f ms each way.  The accuracy of such a range was not taken from a source in this round.  [unverified]
  For shapes 1 to 5 the need is modest: the hold is %.1f to %.1f N/m for each meter of error, so an error of 0.1 m asks the lines for 0.04 to 0.75 N/m they do not need to give.
  For the shapes of Part A's law (6.3 to 450 km) the casing's place has to be known every few kilometers along the ring, to a few millimeters, about twenty times a second.
  Lines 12.5 to 100 km apart cannot give that between themselves.  It would have to come from sensors on the casing (see A5)."""
      % (LINE_KZZ, LINE_TOP/1e3, 1e3*dr, dT, dT/LINE_TOP, TAU_GROUND, LINE_LEN/1e3, 1e3*LINE_LEN/299792458.0, HOLD_F*TH[1], HOLD_F*TH[5]))

# =====================================================================================================================
RUN_DIR = os.path.join(ROOT, "runs", "rising_radius_design_165", "ch9_optimal", "L2_N165_P12MW")
def day_state(i, rows):
    """Round 27's models set to day i of the design run of the deployment (as round 27b does it), in a namespace of their own.  The run's speeds are printed to 0.01 m/s, which
    leaves the tension from the cable's balance uncertain by a few MN ; the cable's speed is moved inside that rounding so that the balance gives the run's own tension."""
    ns = r28.r27_namespace(); rw = rows[i]; aa = float(rw["r_m"]); vc = -float(rw["v_cable_m_s"]); vs = -float(rw["v_casing_m_s"]); Trun = float(rw["tension_GN"])*1e9
    def setv(v):
        ns.update(a=aa, LR=2*math.pi*aa, V_C=v, V_S=vs, OM_C=v/aa, OM_S=vs/aa, G_A=ns["GM"]/aa**2, M_RING=(ns["MU_C"] + ns["MU_S"])*2*math.pi*aa); return ns["balance"]()[1]
    lo, hi = vc - 0.05, vc + 0.05
    for _ in range(60):
        mid = 0.5*(lo + hi)
        if setv(mid) > Trun: lo = mid          # the cable runs westward (negative): a more negative speed gives more tension
        else: hi = mid
    T = setv(0.5*(lo + hi))
    return ns, dict(day=float(rw["day"]), a=aa, vrel=float(rw["v_rel_m_s"]), T_run=Trun, T=T, dv=0.5*(lo + hi) - vc)
def part_f():
    part("PART F.  The cable that cannot push: days 0 to 20 of the deployment with a cable that carries tension only")
    rows = list(csv.DictReader(open(os.path.join(RUN_DIR, "rising_radius_daily.csv"))))
    P("""  [SIM] Round 27's lumped masses, with the cable's springs changed so that a spring pulls when it is longer than its rest length and does nothing when it is shorter.
  The casing's pieces are free along the ring, as in round 27b.  The states are those of the design run of the deployment (the one round 27b used).  Bearing spring 1e3 N/m2.
  The start is the whole ring moved off-center as a plain shift, every mass keeping its speed.  Printed: how far the casing's circle is off-center, in meters.
  'both ways' is round 27b's cable, which can push.  'slack' is the share of the cable's pieces that are slack at that moment.""")
    z0 = np.array([1, 1j, 1, 1j, 0, 0, 0, 0], complex); F = {}; times = (0, 20, 40, 60, 80, 100, 120)
    def run(Cls, N, to, amp, T=7200.0, shape=1, kb=1e3, dt=0.5):
        S = Cls(N, kb, tension_only=to, dt=dt, mcut=16)
        S.set_shapes({shape: amp*(z0 if shape == 1 else np.array([1, 0, 1, 0, 0, 0, 0, 0], complex))})
        ts, X, ex = S.run(T, 1200.0, ms_=(shape,), extra=lambda s: s.slack)
        return np.array([samp(shape, x) for x in X[shape]]), np.array(ex)
    def fit(d): return 2400.0/math.log(d[6]/d[4]) if d[6] > d[4] > 0 else float("inf")           # the e-fold time over the last 40 minutes
    for i in (0, 2, 5, 10, 20):
        ns, st = day_state(i, rows); Cls = sim_class(ns); F[i] = dict(st)
        P("\n  Day %.0f: the cable passes the casing at %.1f m/s, tension %.1f MN (the run's ; the cable's speed moved by %+.4f m/s to match it)." % (st["day"], st["vrel"], st["T"]/1e6, st["dv"]))
        P("     start | cable      | " + " | ".join(("%d min" % t).rjust(9) for t in times) + " | e-fold over the last 40 min | slack at 40, 80, 120 min")
        for amp in (1.0, 100.0):
            for to in (False, True):
                d, ex = run(Cls, 49, to, amp); F[i]["%g,%s" % (amp, to)] = dict(d=d.tolist(), slack=ex.tolist(), efold=fit(d))
                P("     %4.0f m | %-10s | " % (amp, "tension only" if to else "both ways") + " | ".join(("%.4g" % v).rjust(9) for v in d) + " | %8.1f min                | %s"
                  % (fit(d)/60, ("%.2f, %.2f, %.2f" % (ex[2], ex[4], ex[6])) if to else "-"))
    clock()
    head("F2. Checks on day 0  [SIM]")
    ns, st = day_state(0, rows); Cls = sim_class(ns)
    class Free(Cls):
        def _spr(self, z, ea, lr): return np.zeros(len(z), complex), np.zeros(len(z))
    d, _ = run(Free, 49, False, 1.0); F["free"] = d.tolist()
    P("  No springs along the cable at all (every mass a satellite, tied to the casing only across the gap): " + " ".join("%.3g" % v for v in d) + " m.  It drifts ; it does not run away.")
    d99, e99 = run(Cls, 99, True, 1.0); d5, _ = run(Cls, 49, True, 1.0, kb=1e5, dt=0.1); F["n99"] = d99.tolist(); F["kb1e5"] = d5.tolist()
    P("  Tension only, 99 masses in place of 49:  " + " ".join("%.4g" % v for v in d99) + " m.   Bearing spring 1e5 in place of 1e3: " + " ".join("%.4g" % v for v in d5) + " m.")
    for sh in (2, 8):
        a_, _ = run(Cls, 99, False, 1.0, T=3600.0, shape=sh); b_, e_ = run(Cls, 99, True, 1.0, T=3600.0, shape=sh); F["shape%d" % sh] = dict(both=a_.tolist(), tension=b_.tolist(), slack=e_.tolist())
        P("  Shape %d started at 1 m, 99 masses, at 0, 20, 40 and 60 min: both ways %s m ; tension only %s m (slack %s)."
          % (sh, ", ".join("%.3g" % v for v in a_), ", ".join("%.3g" % v for v in b_), ", ".join("%.2f" % v for v in e_[1:])))
    P("""  What the runs show.  On day 0 the cable has no tension, and for the first ten minutes or so the whole cable is slack and the ring moves as free satellites do: it drifts.
  The drift takes up the slack on part of the ring.  From then on a third to three quarters of the cable is taut, the taut part pulls as a hoop does, and the shift runs
  away.  Once it is running away it grows faster than the cable that can push, not slower.  So round 29's doubt is answered: a cable that cannot push still runs away
  on day 0.  It starts a little later, and that is all the difference.  From day 5 on, a 1 m shift does not slacken the cable in the first hour and the two cables
  are the same until the shift is hundreds of meters ; a 100 m shift slackens it on every day to day 20, once it has grown to kilometers.
  [Limits] The slack cable here is pieces that pass no force.  A real slack cable inside a casing with a 100 mm gap would buckle sideways and touch.  That is not modeled.""")
    OUT["F"] = {str(k): v for k, v in F.items()}

# =====================================================================================================================
def standing(loads, mmax=3000, kb=KB_TIE, ea_s=EA_S0, width=L_CRAFT, cfg=None, nphi=3600, extra_phi=()):
    """[LIN statics] The standing shape of the ring under loads that stand on the casing: (angle around the ring in radians, weight in N).  Returns the angles, the cable's move
    outward there from shapes 2 and up, and the amplitudes of shape 1 (the shift) and shapes 2 to 8.  cfg: holds that are in place (the combination), or none.
    The even part (the whole ring a little lower) is not in it ; see C0."""
    phi = np.concatenate((np.linspace(-math.pi, math.pi, nphi, endpoint=False), np.asarray([p for p, _ in loads]), np.asarray(extra_phi, float))); u = np.zeros(len(phi)); amp = {}; u1 = 0j
    for m in range(1, mmax + 1):
        x = m*width/(2*a); q = 2.0/LR*(math.sin(x)/x)*sum(F*np.exp(-1j*m*p) for p, F in loads)
        if abs(q) < 1e-30: amp[m] = 0.0; continue
        if cfg is None: M, C, K = r28.mats28(m, kb, ea_s=ea_s); lf = -1j*m*OM_S; y = np.linalg.solve(M*lf*lf + C*lf + K, np.array([0, 0, -q, 0], complex))
        else:
            A, _, Bf = ring_system([m], cfg, ea_s=ea_s); lf = -1j*m*OM_S; col = 0 if cfg(m).get("kb", 0.0) > 0 else 2      # gap free: the bearing passes the load to the cable
            y = np.linalg.solve(lf*np.eye(A[0].shape[0]) - A[0], Bf[0][:, col]*(-q))[:4]
        amp[m] = abs(y[0])
        if m >= 2: u += (y[0]*np.exp(1j*m*phi)).real
        else: u1 = y[0]
    return phi, u, amp, u1
def part_c():
    part("PART C.  Fixed loads and where they are put")
    Fp = M_CRAFT*R.G_NET
    head("C0. One load, and how it compares with round 29  [LIN statics]")
    phi, u, amp, u1 = standing([(0.0, Fp)])
    K0 = sum(mu*(3*om**2 - 2*G_A/a) for mu, om in ((MU_C, OM_C), (MU_S, OM_S))) + EA_C/a**2
    P("""  The load is the book's 5,000 t standing on 124 m of casing: %.1f MN.  The casing carries %.2e N along its length, the bearing holds the gap, and nothing else holds the ring.
  Shape 1 (the shift): %.1f m.  Shapes 2 and up, at the load: %.1f m outward ; at the far side %.1f m ; the farthest inward %.1f m, %.0f degrees from the load.
  Round 29 found 9.3 m and 7.5 m.  The even part, the whole ring a little lower, is %.2f m for each such load (round 29's formula: each body keeps its angular momentum).
  Every figure in this part is a place where the forces cancel.  None of them is held unless the holds of Parts A and B are in place."""
      % (Fp/1e6, EA_S0, abs(u1), u[3600], u[0], -u[:3600].min(), abs(math.degrees(phi[int(np.argmin(u[:3600]))])), -Fp/LR/K0))
    C = dict(one=dict(shift=abs(u1), at_load=u[3600], far=u[0], min=u[:3600].min())); sw = []
    for ea, kb in ((1e10, KB_TIE), (1e11, KB_TIE), (1e13, KB_TIE), (EA_S0, 1e5), (EA_S0, 1e9)):
        e_ = standing([(0.0, Fp)], ea_s=ea, kb=kb, mmax=1500); sw.append("casing %.3g N, bearing spring %.0e N/m2: shift %.1f m, at the load %.1f m" % (ea, kb, abs(e_[3]), e_[1][3600]))
    P("  [swept] " + " ; ".join(sw) + ".")
    P("  With the casing's joints free there is no such balance at all: the casing slides along the tilted cable (round 29).")
    P("  The cable's move outward around the ring from one load (shapes 2 and up), in meters, by the angle from the load:")
    angs = (0, 5, 10, 20, 30, 45, 60, 90, 120, 150, 180)
    P("     " + " | ".join("%4d deg" % d for d in angs)); P("     " + " | ".join("%8.2f" % u[int(round((d + 180)*10)) % 3600] for d in angs))
    C["influence"] = {d: float(u[int(round((d + 180)*10)) % 3600]) for d in angs}
    P("  The shape is a corner at the load, %.1e radian (the load over the %.0f GN), with the rest of the ring bent to meet it." % (Fp/K_EFF, K_EFF/1e9))

    head("C1. Equal loads placed evenly, and unevenly  [LIN statics]")
    P("  N loads of %.1f MN each.  'Departure' is the largest move of the cable from its circle, outward or inward, from shapes 2 and up.  'Shift' is shape 1." % (Fp/1e6))
    P("  N  | placed evenly: departure | shift | all within a quarter of the ring: departure | shift | at random, 20 draws: departure (middle ; worst) | shift (middle ; worst) | the even part")
    rng = np.random.default_rng(30); C1 = {}
    for N in (1, 2, 3, 6, 12, 24):
        ev = standing([(2*math.pi*j/N, Fp) for j in range(N)]); qu = standing([(0.5*math.pi*j/N, Fp) for j in range(N)])
        rd = [standing([(p, Fp) for p in rng.uniform(0, 2*math.pi, N)], mmax=600, nphi=720) for _ in range(20)]
        de = np.abs(ev[1]).max(); dq = np.abs(qu[1]).max(); dr = sorted(np.abs(x[1]).max() for x in rd); sr = sorted(abs(x[3]) for x in rd)
        C1[N] = dict(even=(de, abs(ev[3])), quarter=(dq, abs(qu[3])), random=(dr[10], dr[-1], sr[10], sr[-1]), mean=-N*Fp/LR/K0)
        P("  %2d | %12.2f m           | %5.2f | %20.1f m                     | %5.1f | %16.1f m ; %6.1f m                    | %8.1f m ; %6.1f m    | %6.2f m"
          % (N, de, abs(ev[3]), dq, abs(qu[3]), dr[10], dr[-1], sr[10], sr[-1], -N*Fp/LR/K0))
    P("  Placed evenly, N loads leave only the shapes whose number of waves is N, 2N, 3N and so on.  The shift is gone from N = 2 on.  Two loads are worse than one for the")
    P("  departure, because they press the ring oval ; from six loads up the departure falls as 1/N: the ring becomes a polygon of N corners.  Placed at random the departure")
    P("  and the shift grow with the number of loads, not fall.")
    OUT["C"] = C; C["C1"] = {str(k): v for k, v in C1.items()}

    head("C2. A rule for placing loads, and how far off it a load can sit  [LIN statics]")
    P("""  The rule.  Write each load as its weight F_j at its angle phi_j around the ring.  For each number of waves m the loads add up to  S_m = sum of F_j exp(-i m phi_j).
  Shape m of the standing shape is S_m times the ring's softness at m waves, and the softness falls about as 1/m2.  So:
     S_1 = 0   the loads' center of weight is at the Earth's center: no shift ;
     S_2 = 0   they do not press the ring oval ; and so on, as far up as the loads allow.
  Equal loads placed evenly make S_m = 0 for every m that is not a multiple of N.  Unequal loads can be placed to do the same for m = 1, 2, 3.
  The ring's softness, the cable's move outward at the load for a pattern of 1 MN in all with m waves [the amplitude of shape m for S_m = 1 MN]:""")
    soft = {m: standing([(0.0, 1e6)], mmax=m)[2][m] for m in (1, 2, 3, 4, 6, 8, 12, 24, 48, 100)}
    P("     " + " | ".join("%d: %.3g m" % (m, v) for m, v in soft.items()))
    N = 6; base = [(2*math.pi*j/N, Fp) for j in range(N)]; e0 = standing(base); C2 = dict(soft=soft)
    P("  How far off.  Six loads placed evenly (departure %.2f m, no shift), then one of them moved along the ring:" % np.abs(e0[1]).max())
    P("     moved by   | departure | shift")
    for s in (1e3, 1e4, 1e5, 1e6, 3e6):
        b = list(base); b[0] = (s/a, Fp); e = standing(b); C2["%g" % s] = (float(np.abs(e[1]).max()), abs(e[3]))
        P("     %8.0f km | %7.2f m | %6.3f m" % (s/1e3, np.abs(e[1]).max(), abs(e[3])))
    b = list(base); b[0] = (0.0, 1.1*Fp); e = standing(b); b2 = base[1:]; e2 = standing(b2); C2["heavier"] = (float(np.abs(e[1]).max()), abs(e[3])); C2["missing"] = (float(np.abs(e2[1]).max()), abs(e2[3]))
    P("  One of the six 10 %% heavier: departure %.2f m, shift %.2f m.  One of the six missing: departure %.1f m, shift %.1f m." % (np.abs(e[1]).max(), abs(e[3]), np.abs(e2[1]).max(), abs(e2[3])))
    P("""  So a load moved 100 km from its even place costs about %.2f m of shift, and the cost rises in proportion.  A load that is missing, or one extra, costs what one
  load alone costs.  The weights matter as much as the places: one load in six 10 %% heavier costs %.2f m of shift.  The rule has to be kept while the loads are being
  built and whenever one is moved or emptied, not only at the end.""" % (C2["100000"][1], C2["heavier"][1]))
    C["C2"] = C2

    head("C3. What placement does for the control, and what it does not  [LIN, SIM]")
    cf = lambda m: combo(m, lines="ring"); one = standing([(0.0, Fp)], cfg=cf, mmax=400); six = standing([(2*math.pi*j/6, Fp) for j in range(6)], cfg=cf, mmax=400)
    pull1 = max(HOLD_F*TH[m]*one[2][m] for m in range(1, 6)); pull6 = max(HOLD_F*TH[m]*six[2][m] for m in range(1, 6))
    sh = {m: one[2][m] for m in range(1, 6)}
    P("""  It does not change the growth.  The growth rates are those of the ring's equations, and a standing load is a constant on the right-hand side: the same roots, the same
  e-fold times, with one load or with twenty-four placed well.  (A load is also mass that rides on the casing.  One 5,000 t load is %.2f kg for each meter of ring when
  spread around it, against the casing's 12,000.  Thousands of them would change the casing's mass and the test of round 28 ; a few do not.  [not modeled: a load's own mass])
  What it does change is how much the holds have to carry all the time, if they are set to hold the design circle:
     one load, the lines holding shapes 1 to 5 (2 x threshold): the shapes rest at %s m and the lines pull with up to %.1f N/m more or less than their standing pull,
        which is %.0f kN at a line with 445 lines and %.0f kN with 3,558 ;
     six loads placed evenly: shapes 1 to 5 are not pressed at all (%.1e N/m).
  And it changes how far the casing's place has to be set off the circle for the shapes whose gap is free.  The cable's standing shape under one load with the holds
  in place moves %.2f m at the most (it is %.2f m at the load) ; under six placed evenly, %.2f m.  The casing has to be told that shape and held to it (Part A), so a smaller shape is a smaller
  thing to get wrong.  The alternative to placing loads well is to let the hold rest about the loaded ring's own shape, as round 27 proposed for the uneven field (its B4).
  Then a badly placed load costs nothing steady, and what matters is only that the shape is known."""
      % (M_CRAFT/LR, ", ".join("%.2f" % one[2][m] for m in range(1, 6)), pull1, pull1*LR/444.7/1e3, pull1*LR/3557.9/1e3, pull6, np.abs(one[1]).max(), one[1][3600], np.abs(six[1]).max()))
    C["C3"] = dict(rest=sh, pull_one=pull1, pull_six=pull6, cable_one=float(one[1][3600]), cable_six=float(np.abs(six[1]).max()))
    # SIM: a load switched on, against LIN
    N = 199; mc = 16
    def ext(s):
        f = np.ones(s.N)
        for m in range(1, mc + 1): f += 2*np.cos(m*s.th0)
        return -Fp/s.N*f, np.zeros(s.N)
    S = Sim30(N, 1e3, ea_s=EA_S0, mcut=mc, dt=0.5, ext=ext)
    ms_ = (1, 2, 3, 4, 6, 8, 12, 16); ts, X, _ = S.run(1200.0, 300.0, ms_=ms_)
    A, ch, Bf = ring_system(ms_, lambda m: dict(kb=1e3), ea_s=EA_S0); M_ = Modal(ms_, A, ch, Bf, 0.5); mm = np.array(ms_)
    def f(t):
        out = np.zeros((len(mm), 3), complex); out[:, 0] = -2*Fp/LR*np.exp(-1j*mm*OM_S*t); return out
    lin = {m: [] for m in ms_}
    for i in range(int(1200/0.5) + 1):
        if i % 600 == 0:
            for j, m in enumerate(ms_): lin[m].append(samp(m, M_.z[j, :4]))
        M_.step(f(M_.t), f(M_.t + 0.5))
    err = {m: float(np.abs(np.array([samp(m, x) for x in X[m]]) - np.array(lin[m])).max()/max(lin[m])) for m in ms_}
    P("  [SIM against MODAL] The 5,000 t load switched on at t = 0, the gap held, no other hold.  SIM with 199 masses carries shapes up to 16, so both models are given the")
    P("  load's shapes up to 16 and no more.  The casing's amplitude after 20 min:")
    P("     " + " ; ".join("shape %d: SIM %.3f m, MODAL %.3f m" % (m, samp(m, X[m][-1]), lin[m][-1]) for m in ms_))
    P("     Largest difference over the run, as a share of the largest amplitude: " + ", ".join("shape %d %.1f %%" % (m, 100*v) for m, v in err.items()) + ".")
    C["sim_check"] = err
    clock()

# =====================================================================================================================
def part_e():
    part("PART E.  The tension the ring lacks")
    d0 = r28.ring_of(); df = r28.ring_of(quadratic="fixed"); edge = MU_RED*U_REL**2
    v0 = math.sqrt(GM/a); vcm = (MU_C*(-V_C) - MU_S*V_S)/MT; dL = MT*LR*(v0 - vcm); days = 361.9
    head("E1. What would close the gap, and what each costs  [from a formula ; the sizing is the book's own quadratic in ring_altitude.py, called with arguments]")
    P("""  The ring has %.1f GN.  The edge of the test, (m_cable m_casing / (m_cable + m_casing)) v2, is %.1f GN.  The %.1f GN between them is the rise from 527 km to 700 km:
  the ring carries the angular momentum of the orbit it was built on, and that is short of a free orbit's at 700 km by %.1f m/s on every kilogram (round 29, 2.6)."""
      % (T0/1e9, edge/1e9, (edge - T0)/1e9, v0 - vcm))
    # (1) the same cable with the momentum made up from outside
    vc1 = (MT*v0 + MU_S*V_S)/MU_C; T1 = r29.steady(v_c=vc1)[2]; s1 = T1/R.CABLE_AREA; rb1 = a/(1 + s1/R.E_CNT)
    isp = ((10100.0, 17.0*0.9, "THOR Drive, high thrust, 2 kV"), (32000.0, 6.3*0.9, "THOR Drive, tube mode, 20 kV"))
    P("""
  1. Angular momentum from outside during the spin-up, the cable as it is.
     The ring is given the %.1f m/s it lacks: an impulse along the ring of %.2e N s in all, which is %.1f MN for the %.0f days of the deployment, %.2f N on each meter.
     The cable then runs at %.1f m/s in place of %.0f, and its tension is %.1f GN: the edge, not past it.  The same cable is at %.1f GPa in place of 12.5, a factor of
     %.2f under its 25 GPa in place of 2.0, and it stretches %.2f %% in place of 2.5 %%, so the ring would have to be built %.0f km lower to end at 700 km (at %.0f km).
     By thrusters on the casing [figures of round 27b's table, from the THOR Drive manuscript ; none is simulated or measured]:"""
      % (v0 - vcm, dL, dL/(days*86400)/1e6, days, dL/(days*86400)/LR, vc1, -V_C, T1/1e9, s1/1e9, 25e9/s1, 100*s1/R.E_CNT, (R.R_BUILD - rb1)/1e3, (rb1 - R.R_EARTH_EQ)/1e3))
    for i_, npmw, nm in isp:
        P("        %-30s %.0f t of propellant ; %.0f GW for the %.0f days (the deployment's own LIMs draw %.0f GW at the most)." % (nm + ":", dL/(i_*9.80665)/1e3, dL/(days*86400)/npmw/1e3, days, 88946*12e6/1e9))
    P("     By lines to the ground that carry load along the ring during the spin-up: %.1f MN is %.1f %% of what the 3,558 reaction lines are built to take along the ring." % (dL/(days*86400)/1e6, 100*dL/(days*86400)/(3557.9*244.5e3)))
    P("        [AGAINST PAUL'S RULING: the ring is not attached to the Earth before the deployment ends.  Listed, not designed.]")
    P("""
  2. A ring that ends at the radius it was built at.
     This is the October 2026 quadratic of ring_altitude.py.  It sits on the edge for every stress, casing, hardware, altitude and direction (round 28, C2).
     Cable %.0f kg/m in place of %.0f (%+.0f %%), at %.0f m/s, tension %.1f GN.  Ring mass %.2f Gt in place of %.2f.  Deployment energy %.1f EJ in place of %.1f.
     The catch is the cable's stretch.  A cable under %.1f GPa is %.1f %% longer than at rest.  If the radius is not to rise, the cable has to be made that much longer on
     the way: paid out or spliced in under load, %.0f km of it, or put in already stretched.  The book's cable rises because it stretches.  [not designed ; how is not known here]"""
      % (df["m_cable"], d0["m_cable"], 100*(df["m_cable"]/d0["m_cable"] - 1), df["v_cable"], df["tension"]/1e9, df["M_ring"]/1e12, d0["M_ring"]/1e12, df["E_deploy"]/1e18, d0["E_deploy"]/1e18,
         df["sigma"]/1e9, 100*df["sigma"]/df["E"], df["sigma"]/df["E"]*LR/1e3))
    P("""
  3. A different cable.
     A stiffer material brings the ring toward the edge and never past it (round 28, C1): margin %.3f at 500 GPa, %.3f at 1,000 GPa, %.3f at 2,000 GPa.
     A lower stress does not help: margin %.3f at 5 GPa, %.3f at 12.5, %.3f at 25.  Nor does a lighter casing, resized: %.3f at 3,000 kg/m.
     Past the edge takes more than a free orbit's momentum, and only the outside can give that (item 1, with more of it)."""
      % (d0["ratio"], r28.ring_of(E=1000e9)["ratio"], r28.ring_of(E=2000e9)["ratio"], r28.ring_of(sigma=5e9)["ratio"], d0["ratio"], r28.ring_of(sigma=25e9)["ratio"], r28.ring_of(m_load=3000.0)["ratio"]))
    E = dict(edge=edge, dL=dL, thrust=dL/(days*86400), T1=T1, sigma1=s1, october=dict(m_cable=df["m_cable"], T=df["tension"], M=df["M_ring"], E=df["E_deploy"]))

    head("E2. What more tension buys, alone and with Parts A and B  [LIN]")
    ns = r28.ring_models(df); eic = df["E"]*df["area"]**2/12; kw = dict(ns=ns, mu_s=df["m_load"], ei_c=eic)
    th_o = {m: static_threshold(m, **kw) for m in range(1, 6)}
    msl = (1, 2, 5, 8, 16, 64, 250, 1000, 4000, 16000, 64000)
    def cmb(m, th):
        if m <= N_TIE: return dict(kb=KB_TIE, cb=CB_TIE, kv=HOLD_F*th[m], dv=HOLD_F*th[m]*HOLD_TD)
        if m <= N_LINE_REACH: return dict(kv=KV_PLACE, dv=CV_PLACE)
        h = r28.hold_of(m/ns["a"]); return dict(ka=r28.KA*h, ca=r28.CA*h, eta=r28.eta_of(m/ns["a"]))
    P("  e-fold time of the fastest growth, by shape.  'The ring on the edge' is the October 2026 ring of item 2.")
    P("  " + "the ring, and what holds it".ljust(72) + " | " + " | ".join(("%d" % m).rjust(8) for m in msl))
    E2 = {}
    def rowp(nm, fn):
        g = [fn(m) for m in msl]; E2[nm] = g; P("  %-72s | " % nm + " | ".join(tfmt(x).rjust(8) for x in g))
    rowp("the book's ring, the book's bearing (gap held, 1e7 N/m2)", lambda m: lin_rate(m, book_cfg))
    rowp("the ring on the edge, the same bearing", lambda m: lin_rate(m, book_cfg, **kw))
    rowp("the ring on the edge, the gap held rigidly (1e13 N/m2)", lambda m: lin_rate(m, lambda m_: dict(kb=1e13), **kw))
    rowp("the book's ring, lines for shapes 1 to 5, the book's bearing above", lambda m: lin_rate(m, lambda m_: combo(m_) if m_ <= N_TIE else book_cfg(m_)))
    rowp("the ring on the edge, lines for 1 to 5, the same bearing above", lambda m: lin_rate(m, lambda m_: cmb(m_, th_o) if m_ <= N_TIE else book_cfg(m_), **kw))
    rowp("the book's ring, the combination of Parts A and B", lambda m: lin_rate(m, combo))
    rowp("the ring on the edge, the combination of Parts A and B", lambda m: lin_rate(m, lambda m_: cmb(m_, th_o), **kw))
    P("""  The lines' thresholds for shapes 1 to 5 on the edge: %s MN/m, against %s MN/m for the book's ring.  More tension does not lower what the lines have to do:
  the thresholds follow (m v2 - T), which for the heavier cable is larger.
  What more tension buys: with the gap held rigidly, the growth of the shapes shorter than about 10 km stops, and the growth of the longer ones slows from seconds to
  about 9 minutes.  With a real bearing, which gives, the short shapes grow in seconds again (round 28, C3).  With the combination of Parts A and B nothing grows on either
  ring, and the tension is not what does it: where the gap is free the tie that makes the growth is gone, and where the lines hold they hold the same.
  So more tension is not a cure by itself and adds little to the others.  What it would give is time: if the bearing's law fails and the gap is held again, the long
  and middle shapes grow in minutes and not seconds, where the bearing is stiff enough.  That is worth something as a fallback and costs a fifth more cable."""
      % (", ".join("%.0f" % (th_o[m]*ns["LR"]/1e6) for m in range(1, 6)), ", ".join("%.0f" % (TH[m]*LR/1e6) for m in range(1, 6))))
    E["E2"] = E2; OUT["E"] = E

# =====================================================================================================================
# The design launch (Chapter 10): 5,000 t of spacecraft on a 5,250 t sled, 83.3 MN of thrust up to the power limit of 416 GW, release at 30 km/s over the casing, and
# then the empty sled braked at the same power.  Speeds are over the casing, eastward.
class Launch:
    def __init__(self):
        m = M_CRAFT + M_SLED; self.a1 = F_THRUST/m; self.v1 = P_LAUNCH/F_THRUST; self.t1 = self.v1/self.a1; self.s1 = self.v1**2/(2*self.a1); self.pm = P_LAUNCH/m
        self.tr = self.t1 + (V_END**2 - self.v1**2)/(2*self.pm); self.sr = self.s1 + (V_END**3 - self.v1**3)/(3*self.pm)
        self.pb = P_LAUNCH/M_SLED; self.ab = F_THRUST/M_SLED; self.tb = self.tr + (V_END**2 - self.v1**2)/(2*self.pb); self.sb = self.sr + (V_END**3 - self.v1**3)/(3*self.pb)
        self.te = self.tb + self.v1/self.ab; self.se = self.sb + self.v1**2/(2*self.ab)
    def state(self, t):
        """speed over the casing, distance along it, the push along the ring on the sled (N, eastward positive), and whether the spacecraft is still on."""
        if t <= 0: return 0.0, 0.0, 0.0, True
        if t < self.t1: return self.a1*t, 0.5*self.a1*t*t, F_THRUST, True
        if t < self.tr:
            v = math.sqrt(self.v1**2 + 2*self.pm*(t - self.t1)); return v, self.s1 + (v**3 - self.v1**3)/(3*self.pm), P_LAUNCH/v, True
        if t < self.tb:
            v = math.sqrt(max(V_END**2 - 2*self.pb*(t - self.tr), self.v1**2)); return v, self.sr + (V_END**3 - v**3)/(3*self.pb), -P_LAUNCH/v, False
        if t < self.te:
            v = self.v1 - self.ab*(t - self.tb); return v, self.sb + (self.v1**2 - v**2)/(2*self.ab), -F_THRUST, False
        return 0.0, self.se, 0.0, False
    def loads(self, t):
        """the push outward on the casing from the sled and from the spacecraft (N ; negative while they are slower than orbital speed and press down), the push along
        the ring on the casing (N, eastward), and the sled's angle around the ring against the stars."""
        v, s, thrust, on = self.state(t); an = (V_S + v)**2/a - G_A
        if t <= 0 or t >= self.te: return 0.0, 0.0, 0.0, OM_S*t + s/a      # before the launch the sled waits at its station, and after it is parked: standing loads, left out
        return M_SLED*an, (M_CRAFT*an if on else 0.0), -thrust, OM_S*t + s/a
LAUNCH = Launch()
def launch_force(ms, t, route, thrust=False, scale=1.0, sinc=True):
    """The launch's loads at time t as amplitudes of the shapes ms, in the three outside-force columns (outward on the casing, eastward on the casing, outward on the cable).
    route[i] = 0: the load of shape ms[i] is put on the casing (the gap is held there, so it reaches the cable through the bearing) ; 2: it is put on the cable, which is what
    the compensation tracks do where the gap is free (they pass the sled's push to the cable and leave the casing where it is)."""
    ps, pc, fx, ph = LAUNCH.loads(t); c = np.where(ms == 0, 1.0, 2.0)/LR; x1 = ms*L_SLED/(2*a); x2 = ms*L_CRAFT/(2*a)
    s1 = np.where(x1 > 0, np.sin(x1)/np.where(x1 > 0, x1, 1), 1.0) if sinc else 1.0; s2 = np.where(x2 > 0, np.sin(x2)/np.where(x2 > 0, x2, 1), 1.0) if sinc else 1.0
    e = np.exp(-1j*ms*ph); q = scale*c*(ps*s1 + pc*s2)*e; out = np.zeros((len(ms), 3), complex)
    out[route == 0, 0] = q[route == 0]; out[route == 2, 2] = q[route == 2]
    if thrust: out[:, 1] = scale*c*fx*s1*e
    return out
BANDS = ((0, 0), (1, 5), (6, 25), (26, 100), (101, 250), (251, 1000))
def synth(X, ms, nphi=4096):
    """The largest value around the ring of the field whose shape amplitudes are X."""
    spec = np.zeros(nphi, complex); spec[ms] = X; return float(np.abs((np.fft.ifft(spec)*nphi).real).max())
def run_launch(cfg, T_end, tau_l=0.0, wf_l=0.0, mmax=1000, thrust=False, out_every=20.0, stop_force=None, t0=0.0, book=False, scale=1.0):
    """[MODAL] the design launch on the ring with the holds of cfg.  Returns the times and, for each band of shapes, the largest move of the cable outward or inward
    around the ring, the largest change of the gap, the largest force across the gap from the spring, and the lines' largest pull."""
    groups = [(0, 5, 1.0), (6, 100, 0.5), (101, 400, 0.15), (401, 1000, 0.06)]; sims = []          # the step is set so that a shape's load turns by a quarter radian at the most in a step
    for lo, hi, dt in groups:
        if lo > mmax: continue
        ms = np.arange(lo, min(hi, mmax) + 1); A, ch, Bf = ring_system(ms, cfg, tau_l=(tau_l if hi <= 5 else 0.0), wf_l=(wf_l if hi <= 5 else 0.0))
        route = np.array([0 if cfg(int(m)).get("kb", 0.0) > 0 else 2 for m in ms]); kbv = np.array([cfg(int(m)).get("kb", 0.0) for m in ms]); kvv = np.array([cfg(int(m)).get("kv", 0.0) for m in ms])
        sims.append(dict(ms=ms, S=Modal(ms, A, ch, Bf, dt, phase_rate=ms*OM_S), route=route, dt=dt, kb=kbv, kv=kvv, f=None))
    nout = int(round(T_end/out_every)); ts = []; rec = {b: dict(uc=[], gap=[], us=[]) for b in BANDS}; force = []; pull = []; u0 = []; stopped = None
    allm = np.concatenate([g["ms"] for g in sims])
    for k in range(nout + 1):
        t = t0 + k*out_every
        Z = np.concatenate([g["S"].z[:, :8] for g in sims]); ts.append(t)
        for b in BANDS:
            sel = (allm >= b[0]) & (allm <= b[1])
            if not sel.any(): continue
            rec[b]["uc"].append(synth(Z[sel, 0], allm[sel])); rec[b]["gap"].append(synth(Z[sel, 2] - Z[sel, 0], allm[sel])); rec[b]["us"].append(synth(Z[sel, 2], allm[sel]))
        kb_all = np.concatenate([g["kb"] for g in sims]); kv_all = np.concatenate([g["kv"] for g in sims])
        force.append(synth(kb_all*(Z[:, 0] - Z[:, 2]), allm)); tied = (allm >= 1) & (allm <= N_TIE)
        pull.append(synth((kv_all*(Z[:, 2] + HOLD_TD*(Z[:, 6] + 1j*allm*OM_S*Z[:, 2])))[tied], allm[tied]) if tied.any() and kv_all[tied].any() else 0.0); u0.append(float(Z[0, 0].real))
        if stop_force and force[-1] > stop_force: stopped = t; break
        if k == nout: break
        for g in sims:
            S = g["S"]; n = int(round(out_every/g["dt"])); f0 = launch_force(g["ms"], S.t + t0, g["route"], thrust, scale)
            for i in range(n):
                f1 = launch_force(g["ms"], S.t + t0 + g["dt"], g["route"], thrust, scale); S.step(f0, f1); f0 = f1
    return dict(t=np.array(ts), rec={b: {k_: np.array(v) for k_, v in d.items()} for b, d in rec.items()}, force=np.array(force), pull=np.array(pull), u0=np.array(u0), stopped=stopped, sims=sims)
def band_name(b): return "the even swelling" if b == (0, 0) else "shapes %d to %d" % b
def part_d():
    part("PART D.  The mass driver: the design launch on the ring")
    L = LAUNCH
    head("D0. The launch and its loads  [from the book's figures]")
    P("""  A 5,000 t spacecraft on a 5,250 t sled 10 km long.  Thrust %.1f MN to %.0f m/s (%.0f s), then %.0f GW to 30 km/s over the casing: release at %.0f s (%.0f min) after
  %.0f km (%.1f laps).  The book: 190 minutes and 5.0 laps.  Then the empty sled is braked at the same power, %.0f min more, and stops %.0f km (%.1f laps) from its start.
  The push on the casing along the radius is (mass) x ((speed in space)^2 / radius - g): downward while the sled is slower than orbital speed, upward after.
     at rest:    sled %+.0f MN, spacecraft %+.0f MN            at 5 km/s:  %+.0f and %+.0f MN            at 6,988 m/s: zero
     at 10 km/s: %+.0f and %+.0f MN                             at 20 km/s: %+.0f and %+.0f MN         at 30 km/s: %+.0f and %+.0f MN (the book: 65 kN/m x 10 km, and 6,245 kN/m x 100 m)
  For scale: the casing's whole weight on the cable is %.2e N.  The push at 30 km/s, taken as spread around the ring, is %.1f N on each meter, %.3f %% of the casing's weight.
  The push along the ring (the motor's reaction, 83.3 MN at the most) goes to the ground through the force spreader cable and the reaction lines (Section 11.6) and is left
  out, except in the last run of D2.  [ASSUMED]"""
      % (F_THRUST/1e6, L.v1, L.t1, P_LAUNCH/1e9, L.tr, L.tr/60, L.sr/1e3, L.sr/LR, (L.te - L.tr)/60, L.se/1e3, L.se/LR,
         *[x/1e6 for v in (0.0, 5000.0) for x in (M_SLED*((V_S + v)**2/a - G_A), M_CRAFT*((V_S + v)**2/a - G_A))],
         *[x/1e6 for v in (10000.0, 20000.0, 30000.0) for x in (M_SLED*((V_S + v)**2/a - G_A), M_CRAFT*((V_S + v)**2/a - G_A))],
         P0*LR, (M_SLED + M_CRAFT)*((V_S + V_END)**2/a - G_A)/LR, 100*(M_SLED + M_CRAFT)*((V_S + V_END)**2/a - G_A)/LR/P0))
    D = dict(t_release=L.tr, t_end=L.te, laps=L.sr/LR)

    head("D1. A check of MODAL against SIM with a load that moves  [simulated, two ways]")
    N = 199; mc = 16
    def ext(s):
        ps, pc, fx, ph = L.loads(s.t); th = s.th0 + OM_S*s.t - ph; f = np.ones(s.N)
        for m in range(1, mc + 1): f += 2*np.cos(m*th)
        return (ps + pc)/s.N*f, np.zeros(s.N)
    S = Sim30(N, 1e3, ea_s=EA_S0, mcut=mc, dt=0.5, ext=ext); ms_ = (1, 2, 3, 4, 6, 8, 12, 16); ts, X, _ = S.run(900.0, 300.0, ms_=ms_)
    mm = np.array(ms_); A, ch, Bf = ring_system(mm, lambda m: dict(kb=1e3)); M_ = Modal(mm, A, ch, Bf, 0.5); lin = {m: [] for m in ms_}; rt = np.zeros(len(mm), int)
    def ff(t):
        ps, pc, fx, ph = L.loads(t); out = np.zeros((len(mm), 3), complex); out[:, 0] = 2*(ps + pc)/LR*np.exp(-1j*mm*ph); return out
    for i in range(int(900/0.5) + 1):
        if i % 600 == 0:
            for j, m in enumerate(ms_): lin[m].append(samp(m, M_.z[j, :4]))
        M_.step(ff(M_.t), ff(M_.t + 0.5))
    err = {m: float(np.abs(np.array([samp(m, x) for x in X[m]]) - np.array(lin[m])).max()/max(lin[m])) for m in ms_}
    P("  The first 15 minutes of the launch (the sled reaches %.0f m/s and has gone %.0f km), the gap held at every shape (spring 1e3 N/m2), no other hold.  SIM with 199 masses carries" % (L.state(900.0)[0], L.state(900.0)[1]/1e3))
    P("  shapes up to 16, so both models are given the load's shapes up to 16 and no more.  The casing's amplitude after 15 minutes, in meters:")
    P("     " + " ; ".join("shape %d: SIM %.3f, MODAL %.3f" % (m, samp(m, X[m][-1]), lin[m][-1]) for m in ms_))
    P("     Largest difference over the run, as a share of the largest amplitude: " + ", ".join("shape %d %.1f %%" % (m, 100*v) for m, v in err.items()) + ".")
    P("     (A load set on one lumped mass alone does not work in SIM: its bearing carries only the smooth shapes, and the one mass sinks by kilometers.  The load has to be spread.)")
    D["check"] = err
    clock()

    head("D2. The launch with the holds in place  [MODAL, shapes 0 to 1,000: wavelengths of 44 km and longer]")
    P("""  The holds are the combination of Parts A and B, with the lines worked from the ring:
     shapes 1 to 5:      the gap held ; the lines hold the casing (2 x threshold, damping term 100 s, filter 0.1 rad/s)
     shapes 6 to 100:    the gap free ; the lines hold the casing to its place (10.8 N/m2, 504 N s/m2)
     shapes 101 to 1,000: the gap free ; round 28's law through the compensation tracks
     the even swelling:  the gap held, nothing else
  Where the gap is held the sled's push is put on the casing and reaches the cable through the bearing.  Where the gap is free the compensation tracks are taken to pass the
  push to the cable as it comes (the book's scheme, Section 7.7), so that the casing stays in its place and the cable moves under it.  [ASSUMED]
  Printed for each band of shapes: the largest move of the cable around the ring from where it was, and, where the gap is free, the largest change of the gap.
  With the casing held to a fixed place the two are the same thing: what the cable does, the gap has to take.""")
    Tend = L.te + 3600.0; cfgK = lambda m: combo(m, lines="ring")
    rK = run_launch(cfgK, Tend, wf_l=HOLD_WF); tK = rK["t"]
    marks = [(600.0, "10 min"), (L.t1 + 1800, "40 min"), (0.5*L.tr, "95 min"), (L.tr - 1200, "20 min before release"), (L.tr - 20, "at release"), (L.tr + 1200, "20 min after release"), (L.te, "sled stopped"), (Tend, "an hour after")]
    P("  when                    | sled's speed | even swelling | " + " | ".join(band_name(b).rjust(17) for b in BANDS[1:]) + " | lines' pull, shapes 1 to 5")
    for tm, nm in marks:
        i = int(np.argmin(np.abs(tK - tm))); v = L.state(tK[i])[0]
        P("  %-23s | %7.0f m/s  | %10.2f m  | " % (nm, v, rK["u0"][i]) + " | ".join(("%14.3f m" % rK["rec"][b]["uc"][i]).rjust(17) for b in BANDS[1:]) + " | %8.2f N/m" % rK["pull"][i])
    P("  the largest in the run  |              | %10.2f m  | " % np.abs(rK["u0"]).max() + " | ".join(("%14.3f m" % rK["rec"][b]["uc"].max()).rjust(17) for b in BANDS[1:]) + " | %8.2f N/m" % rK["pull"].max())
    P("  the gap's largest change|              | %10.4f m  | " % rK["rec"][(0, 0)]["gap"].max() + " | ".join(("%14.3f m" % rK["rec"][b]["gap"].max()).rjust(17) for b in BANDS[1:]))
    P("  the casing's largest move|             | %10.2f m  | " % rK["rec"][(0, 0)]["us"].max() + " | ".join(("%14.3f m" % rK["rec"][b]["us"].max()).rjust(17) for b in BANDS[1:]))
    free = [b for b in BANDS if b[0] > N_TIE]; gfree = sum(rK["rec"][b]["gap"].max() for b in free)
    iend = int(np.argmin(np.abs(tK - L.te))); left = {b: (float(rK["rec"][b]["uc"][iend:].max()), float(rK["rec"][b]["uc"][-10:].max())) for b in BANDS[1:]}
    P("""  Reading it.
  - The whole ring swells and shrinks: the even part of the launch's push moves it %.1f m at the most.  Shapes 1 to 5 move %.1f m.  The casing goes with the cable there,
    the gap does not change, and the lines pull with up to %.1f N/m, which is %.0f kN at a line with 3,558 lines.
  - Where the gap is free the cable moves under a casing that is held in its place, and the gap has to take it: %.1f m in shapes 6 to 25, %.2f m in shapes 26 to 100,
    %.2f m in shapes 101 to 250 and %.3f m in shapes 251 to 1,000 (there the riding damper moves the casing as well).  The gap is 0.1 m.  So a casing held to a fixed
    place does not survive a launch, in any shape that was modeled.  The cable's path is turned at the sled (A3), the turn is carried around the ring, and the casing has to go with it.
  - What is left after the launch, with the sled stopped: the cable still moves by %s in the bands from shapes 1-5 to 251-1,000, and an
    hour later by %s.  The lines take shapes 1 to 5 down slowly.  Shapes 6 to 212 have no damper in this combination and keep what the launch gave them.
    The riding damper of round 28's law acts from 213 waves (209 km) down."""
      % (np.abs(rK["u0"]).max(), rK["rec"][(1, 5)]["uc"].max(), rK["pull"].max(), rK["pull"].max()*LR/3557.9/1e3, rK["rec"][(6, 25)]["gap"].max(), rK["rec"][(26, 100)]["gap"].max(),
         rK["rec"][(101, 250)]["gap"].max(), rK["rec"][(251, 1000)]["gap"].max(), ", ".join("%.2f m" % left[b][0] for b in BANDS[1:]), ", ".join("%.2f m" % left[b][1] for b in BANDS[1:])))
    D["K"] = dict(t=tK, u0=rK["u0"], pull=rK["pull"], bands={"%d-%d" % b: {k: v for k, v in rK["rec"][b].items()} for b in BANDS}, left={"%d-%d" % b: v for b, v in left.items()})
    clock()
    # how fast the casing's place would have to be moved, and what a plan that is a little wrong leaves
    rates = {}
    for b in free:
        g = rK["rec"][b]["gap"]; rates[b] = float(np.abs(np.diff(g)).max()/20.0)
    P("""  The way out that the book already has is the plan: the sled's place, speed and mass are known, so the cable's path is known ahead, and the casing's place can be
  commanded along it.  The force for that is small (the casing weighs 12 t a meter and the path moves by meters in minutes).  What it costs is knowledge:
     - the plan has to cover the whole ring, not the 2,250 m around the spacecraft, and the whole launch, the braking and the hours after ;
     - what the plan gets wrong stays in the gap.  The cable moves %.1f m in all in the shapes whose gap is free, so a plan that is right to 1 part in 100 leaves about
       %.0f mm in the gap, and one that is right to 1 in 1,000 leaves %.0f mm ;  [from the run above, scaled: the equations are linear]
     - the largest speed at which a band's part of the gap changes, taken every 20 s: %s."""
      % (gfree, 1e3*gfree/100, 1e3*gfree/1000, " ; ".join("%s %.3f m/s" % (band_name(b), rates[b]) for b in free)))
    D["plan"] = dict(total=gfree, rates={"%d-%d" % b: v for b, v in rates.items()})
    # variants
    P("\n  [swept] The same launch with other holds, shapes 0 to 250.  The largest move of the cable in each band, in meters, and the lines' largest pull:")
    VB = BANDS[1:5]
    P("  " + "holds".ljust(80) + " | even | " + " | ".join(("%d-%d" % b).rjust(9) for b in VB) + " | pull N/m")
    var = {}
    def vrow(nm, r):
        var[nm] = dict(u0=float(np.abs(r["u0"]).max()), bands={"%d-%d" % b: float(r["rec"][b]["uc"].max()) for b in VB}, pull=float(r["pull"].max()))
        P("  %-80s | %4.1f | " % (nm, np.abs(r["u0"]).max()) + " | ".join(("%.3f" % r["rec"][b]["uc"].max()).rjust(9) for b in VB) + " | %7.2f" % r["pull"].max())
    vrow("as above (lines worked from the ring)", rK)
    vrow("lines worked from the ground (41 s) for shapes 1 to 5 ; round 28's law from 6 up", run_launch(lambda m: combo(m, lines="ground"), Tend, tau_l=TAU_GROUND, wf_l=HOLD_WF, mmax=250))
    vrow("the lines' hold at 3 x threshold in place of 2", run_launch(lambda m: combo(m, lines="ring", f=3.0), Tend, wf_l=HOLD_WF, mmax=250))
    vrow("the gap held up to shape 8 in place of 5 (lines at 2 x threshold there too)", run_launch(lambda m: combo(m, lines="ring", tie=8), Tend, wf_l=HOLD_WF, mmax=250))
    vrow("the motor's push along the ring put on the casing under the sled as well", run_launch(cfgK, Tend, wf_l=HOLD_WF, thrust=True, mmax=250))
    vrow("a launch of a tenth of the mass (500 t on a 525 t sled, the same speeds)", run_launch(cfgK, Tend, wf_l=HOLD_WF, scale=0.1, mmax=250))
    P("  The moves scale with the mass launched.  They do not depend much on which hold is used: they are the cable's own answer to the push.")
    D["variants"] = var
    clock()

    head("D3. The launch without the control, for the time the ring takes to go wrong  [MODAL, shapes 0 to 1,000]")
    P("""  The book's bearing: the gap held at every shape (spring %.0e N/m2), no lines, no law.  Every shape grows (round 28, A4: 16.5 min at shape 1, 93 s at 64, 6.0 s at 1,000).
  The launch starts from a ring at rest in its balance and is itself the disturbance.  'Goes wrong' is taken as the moment the force the bearing has to give to keep the
  casing with the cable first differs from the casing's weight by a set amount anywhere on the ring.  [ASSUMED measures: a tenth of the weight, the whole weight, the
  compensation tracks' rating]""" % KB_TIE)
    D3 = {}
    P("  shapes in the model | force passes %.1f kN/m (a tenth of the weight) | %.0f kN/m (the weight) | %.0f kN/m (the rating) | the ring's largest departure from its circle then"
      % (P0/1e4, P0/1e3, F_COMP_RATED/1e3))
    for mmax in (100, 400, 1000):
        r_ = run_launch(book_cfg, 1800.0, mmax=mmax, out_every=1.0, stop_force=F_COMP_RATED); tt = r_["t"]; ff_ = r_["force"]
        def first(x):
            i = np.where(ff_ > x)[0]; return (tt[i[0]] if len(i) else None)
        t1_, t2_, t3_ = first(P0/10), first(P0), first(F_COMP_RATED); dep = sum(r_["rec"][b]["uc"][-1] for b in BANDS[1:] if len(r_["rec"][b]["uc"]))
        D3[mmax] = dict(t=(t1_, t2_, t3_), dep=dep)
        P("  0 to %-5d          | %s | %s | %s | %.1f m" % (mmax, *[("%6.0f s" % x).rjust(12) if x is not None else "not in 30 min" for x in (t1_, t2_, t3_)], dep))
    P("""  The more shapes the model carries, the sooner it goes wrong, because the shorter shapes grow faster.  With shapes down to 44 km it is well under a minute after
  the sled starts to move.  The shapes shorter than 44 km are not in this run.  By round 28 they grow in 1.4 s at 11 km and 0.26 s at 2.8 km, down to the bearing's
  own cut-off, so the real figure is shorter still and is set by the bearing, not by the launch.  A ring that is not launching goes the same way from any disturbance.
  A3 follows the same thing on a straight strip near the sled, down to wavelengths of 50 m.""")
    D["D3"] = {str(k): v for k, v in D3.items()}
    OUT["D"] = D
    clock()

# =====================================================================================================================
# FLAT-T: round 29's two equations of Part 1 on a straight strip, with bending and a spring across the gap, stepped in time by MODAL's method.
#   x is eastward.  The cable passes the casing westward at U:   m_c (d/dt - U d/dx)^2 y_c = T y_c'' - EI_c y_c'''' - F + f_c
#   the casing:                                                   m_s y_s_tt = - EI_s y_s'''' + F + f_s
#   F = k_b (y_c - y_s) - k_a y_s - c_a y_s_t  (the bearing's spring, and a soft hold of the casing to its place where one is set)
class Strip:
    def __init__(self, Ls=409.6e3, N=8192, kb=0.0, ka=0.0, ca=0.0, dt=2.5e-4):
        self.Ls = Ls; self.N = N; self.x = np.arange(N)*Ls/N; self.k = 2*np.pi*np.fft.rfftfreq(N, Ls/N); k = self.k; n = len(k); A = np.zeros((n, 4, 4), complex)
        A[:, 0, 2] = 1; A[:, 1, 3] = 1
        A[:, 2, 0] = U_REL**2*k*k - (T0*k*k + EI_C0*k**4 + kb)/MU_C; A[:, 2, 1] = (kb + ka)/MU_C; A[:, 2, 2] = 2j*U_REL*k; A[:, 2, 3] = ca/MU_C
        A[:, 3, 0] = kb/MU_S; A[:, 3, 1] = -(EI_S0*k**4 + kb + ka)/MU_S; A[:, 3, 3] = -ca/MU_S
        Bf = np.zeros((n, 4, 2), complex); Bf[:, 2, 0] = 1/MU_C; Bf[:, 3, 1] = 1/MU_S
        self.S = Modal(np.arange(n), A, [], Bf, dt); self.dt = dt
    def box(self, L, xc):
        """Fourier amplitudes of a load of 1 N in all spread evenly over the length L centered at xc (for irfft with N points)."""
        x = self.k*L/2; s = np.where(x > 0, np.sin(x)/np.where(x > 0, x, 1), 1.0); return self.N/self.Ls*s*np.exp(-1j*self.k*xc)
    def field(self, i): return np.fft.irfft(self.S.z[:, i], self.N)
def near_field(V, kb, comp, ka=0.0, ca=0.0, T=None, zone_s=0.075, probe=True):
    """[FLAT-T] the sled passing at speed V over the casing.  comp: the compensation tracks pass the sled's own push to the cable along the sled and spread the spacecraft's
    over a zone zone_s seconds long centered on it (the book's 2,250 m at 30 km/s).  Returns the gap's change on the way and behind, and the cable's slope behind."""
    an = (V_S + V)**2/a - G_A; Ps = M_SLED*an; Pc = M_CRAFT*an; Lz = max(zone_s*V, L_CRAFT); dt = min(2.5e-4*30000.0/max(V, 1.0), 2.0e-3)
    T = T or max(2.0, 2.2*L_SLED/V + 0.5); St = Strip(kb=kb, ka=ka, ca=ca, dt=dt); x0 = 60e3; ramp = 0.15*T
    def f(t):
        xc = x0 + V*t; g = min(t/ramp, 1.0); qs = Ps*St.box(L_SLED, xc); qc = Pc*St.box(L_CRAFT, xc); out = np.zeros((len(St.k), 2), complex)
        if comp:
            cp = qs + Pc*St.box(Lz, xc); out[:, 0] = g*cp; out[:, 1] = g*(qs + qc - cp)
        else: out[:, 1] = g*(qs + qc)
        return out
    n = int(round(T/dt)); rec = []; f0 = f(0.0); gmax_on = 0.0; smax = 0.0; hist = []
    for i in range(n):
        f1 = f((i + 1)*dt); St.S.step(f0, f1); f0 = f1
        if i % max(1, n//400) == 0 and (i + 1)*dt > ramp:
            xc = x0 + V*(i + 1)*dt; yc = St.field(0); ys = St.field(1); xi = St.x - xc; on = np.abs(xi) < max(L_SLED/2, Lz/2) + 200.0; gp = yc - ys
            gmax_on = max(gmax_on, float(np.abs(gp[on]).max())); smax = max(smax, float(np.abs(ys[on]).max()))
            behind = (xi < -L_SLED/2 - 500.0) & (xi > -L_SLED/2 - 30e3); hist.append(((i + 1)*dt, float(np.abs(gp[behind]).max()) if behind.any() else 0.0))
    xc = x0 + V*T; yc = St.field(0); ys = St.field(1); xi = St.x - xc
    def at(d): j = int(np.argmin(np.abs(xi - d))); return float(yc[j]), float(ys[j])
    j1 = int(np.argmin(np.abs(xi + L_SLED/2 + 2e3))); j2 = int(np.argmin(np.abs(xi + L_SLED/2 + 6e3))); slope = (yc[j1] - yc[j2])/(St.x[j1] - St.x[j2])
    return dict(P=Ps + Pc, Lz=Lz, gap_on=gmax_on, casing_on=smax, slope=float(slope), hist=hist, prof={d: at(d) for d in (2000.0, 0.0, -L_SLED/2, -L_SLED/2 - 5e3, -L_SLED/2 - 20e3)}, T=T)
def part_a():
    part("PART A.  The compensation tracks as a travelling actuator")
    head("A0. What the tracks are rated for, and the law they are asked to carry")
    P("""  [BOOK, Chapter 7] Two load compensation tracks pull the casing up and two lift compensation tracks pull it down.  Each track is rated at 287 kN/m, so each pair can give
  %.0f kN/m, and the design launch uses %.0f kN/m at 30 km/s.  The coils are 25 m long, the current comes up in 10 ms, and the leads are sized for pulses.
  The law is round 28's (its B2, row 5), as round 29 restated it (its cure A):
     F = - k_a (the casing's move outward from its place) - c_a (its rate) + eta (the cable's sideways rate as seen riding on the cable)
  with k_a = %.1f N/m2, c_a = %.0f N s/m2, eta = %.0e N s x (wavenumber)^2 between %.1f km and %.0f km, the whole law fading for waves shorter than %.1f km, and nothing
  left on the gap.  F pushes the casing outward and the cable inward.  A pair of tracks that can only pull gives a force of either sign by one pair easing and the other pulling."""
      % (F_COMP_RATED/1e3, F_COMP_LAUNCH/1e3, r28.KA, r28.CA, r28.ETA2, 2*math.pi/r28.K_HI/1e3, 2*math.pi/r28.K_LO/1e3, 2*math.pi/r28.K_HI/1e3))

    head("A1. Does the law steady the ring, with a delay, and with the casing's joints locked and free?  [LIN roots ; then MODAL with the true delay]")
    msl = (6, 16, 64, 100, 250, 1000, 2500, 4000, 7000, 16000, 64000, 250000)
    P("  e-fold time of the fastest growth, by shape ('none' = nothing grows).  The delay in the roots is in its Pade form.")
    P("  " + "the law, with".ljust(74) + " | " + " | ".join(("%d" % m).rjust(8) for m in msl))
    A1 = {}
    def rowp(nm, **kw):
        g = [lin_rate(m, law_cfg, **kw) for m in msl]; A1[nm] = g; P("  %-74s | " % nm + " | ".join(tfmt(x).rjust(8) for x in g))
    rowp("joints locked (%.2e N), no delay" % EA_S0)
    rowp("joints locked, 10 ms (a coil's rise)", tau_b=0.010)
    rowp("joints locked, 30 ms", tau_b=0.030)
    rowp("joints locked, 100 ms", tau_b=0.100)
    rowp("joints locked, no delay, standing push along each body's own curve", normal="cable")
    rowp("joints free to slide, no delay", ea_s=0.0)
    rowp("joints free to slide, 10 ms", ea_s=0.0, tau_b=0.010)
    rowp("joints that carry 1e10 N, 10 ms", ea_s=1e10, tau_b=0.010)
    P("""  With the joints locked the law does what round 28 said: nothing grows from 100 waves (445 km) down, with 10 ms of delay.  At 30 ms a slow growth appears at the short end.
  Shapes 6 to 64 are left growing over days if the magnets' standing push follows the casing's curve, and not at all if it follows each body's own.
  With the joints free it fails at every shape: the casing slides along the tilted cable (B5).""")
    # MODAL, true delay
    ms = np.array([100, 250, 1000, 4000, 7000, 16000, 64000]); dt = 1.0e-3; Tr = 240.0; n = int(Tr/dt)
    P("\n  [MODAL, the true delay, time step 1 ms, %.0f s]  A wave 10 mm high set on the cable under a casing that sits in its place.  For each shape: the wave's height at the end," % Tr)
    P("  the largest force the tracks are asked for, the largest change of the gap, and the casing's largest move.")
    A1m = {}
    for nm, tau, ea in (("joints locked, no delay", 0.0, EA_S0), ("joints locked, 10 ms", 0.010, EA_S0), ("joints locked, 100 ms", 0.100, EA_S0), ("joints free, 10 ms", 0.010, 0.0)):
        A, ch, Bf = ring_system(ms, law_cfg, tau_b=tau, ea_s=ea); S = Modal(ms, A, ch, Bf, dt, phase_rate=ms*OM_S); z = np.zeros((len(ms), A.shape[1]), complex); z[:, 0] = 0.01; z[:, 4] = -1j*ms*OM_C*0.01; S.set(z)
        cf = [law_cfg(int(m)) for m in ms]; eta = np.array([c["eta"] for c in cf]); ka = np.array([c["ka"] for c in cf]); ca = np.array([c["ca"] for c in cf])
        fmax = np.zeros(len(ms)); gmax = np.zeros(len(ms)); smax = np.zeros(len(ms))
        for i in range(n):
            S.step()
            if i % 5 == 0:
                Z = S.z; F = eta*(Z[:, 4] + 1j*ms*OM_C*Z[:, 0]) - ka*Z[:, 2] - ca*(Z[:, 6] + 1j*ms*OM_S*Z[:, 2])
                fmax = np.maximum(fmax, np.abs(F)); gmax = np.maximum(gmax, np.abs(Z[:, 0] - Z[:, 2])); smax = np.maximum(smax, np.abs(Z[:, 2]))
        end = np.maximum(np.abs(S.z[:, 0]), np.abs(S.z[:, 2])); A1m[nm] = dict(end=end, F=fmax, gap=gmax, us=smax)
        P("  %s:" % nm)
        for j, m in enumerate(ms):
            P("     shape %5d (%s): the wave ends at %s ; force %s ; gap %s ; casing %s"
              % (m, lam_fmt(LR/m).rjust(8), ("%7.2f mm" % (1e3*abs(S.z[j, 0]))) if end[j] < 1 else "  it has run away", ("%7.1f N/m" % fmax[j]) if end[j] < 1 else "-", ("%6.1f mm" % (1e3*gmax[j])) if end[j] < 1 else "-", ("%6.1f mm" % (1e3*smax[j])) if end[j] < 1 else "-"))
    lk = A1m["joints locked, 10 ms"]; worst = float((lk["F"]/0.01).max())
    P("""  With the joints locked and 10 ms of delay no wave grows in the time simulation, and between 6 and 44 km the wave dies away, as the roots say.
  With the joints free the casing slides: by the end of the four minutes it has run away at the shapes between 3 and 11 km and slid 127 mm at 44 km.  At the longer ones
  it has only begun, and at 695 m, where the law has faded, nothing in this run starts it.
  The force is far inside the ratings: at the most %.0f N/m for a wave 10 mm high, so the %.0f kN/m of a pair would be reached only by a wave %.0f m high.  The limit is the
  gap, not the force.  The wave is in the gap for as long as it lives, and the casing's own move adds to it: up to %.1f mm of gap for a 10 mm wave.
  What the ratings do not cover: the coils and their leads are sized for pulses of a launch, and this law runs all the time, at a small force.  [not assessed: the heat]"""
      % (worst*0.01, F_COMP_RATED/1e3, F_COMP_RATED/worst, 1e3*lk["gap"].max()))
    OUT["A1"] = dict(lin=A1, shapes=msl, modal={k: {kk: vv for kk, vv in v.items()} for k, v in A1m.items()}, modal_shapes=ms)
    clock()

    head("A2. How much cable motion the gap can stand  [from a formula, and from A1's runs]")
    floor = MT*(MU_RED*U_REL**2 - T0)/(MU_S*K_EFF); per = float((lk["gap"]/0.01).max())
    P("""  Round 29's floor: with the casing tied to the cable, any motion of the short shapes that does not grow needs the gap to swing by at least %.3f m for each meter the cable
  moves, whatever the law.  The law of A1 does not tie the casing to the cable.  It leaves the casing in its place, so the whole of the cable's wave is in the gap,
  and while the wave is being damped the casing's own move adds to it: up to %.1f m of gap for each meter of wave (A1).
     gap that may be used                                   | cable motion by the floor | by the law as set
     the whole 100 mm                                       | %5.0f mm                  | %5.0f mm
     87 mm (100 mm less the 13 mm a launch is planned to use) | %5.0f mm                  | %5.0f mm
     15 mm (where the book's protection acts today)         | %5.0f mm                  | %5.0f mm
  What stays inside that and what does not is in the report, from Parts C and D: the standing loads and the uneven field are constant and go into the place the casing
  is held to ; a launch does not stay inside it (D2)."""
      % (floor, per, 100/floor, 100/per, 87/floor, 87/per, 15/floor, 15/per))
    OUT["A2"] = dict(floor=floor, per_law=per)

    head("A3. A pre-bend ahead of a load and a correction behind it  [from a formula ; then FLAT-T]")
    Fp = M_CRAFT*R.G_NET
    P("""  What no command can change.  The tracks push the cable and the casing against each other.  Whatever they do ahead of a load and behind it, the casing has to end
  where it began and at rest, or the gap is lost.  Then every meter of casing has been given, in all, the load's own push on it and nothing more, and every meter of cable
  that has passed has been given the same push in all, at the speed it passes.  That fixes how far the cable's path is turned:
        turn = (the load) / (m_cable x (speed of the cable past the load)^2 - T)       if the casing stays in its place and only the cable turns,
        turn = (the load) / (m_cable x (that speed)^2 + m_casing x (the load's speed over the casing)^2 - T)     if the casing rides away with the cable.
  It also fixes where the turned path points from: the middle of the load.  A pre-bend ahead and a correction behind can shape what the gap does on the way.  They
  cannot take the turn out, because the turn is the load's momentum.  [from the two equations of round 29's Part 1, added up along the load]
     the load that stands, 5,000 t (%.1f MN):  turn %.2e radian.  It is the corner of C0.  Nothing commanded through the bearing removes it.
     the design launch:""" % (Fp/1e6, Fp/K_EFF))
    A3 = {}
    P("     sled's speed | push (sled and spacecraft) | cable past the sled | turn, casing in its place | turn, casing riding | the path then moves outward at the casing's place at")
    for V in (0.0, 1000.0, 5000.0, 10000.0, 20000.0, 30000.0):
        an = (V_S + V)**2/a - G_A; Pl = (M_SLED + M_CRAFT)*an; Kc = MU_C*(U_REL + V)**2 - T0; Kr = Kc + MU_S*V*V; A3[V] = dict(P=Pl, turn_c=Pl/Kc, turn_r=Pl/Kr)
        P("     %7.0f m/s  | %+8.0f MN                | %7.0f m/s         | %+.2e radian         | %+.2e radian    | %+.3f m/s" % (V, Pl/1e6, U_REL + V, Pl/Kc, Pl/Kr, Pl/Kr*V))
    P("""  At 30 km/s the cable leaves the sled moving outward at about a quarter of a meter a second as the casing sees it.  A casing brought back to its place would lose its
  100 mm of gap in under half a second.
  So after the spacecraft the casing has to be left riding with the cable, and that is the book's own plan read correctly: it brings the casing back to the cable, not
  to where it stood.

  [FLAT-T] A straight strip 410 km long, 50 m between points, the sled passing at a fixed speed.  'Planned pull' is the book's scheme (Section 7.7): the tracks pass the sled's
  own push to the cable all along the sled, and spread the spacecraft's push over a zone 75 ms long centered on it.  Printed: the casing's largest move and the gap's largest
  change under the sled and its zone ; the cable's slope behind the sled against the formula ; and the gap's largest change in the 30 km behind the sled at the end.""")
    P("     speed     | bearing                              | casing moves | gap changes | cable's slope behind ; formula      | gap behind, at the end of the run")
    for V in (30000.0, 20000.0, 1000.0):
        for nm, kb, comp, ka, ca in (("holds the gap (1e7 N/m2), no planned pull", KB_TIE, False, 0, 0), ("holds the gap (1e7), planned pull", KB_TIE, True, 0, 0),
                                     ("gap free, casing held to its place, planned pull", 0.0, True, r28.KA, r28.CA)):
            if kb > 0 and V < 30000.0: continue          # with the gap held the strip itself runs away in a second or two, so those runs are kept to the fastest pass
            r_ = near_field(V, kb, comp, ka, ca, T=(1.5 if kb > 0 else None)); an = (V_S + V)**2/a - G_A; Pl = (M_SLED + M_CRAFT)*an; Kc = MU_C*(U_REL + V)**2 - T0; Kr = Kc + MU_S*V*V
            form = Pl/Kr if kb > 0 else Pl/Kc; A3["%g,%s" % (V, nm)] = dict(r_, formula=form)
            P("     %5.0f m/s | %-36s | %8.1f mm  | %7.1f mm  | %+.2e ; %+.2e          | %.1f mm after %.1f s" % (V, nm[:36], 1e3*r_["casing_on"], 1e3*r_["gap_on"], -r_["slope"], form, 1e3*r_["hist"][-1][1], r_["T"]))
    zs = []
    for z_ in (0.0375, 0.150):
        rz = near_field(30000.0, 0.0, True, r28.KA, r28.CA, zone_s=z_); zs.append("%.0f ms (%.0f m): the casing moves %.1f mm and the tracks pull with %.0f kN/m" % (1e3*z_, rz["Lz"], 1e3*rz["casing_on"], (M_CRAFT*((V_S + 3e4)**2/a - G_A)/rz["Lz"] + M_SLED*((V_S + 3e4)**2/a - G_A)/L_SLED)/1e3))
    P("  [swept] The length of the zone at 30 km/s, gap free: " + " ; ".join(zs) + ".  At 75 ms the pull is %.0f kN/m, of the %.0f the pair is rated for."
      % ((M_CRAFT*((V_S + 3e4)**2/a - G_A)/2250.0 + M_SLED*((V_S + 3e4)**2/a - G_A)/L_SLED)/1e3, F_COMP_RATED/1e3))
    r_ = near_field(30000.0, KB_TIE, True, T=6.0); hh = r_["hist"]
    t15 = next((t for t, g in hh if g > GAP_PLAN), None); t100 = next((t for t, g in hh if g > GAP), None)
    P("""  With the planned pull and the gap free the casing moves %.0f mm under the spacecraft at 30 km/s (the book: 13 mm, with its own shape of pull), and the cable's slope
  behind the sled is the formula's.  The pre-bend works as the book says for the casing on the way.  (With the gap held, the casing's move in the table is mostly the cable's
  turned path, which the casing rides.)
  Behind the sled the two bearings part company.  With the gap free and the casing held to its place, the gap opens steadily behind the sled as the turned cable leaves
  (the last column).  With the gap held, the casing rides with the cable, and the growth of round 28 starts in the wake: followed for 6 s at 30 km/s, the gap's change
  behind the sled passes 15 mm after %s and 100 mm after %s.  [FLAT-T ; the strip carries wavelengths from 100 m up, and the fastest growth there is 0.15 s at 1.4 km]"""
      % (1e3*A3["30000,gap free, casing held to its place, planned pull"]["casing_on"], ("%.1f s" % t15) if t15 else "more than 6 s", ("%.1f s" % t100) if t100 else "more than 6 s"))
    A3["wake"] = dict(t15=t15, t100=t100, hist=hh); OUT["A3"] = {str(k): v for k, v in A3.items()}
    clock()

    head("A4. What has to be measured, how finely, and from where  [from the law's own figures]")
    P("""  The law holds the casing to a place and damps the cable's waves.  Both need positions that the gap sensors do not give.
  - The casing's place across the ring, against something that is not the cable.  An error in it is a move of the casing of the same size, and that comes off the gap.
    So: a few millimeters, for a gap of 100 mm that also has to take the waves.  The law reaches down to 6.3 km, so the place is needed every 1 to 3 km along the ring
    (%.0f to %.0f places), and its fastest part is the cable's wave at 6.3 km passing at %.0f m/s: %.1f Hz, so about twenty readings a second, each no older than the
    10 ms the law stands (A1).  The rate of the casing's move is needed as well (the c_a term).
  - The cable's place: the casing's place plus the gap.  The gap sensors give the second part.
  - The cable's slope along the ring, to form its rate as the cable itself sees it: (rate at a fixed place) + (%.0f m/s) x (slope).  A slope taken from two places 1 km
    apart that are each wrong by 1 mm is wrong by 1e-6, which the law reads as a sideways speed of %.1f mm/s.  A wave 10 mm high at 11 km has %.0f mm/s.  So millimeters
    again, and between neighbors it is the difference that counts, not each place by itself.
  - The standing shape: the place the casing is held to has to follow the cable's own standing shape (tens of meters out of round from the uneven field, meters from each
    standing load), without being tied to the gap.  Round 28 found that centering the gap over 12 days is slow enough to do no harm and 3 hours is not.
  - For a launch, the cable's path ahead of time, around the whole ring (D2).
  From where.  The gap sensors cannot give any of it.  Lines to the ground cannot give it between themselves (B7).  What can is a sensor of the casing's own motion at each
  place, an accelerometer, for the fast part, tied down over minutes by a measure of place against the Earth or the stars for the slow part.  Lofstrom reached the same
  for the launch loop: accelerometers on the track, and absolute position 'over hundreds of kilometers to millimeter accuracy' (round 28, D1).  Whether satellite navigation
  or ranging from the ground gives millimeters at 700 km every few kilometers of ring was not looked up in this round.  [unverified ; no source opened]
  For shapes 1 to 5 the lines' hold needs far less: the casing's place to about a tenth of a meter, every 100 km or so, a few times a minute (B7)."""
      % (LR/3e3, LR/1e3, U_REL + C_WAVE, r28.K_HI*(U_REL + C_WAVE)/2/math.pi, U_REL, 1e3*U_REL*1e-6*math.sqrt(2), 1e3*0.01*(2*math.pi/11.1e3)*U_REL))

# =====================================================================================================================
def part_s():
    part("PART S.  The combination, shape by shape")
    head("S1. Every shape from the whole ring to the shortest  [LIN roots]")
    P("""  The combination (it is written out in the tool, in combo()):
     the casing's joints carry load along the ring (%.2e N) ;
     shapes 1 to 5:    the bearing holds the gap (spring %.0e N/m2, damper %.0e N s/m2) ; worked vertical lines hold the casing, %.0f x the threshold of B1, damping term %.0f s,
                       filter %.1f rad/s ;
     shapes 6 to 100:  the bearing does not hold the gap ; lines worked from the ring hold the casing to its place (%.1f N/m2, %.0f N s/m2) ;
                       or, with the lines worked from the ground, round 28's law through the bearing here too ;
     shapes 101 and up: the bearing does not hold the gap ; round 28's law through the compensation tracks, 10 ms late.
  e-fold time of the fastest growth, by shape ('none' = nothing grows faster than %.0e 1/s)."""
      % (EA_S0, KB_TIE, CB_TIE, HOLD_F, HOLD_TD, HOLD_WF, KV_PLACE, CV_PLACE, GROWS))
    msl = (1, 2, 3, 5, 6, 8, 16, 64, 100, 101, 250, 1000, 4000, 7000, 16000, 64000, 250000, 1000000)
    P("  " + "what holds the ring".ljust(70) + " | " + " | ".join(("%d" % m).rjust(8) for m in msl))
    S1 = {}
    def rowp(nm, fn):
        g = [fn(m) for m in msl]; S1[nm] = g; P("  %-70s | " % nm + " | ".join(tfmt(x).rjust(8) for x in g))
    ring = lambda m, **kw: lin_rate(m, lambda m_: combo(m_, lines="ring"), wf_l=HOLD_WF, tau_b=T_COIL, **kw)
    grnd = lambda m, **kw: lin_rate(m, lambda m_: combo(m_, lines="ground"), tau_l=TAU_GROUND, wf_l=HOLD_WF, tau_b=T_COIL, **kw)
    rowp("the book's bearing alone (it holds the gap at every shape)", lambda m: lin_rate(m, book_cfg))
    rowp("the combination, lines worked from the ring", ring)
    rowp("   the same, the standing push along each body's own curve", lambda m: ring(m, normal="cable"))
    rowp("the combination, lines worked from the ground (41 s)", grnd)
    rowp("   the same, the standing push along each body's own curve", lambda m: grnd(m, normal="cable"))
    rowp("the combination (ring), the casing's joints free to slide", lambda m: ring(m, ea_s=0.0))
    rowp("the combination (ring), the law 30 ms late in place of 10", lambda m: lin_rate(m, lambda m_: combo(m_, lines="ring"), wf_l=HOLD_WF, tau_b=0.030))
    rowp("the combination (ring), 100 N/m2 of spring left on the gap above shape 5", lambda m: lin_rate(m, lambda m_: dict(combo(m_, lines="ring"), kb=(KB_TIE if m_ <= N_TIE else 100.0)), wf_l=HOLD_WF, tau_b=T_COIL))
    rowp("the combination (ring), 1 N/m2 left on the gap above shape 5", lambda m: lin_rate(m, lambda m_: dict(combo(m_, lines="ring"), kb=(KB_TIE if m_ <= N_TIE else 1.0)), wf_l=HOLD_WF, tau_b=T_COIL))
    scan = sorted(set(int(round(x)) for x in np.logspace(0, 6.3, 160))); gr = [(ring(m), m) for m in scan]; gg = [(grnd(m), m) for m in scan]
    wr = max(gr); wg = max(gg); S1["scan_ring"] = wr; S1["scan_ground"] = wg
    fw = lambda w: "none" if w[0] < GROWS else "%s (shape %d)" % (tfmt(w[0]), w[1])
    P("  Over %d shapes from 1 wave to 2 million (22 m), the fastest growth found: with the lines worked from the ring, %s ; from the ground, %s." % (len(scan), fw(wr), fw(wg)))
    P("\n  [swept] The combination's own figures, lines worked from the ring.  'ok' = no shape of the %d grows ; otherwise the fastest growth and its shape." % len(scan))
    def sweep(fn):
        w = max((fn(m), m) for m in scan); return "ok" if w[0] < GROWS else "%s at shape %d" % (tfmt(w[0]), w[1])
    def cmb(m, kvp=KV_PLACE, cvp=CV_PLACE, reach=N_LINE_REACH, tie=N_TIE, kbt=KB_TIE, cbt=CB_TIE, f=HOLD_F, td=HOLD_TD):
        if m <= tie: return dict(kb=kbt, cb=cbt, kv=f*static_threshold(m), dv=f*static_threshold(m)*td)
        if m <= reach: return dict(kv=kvp, dv=cvp)
        return law_cfg(m)
    SW = {}
    for nm, items in (("the hold of the casing to its place, shapes 6 to 100 (N/m2 ; N s/m2)", [("%g ; %g" % (k, c), dict(kvp=k, cvp=c)) for k, c in ((0.3, 84.0), (1.0, 153.0), (3.0, 266.0), (10.8, 504.0), (30.0, 840.0), (100.0, 1534.0), (10.8, 0.0))]),
                      ("the shortest shape the lines act on", [("%d" % n, dict(reach=n)) for n in (5, 16, 50, 100, 150, 250)]),
                      ("the shapes whose gap is held", [("1 to %d" % n, dict(tie=n)) for n in (2, 3, 5, 8, 12)]),
                      ("the bearing's spring where the gap is held (N/m2)", [("%.0e" % k, dict(kbt=k)) for k in (1e5, 1e6, 1e7, 1e8)]),
                      ("the damper across the gap where it is held (N s/m2)", [("%.0e" % k, dict(cbt=k)) for k in (0.0, 1e2, 1e3, 1e5)]),
                      ("the lines' hold of shapes 1 to 5 (x threshold ; damping term)", [("%.1f ; %.0f s" % (f, t), dict(f=f, td=t)) for f, t in ((1.2, 100.0), (2.0, 30.0), (2.0, 100.0), (2.0, 300.0), (4.0, 100.0))])):
        out = []
        for tag, kw in items:
            res = sweep(lambda m: lin_rate(m, lambda m_: cmb(m_, **kw), wf_l=HOLD_WF, tau_b=T_COIL)); out.append("%s: %s" % (tag, res)); SW["%s|%s" % (nm, tag)] = res
        P("     %-66s " % nm + " | ".join(out))
    P("  (The casing's hold with no damping, the last entry of the first line, shows what the damping is for.  The lines' filter is 0.1 rad/s throughout.)")
    P("\n  A damper for the middle shapes.  In the combination nothing takes the cable's waves out between shapes 6 and 212.  Round 28's riding damper carried up to shape 6,")
    P("  as a plain force for each m/s of the cable's sideways rate as the cable sees it, with the lines worked from the ring.  [LIN only ; not in the launch runs]")
    mm_ = (6, 8, 16, 50, 100, 212); DM = {}
    P("     damper (N s/m2) | does any shape of the %d grow? | the cable's own waves die away in, at shapes " % len(scan) + ", ".join("%d" % m for m in mm_))
    for c in (10.0, 100.0, 1000.0):
        cf = lambda m_, c=c: dict(combo(m_, lines="ring"), eta=combo(m_, lines="ring").get("eta", 0.0) + (c if N_TIE < m_ <= 212 else 0.0)); res = sweep(lambda m: lin_rate(m, cf, wf_l=HOLD_WF, tau_b=T_COIL)); dec = []
        for m in mm_:
            A, _, _ = ring_system([m], cf, wf_l=HOLD_WF, pade=8); w, V = np.linalg.eig(A[0]); x = V[:4]; sh = np.abs(x[0])**2/np.maximum((np.abs(x)**2).sum(axis=0), 1e-300); t = w[sh > 0.5]
            dec.append(tfmt(-t.real.max()) if len(t) and t.real.max() < -GROWS else "not")
        DM[c] = (res, dec); P("     %15.0f | %-29s | %s" % (c, "no" if res == "ok" else res, ", ".join(dec)))
    P("  So such a damper is open in the equations.  It pushes on the casing with the same force, and the casing's hold has to take that, so it costs gap as round 28's does.")
    S1["sweep"] = SW; S1["mid_damper"] = {str(k): v for k, v in DM.items()}; OUT["S1"] = S1
    clock()

    head("S2. The combination in the time simulation, as far as lumped masses reach  [SIM, 199 masses, shapes up to 16]")
    st = {m: (np.array([1, 1j, 1, 1j, 0, 0, 0, 0], complex) if m == 1 else np.array([1, 0, 1, 0, 0, 0, 0, 0], complex)) for m in (1, 3, 6, 8, 12, 16)}
    kv = {m: (HOLD_F*TH[m] if m <= N_TIE else KV_PLACE) for m in range(1, 17)}; td = {m: (HOLD_TD if m <= N_TIE else CV_PLACE/KV_PLACE) for m in range(1, 17)}
    P("  Shapes 1, 3, 6, 8, 12 and 16 started together at 1 m in the cable and the casing.  Printed: the casing's amplitude ; the cable's in brackets.  Meters.")
    S2 = {}
    for nm, kw, T in (("the book's bearing (gap held at every shape), no lines", dict(n_tie=None, kv=None, kb=1e3, dt=0.5), 1800.0),
                      ("the combination, lines worked from the ring", dict(n_tie=N_TIE, kv=kv, td=td, tau=0.0, kb=1e5, dt=0.25), 10800.0)):
        ts, X, rec = run_hold(199, T, st, mcut=16, every=T/6, both=True, **kw); S2[nm] = dict(t=ts.tolist(), amp={str(m): np.array(v).tolist() for m, v in X.items()}, gap=rec["gap"])
        P("  %s:" % nm)
        for i, t in enumerate(ts): P("     %5.0f min: " % (t/60) + "  ".join("shape %d %8.3g (%8.3g)" % (m, X[m][i][0], X[m][i][1]) for m in X))
        P("     the gap's largest change in the run: %.2f m" % rec["gap"])
    P("""  With the book's bearing every shape runs away within the half hour.  With the combination the casing comes back to its place in every shape, shapes 1 and 3 die
  away with it, and in shapes 6 to 16 the cable keeps what it was given: its wave swings between 1 and 7 m for the three hours and does not run away.  Nothing grows
  there and nothing damps it.  The wave is in the gap for as long as it lasts.  (SIM's bearing has no damper across the gap ; the runs do not need one.)
  That is the same answer as LIN's, in a model that was written separately.  It covers shapes up to 16 only ; the shorter shapes rest on LIN and MODAL.""")
    OUT["S2"] = S2
    clock()

# =====================================================================================================================
PARTS = [("0", "part_0"), ("B", "part_b"), ("C", "part_c"), ("E", "part_e"), ("F", "part_f"), ("A", "part_a"), ("D", "part_d"), ("S", "part_s")]
def main():
    which = [x.upper() for x in sys.argv[1:]] or [k for k, _ in PARTS]
    for key, fn in PARTS:
        if key in which and fn in globals():
            globals()[fn](); P("  (%.0f s since the start)" % (time.time() - T_START)); save("round30_part_" + key)
            with open(os.path.join(LOG_DIR, "round30_part_%s.json" % key), "w", encoding="utf-8") as fh: json.dump(OUT, fh, indent=1, default=_js)
if __name__ == "__main__":
    main()
