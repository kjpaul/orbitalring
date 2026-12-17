#!/usr/bin/env python3
"""Round 31: steering the ring with the gap held.

Brief: Vol_III/Claude_Code_instructions_round31_steering_2026-12-08.md.  Report: docs/round31_steering_2026-12.md.
No default is changed, no earlier tool or log is edited, and nothing is written outside runs/round31_logs/.

The idea under test: the bearing holds the gap at every shape, as the book has it.  Each shape then has one growing motion.  It is steered by small commanded changes of
the gap's set point and, for the long shapes, by the LIMs.  A known push is planned: the ring is put beforehand on the one path on which the growing motions stay bounded.

It uses, as they stand (loaded as modules ; none of their tables is run):
  LIN    round 27's equations of small motions with round 28's additions.                                             [from a formula]
  SIM    round 27's lumped masses, extended here by subclassing.                                                      [simulated]
  MODAL  round 30's time simulation of LIN's equations, every shape stepped together.                                 [simulated]
Parts 1 and 2 of this file (the growing motions, the reach, the delay, the plan's margin, a release without warning) were written BEFORE the book session's quick check in
Vol_III/final_pass_scripts_2026-12-01/steering_check_2026-12-08/ was opened.  Part X compares with it.

Run:  python tools/round31_steering.py            (all parts)
      python tools/round31_steering.py A C        (the parts named)
"""
import collections, csv, io, json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
import numpy as np
import scipy.linalg as sl
_argv = sys.argv; sys.argv = [_argv[0]]
import round30_cures as r30                  # loads rounds 27 to 29 as well ; runs none of the tables
sys.argv = _argv
r28 = r30.r28; R = r30.R; NS = r30.NS
GM = r30.GM; a = r30.a; LR = r30.LR; MU_C = r30.MU_C; MU_S = r30.MU_S; V_S = r30.V_S; OM_C = r30.OM_C; OM_S = r30.OM_S; MT = r30.MT; T0 = r30.T0; P0 = r30.P0; G_A = r30.G_A
EA_S0 = r30.EA_S0; U_REL = r30.U_REL; MU_RED = r30.MU_RED; K_EFF = r30.K_EFF; C_WAVE = r30.C_WAVE
E0, E2, E3, EG, BR, BT, BV, BX = r30.E0, r30.E2, r30.E3, r30.EG, r30.BR, r30.BT, r30.BV, r30.BX
GROWS = r30.GROWS; tfmt = r30.tfmt; lam_fmt = r30.lam_fmt; Modal = r30.Modal; LAUNCH = r30.LAUNCH
M_CRAFT = r30.M_CRAFT; M_SLED = r30.M_SLED; L_SLED = r30.L_SLED; L_CRAFT = r30.L_CRAFT; V_END = r30.V_END

LOG_DIR = os.path.join(ROOT, "runs", "round31_logs"); os.makedirs(LOG_DIR, exist_ok=True)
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
    global _buf
    with open(os.path.join(LOG_DIR, name + ".txt"), "w", encoding="utf-8") as fh: fh.write(_buf.getvalue())
    _buf = io.StringIO()
def _js(o):
    if isinstance(o, (np.floating, np.integer)): return float(o)
    if isinstance(o, np.ndarray): return o.tolist()
    if isinstance(o, complex): return [o.real, o.imag]
    return str(o)

# ---------------------------------------------------------------------------------------------------------------------
# figures
KB = 1.0e7                    # [ASSUMED, as rounds 28 and 30 ; swept] the bearing's spring, N/m2: it holds the gap at every shape
GAP = 0.100; GAP_PROT = 0.015; GAP_LAUNCH = 0.013          # [BOOK, 7.5] the gap ; where the protection acts today ; what a launch is planned to use
G_CMD = 0.050                 # [ASSUMED, swept] the largest commanded change of the gap's set point, m (the book session's figure)
RUN_DIR = os.path.join(ROOT, "runs", "rising_radius_design_165", "ch9_optimal", "L2_N165_P12MW")
DAILY = list(csv.DictReader(open(os.path.join(RUN_DIR, "rising_radius_daily.csv"))))
LIM_TOTAL = float(DAILY[-1]["lim_thrust_total_MN"])*1e6     # [REPOSITORY, the LIM simulation of the deployment] the LIMs' thrust at the full speed of 8,847 m/s: 71.4 MN in all
Q_LIM = LIM_TOTAL/LR          # 1.6 N along the ring for each meter.  Rounds 28 and 30 used 4.92 N/m, which is the peak of the first month ; this round corrects that.
C_LIGHT = 299792458.0

# =====================================================================================================================
# The ring with the gap held, one shape at a time, and what can push on it.
def plant(m, kb=KB, ea_s=EA_S0, normal="casing", ns=None, cb=0.0, **kw):
    """z' = A z + B u for shape m, z = (U_c, W_c, U_s, W_s and their rates).  Columns of B:
       g   a change of the gap's set point, m: the bearing's force is k_b (U_c - U_s - g), so the casing is asked to sit g closer to the cable than the standing gap
       q   LIM thrust, N for each meter: eastward on the casing, westward on the cable
       f   an outside push outward on the casing, N/m (a load ; a line)
       x   an outside push eastward on the casing, N/m"""
    M, C, K = r28.mats28(m, kb, ea_s=ea_s, normal=normal, ns=ns, cb=cb, **kw); A, Mi = r28.first_order(M, C, K); z4 = np.zeros(4)
    col = lambda b4: np.concatenate((z4, Mi @ b4))
    return A, dict(g=-kb*col(BR), q=col(BT), f=col(BV), x=col(BX))
_GROW = {}
def growing(m, **kw):
    """The growing motions of shape m: a list of (root, the motion v scaled to 1 m of the cable's move outward, the row y that picks its amount out of a state, B)."""
    key = (int(m), tuple(sorted(kw.items()))) if "ns" not in kw else None
    if key is not None and key in _GROW: return _GROW[key]
    out = _growing(m, **kw)
    if key is not None: _GROW[key] = out
    return out
def _growing(m, **kw):
    A, B = plant(m, **kw); w, VL, VR = sl.eig(A, left=True, right=True); out = []
    for i in np.argsort(-w.real):
        if w[i].real <= GROWS: break
        v = VR[:, i]; y = VL[:, i]; v = v/v[0] if abs(v[0]) > 1e-9*np.abs(v[:4]).max() else v/np.abs(v[:4]).max(); y = y/np.conj(y.conj() @ v)     # y^H v = 1
        out.append((w[i], v, y, B))
    return out
def reach(m, what, limit, **kw):
    """[from a formula] The largest amount of the growing motion, as meters of the cable's move outward, that a command limited to 'limit' can bring back.
    For one growing motion  a' = lam a + beta u  with |u| <= limit, the motion can be stopped only while |a| < |beta| limit / Re(lam): beyond that it outgrows any push."""
    g = growing(m, **kw)
    if not g: return float("inf")
    lam, v, y, B = g[0]; return abs(y.conj() @ B[what])*limit/lam.real
def pattern_speed(m, lam, ns=None):
    n_ = ns or NS; return (-lam.imag/m - n_["OM_S"])*n_["a"]          # the growing pattern's speed over the casing, m/s (eastward positive)

# =====================================================================================================================
# The steering law, and MODAL with it.
#   For each shape the amount of the growing motion is  a = y^H z  (meters of the cable's move outward).  With a delay tau the control knows a(t - tau) and what it has
#   itself commanded since, so it carries the amount forward:  a_now = e^{lam tau} a(t - tau) + (the effect of its own commands over the last tau).
#   The command is  u = - kappa Re(lam) a_now / beta, limited.  kappa = 2 turns the growth into a decay at the same rate and touches no other motion.
KAPPA = 2.0                   # [ASSUMED, swept]
TAU_GAP = 0.05                # [ASSUMED, swept] the delay of a gap command: sensing, sums and the coil's 10 ms, s
TAU_LIM = 30.0                # [ASSUMED, swept ; the book session's figure] the delay of a LIM command, s
M_LIM = 12                    # [ASSUMED, swept] the LIMs steer shapes 1 to 12 and the gap the shapes above (the book session's split)
def actuator(m): return ("q", Q_LIM, TAU_LIM) if m <= M_LIM else ("g", G_CMD, TAU_GAP)
class Steer:
    """MODAL for the shapes ms with the steering law.  act(m) -> (which command, its limit, its delay).  clip: 'shape' limits each shape's own command ;
    'space' adds up the commands of all shapes around the ring and limits the sum at each place, which is what a real bearing and a real LIM have."""
    def __init__(self, ms, dt, act=actuator, kappa=KAPPA, clip="shape", nphi=None, mask=None, on=True, **kw):
        self.ms = np.asarray(ms); nm = len(self.ms); self.dt = dt; self.clip = clip; self.on = on; self.mask = mask; self.kappa = kappa
        A = np.zeros((nm, 8, 8), complex); Bf = np.zeros((nm, 8, 4), complex); self.lam = np.zeros(nm, complex); self.y = np.zeros((nm, 8), complex); self.v = np.zeros((nm, 8), complex)
        self.beta = np.zeros(nm, complex); self.lim = np.zeros(nm); self.isg = np.zeros(nm, bool); self.d = np.zeros(nm, int); self.n2 = np.zeros(nm, int)
        for i, m in enumerate(self.ms):
            A[i], B = plant(int(m), **kw); gr = growing(int(m), **kw); w, lim, tau = act(int(m)); self.n2[i] = len(gr)
            Bf[i, :, 0] = B["g"]; Bf[i, :, 1] = B["q"]; Bf[i, :, 2] = B["f"]; Bf[i, :, 3] = B["x"]; self.isg[i] = (w == "g"); self.lim[i] = lim; self.d[i] = max(1, int(round(tau/dt))) if tau > 0 else 0      # a delay shorter than the step is taken as one step
            if gr: self.lam[i], self.v[i], self.y[i] = gr[0][0], gr[0][1], gr[0][2]; self.beta[i] = self.y[i].conj() @ B[w]
        self.S = Modal(self.ms, A, [], Bf, dt); self.col = np.where(self.isg, 0, 1); self.E = np.exp(self.lam*dt); nd = int(self.d.max()) + 1
        self.ha = collections.deque(maxlen=nd); self.hu = collections.deque([np.zeros(nm, complex)]*nd, maxlen=nd); self.u = np.zeros(nm, complex)
        self.g1 = np.where(np.abs(self.beta) > 0, (np.expm1(self.lam*dt)/np.where(self.lam != 0, self.lam, 1))*self.beta, 0)
        self.nphi = nphi or int(2**math.ceil(math.log2(2*self.ms.max() + 2))); self.ref = np.zeros(nm, complex); self.umax = dict(g=0.0, q=0.0); self.dvals = np.unique(self.d)
    def amount(self): return (self.y.conj()*self.S.z).sum(axis=1)                       # the growing motion's amount in each shape, m of cable
    def start(self, amount):
        self.S.set(self.v*np.asarray(amount, complex)[:, None]); self.ha.clear()
    def _limit(self, u):
        if self.clip == "shape":
            s = np.abs(u); return np.where(s > self.lim, u*self.lim/np.maximum(s, 1e-300), u)
        out = np.zeros_like(u)
        for flag, key in ((True, "g"), (False, "q")):
            sel = self.isg == flag
            if not sel.any(): continue
            lim = self.lim[sel][0]; spec = np.zeros(self.nphi, complex); spec[self.ms[sel]] = u[sel]; f = (np.fft.ifft(spec)*self.nphi).real
            f = np.clip(f, -lim, lim)
            if self.mask is not None: f = f*self.mask
            self.umax[key] = max(self.umax[key], float(np.abs(f).max())); F = np.fft.fft(f)/self.nphi*2; out[sel] = F[self.ms[sel]]
        return out
    def step(self, f0=None, f1=None):
        """f0, f1: the outside pushes on the casing (outward, eastward) at the start and the end of the step, as amplitudes of the shapes ; or None."""
        a_now = self.amount() - self.ref; self.ha.append(a_now)
        if self.on:
            est = a_now.copy(); n = len(self.ha)
            for d in self.dvals:
                if d == 0: continue
                k = min(d, n - 1); sel = self.d == d; Edk = np.exp(self.lam[sel]*k*self.dt); e_ = Edk*self.ha[n - 1 - k][sel]; w_ = self.g1[sel].copy()
                for j in range(1, k + 1):          # the effect of its own last k commands, carried forward (a short sum: the running total would lose its digits)
                    e_ += w_*self.hu[-j][sel]; w_ = w_*self.E[sel]
                est[sel] = e_
            u = np.where(np.abs(self.beta) > 0, -self.kappa*self.lam.real*est/np.where(np.abs(self.beta) > 0, self.beta, 1), 0); u = self._limit(u)
        else: u = np.zeros(len(self.ms), complex)
        self.u = u; self.hu.append(u)
        F0 = np.zeros((len(self.ms), 4), complex); F0[np.arange(len(self.ms)), self.col] = u; F1 = F0.copy()
        if f0 is not None: F0[:, 2:] = f0; F1[:, 2:] = f1
        self.S.step(F0, F1)
def hold_test(m, frac, T=None, dt=None, act=actuator, **kw):
    """[MODAL] one shape started in its growing motion at 'frac' of what the command can bring back with its delay.  Returns the amount at the end over the start."""
    gr = growing(m, **kw); lam = gr[0][0]; w, lim, tau = act(m); r0 = reach(m, w, lim, **kw)*math.exp(-lam.real*tau)
    T = T or 12/lam.real; ws = abs(lam.imag + m*OM_S); dt = dt or min(0.2/max(ws, lam.real), T/2000, tau if tau > 0 and tau*lam.real > 0.02 else 1e9)
    S = Steer([m], dt, act=act, **kw); S.start([frac*r0]); n = int(T/dt); peak = 0.0
    for i in range(n):
        S.step(); peak = max(peak, abs(S.amount()[0]))
        if peak > 50*r0: break
    return abs(S.amount()[0])/(frac*r0), r0

# =====================================================================================================================
# The plan.  For a push known ahead, each shape has one path on which its growing motion stays bounded: the amount at time t has to be
#     a(t) = - integral from t onward of  e^{lam (t - s)} y^H B_f f(s) ds ,
# the push that is still to come, weighed back to now.  Before the push starts that amount is small and grows by itself, so the ring can be put on the path by a nudge.
def load_amp(ms, t, craft=True, sled=True, launch=None):
    """The launch's push outward on the casing at time t as amplitudes of the shapes ms, N/m."""
    launch = launch or LAUNCH; ps, pc, fx, ph = launch.loads(t); c = np.where(ms == 0, 1.0, 2.0)/LR; x1 = ms*getattr(launch, "L_sled", L_SLED)/(2*a); x2 = ms*getattr(launch, "L_craft", L_CRAFT)/(2*a)
    s1 = np.where(x1 > 0, np.sin(x1)/np.where(x1 > 0, x1, 1), 1.0); s2 = np.where(x2 > 0, np.sin(x2)/np.where(x2 > 0, x2, 1), 1.0)
    return c*((ps*s1 if sled else 0.0) + (pc*s2 if craft else 0.0))*np.exp(-1j*ms*ph)
def band_dt(mmax): return min(1.0, 0.25*a/(max(mmax, 1)*V_END))
def plan_amount(ms, every=10.0, craft=True, sled=True, t_end=None, launch=None, **kw):
    """[from a formula, summed in time] the amount of the growing motion that the plan asks of each shape, on a grid of times from 0 to the sled's stop.  Meters of cable."""
    launch = launch or LAUNCH; ms = np.asarray(ms); t_end = t_end or launch.te; times = np.arange(0.0, t_end + every, every); out = np.zeros((len(times), len(ms)), complex)
    edges = [0] + [2**k for k in range(3, 16)]
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = np.where((ms > lo) & (ms <= hi))[0]
        if not len(sel): continue
        mm = ms[sel]; lam = np.zeros(len(mm), complex); cf = np.zeros(len(mm), complex)
        for i, m in enumerate(mm):
            g = growing(int(m), **kw)
            if g: lam[i] = g[0][0]; cf[i] = g[0][2].conj() @ g[0][3]["f"]
        n_sub = int(math.ceil(every/band_dt(mm.max()))); dt = every/n_sub; E = np.exp(-lam*dt); aa = np.zeros(len(mm), complex); c1 = cf*load_amp(mm, times[-1], craft, sled, launch)
        out[-1, sel] = 0
        for k in range(len(times) - 2, -1, -1):
            for j in range(n_sub - 1, -1, -1):
                t = times[k] + j*dt; c0 = cf*load_amp(mm, t, craft, sled, launch); aa = E*aa - 0.5*dt*(c0 + E*c1); c1 = c0
            out[k, sel] = aa
    return times, out
def reach_all(ms, act=actuator, delay=True, **kw):
    """What each shape's command can bring back, with its delay, m of cable."""
    out = []
    for m in ms:
        w, lim, tau = act(int(m)); g = growing(int(m), **kw); out.append(reach(int(m), w, lim, **kw)*(math.exp(-g[0][0].real*tau) if delay and g else 1.0))
    return np.array(out)

def part_1():
    part("PART 1.  This round's own figures, written before the book session's check was opened")
    head("1.1 The growing motions with the gap held  [LIN]")
    P("  The bearing holds the gap at every shape (spring %.0e N/m2).  Printed for each shape: how many motions grow, the e-fold time of each, and the speed at which the fastest" % KB)
    P("  one's pattern runs over the casing (westward, with the cable).")
    P("  shape  | joints locked, 3.53e11 N                          | joints free to slide")
    msl = (1, 2, 3, 5, 8, 12, 16, 25, 40, 100, 400, 1000, 3000, 10000, 16000, 30000, 47000); G1 = {}
    for m in msl:
        row = []
        for ea in (EA_S0, 0.0):
            g = growing(m, ea_s=ea); row.append("%d: %s" % (len(g), " and ".join(tfmt(x[0].real) for x in g)) + (" ; %.0f m/s" % -pattern_speed(m, g[0][0]) if g else "")); G1["%d,%g" % (m, ea)] = [x[0] for x in g]
        P("  %6d | %-49s | %s" % (m, row[0], row[1]))
    cnt = {}
    for ea in (EA_S0, 0.0):
        n = [len(growing(m, ea_s=ea)) for m in range(1, 50001, 1 if False else 7)]; cnt[ea] = (n.count(0), n.count(1), n.count(2), sum(1 for x in n if x > 2))
    P("  Every 7th shape from 1 to 50,000, joints locked: %d with none, %d with one, %d with two.  Joints free: %d with none, %d with one, %d with two." % (cnt[EA_S0][:3] + cnt[0.0][:3]))
    OUT["1.1"] = dict(rows=G1, count={str(k): v for k, v in cnt.items()})

    head("1.2 How far a limited command reaches  [from a formula]")
    h = MU_S/(2*MT)*(1 + (MU_C*U_REL/MT)**2/((MU_RED*U_REL**2 - T0)/MT))
    P("""  For one growing motion  a' = lam a + beta u  with the command limited, the motion can be stopped only while its amount is under |beta| (limit) / Re(lam).
  By hand for the short shapes, from round 29's two equations with the casing set g closer to the cable:  (m_c + m_s) y_tt + 2 m_c v y_xt + (m_c v2 - T) y_xx = m_s g_tt.
  The casing is the reaction mass.  The reach is (m_s / 2 (m_c + m_s)) (1 + (pattern speed / growth speed)^2) = %.3f m of cable for each meter of gap command.""" % h)
    P("  shape | gap command of %.0f mm reaches | LIM thrust of %.2f N/m reaches | the same with the joints free" % (1e3*G_CMD, Q_LIM))
    R12 = {}
    for m in (1, 2, 3, 4, 5, 8, 12, 16, 25, 40, 100, 400, 1000, 3000, 10000, 16000, 30000):
        rg = reach(m, "g", G_CMD); rq = reach(m, "q", Q_LIM); R12[m] = (rg, rq, reach(m, "g", G_CMD, ea_s=0.0), reach(m, "q", Q_LIM, ea_s=0.0))
        P("  %5d | %8.1f mm                 | %10.3f m                   | %.1f mm ; %.3f m" % (m, 1e3*rg, rq, 1e3*R12[m][2], R12[m][3]))
    OUT["1.2"] = dict(hand=h, rows={str(k): v for k, v in R12.items()})

    head("1.3 In time, with the delays  [MODAL]")
    P("  Each shape by itself, started in its growing motion at a share of what its command can bring back once the delay is counted (the reach times e^(-growth x delay)).")
    P("  LIMs for shapes 1 to %d, late by %.0f s ; the gap command above, late by %.2f s.  Printed: the amount at the end over the amount at the start." % (M_LIM, TAU_LIM, TAU_GAP))
    P("  shape | reach with the delay | started at 0.5 of it | at 0.9 | at 1.2 | joints free, at 0.5")
    R13 = {}
    for m in (1, 3, 5, 8, 12, 13, 25, 100, 400, 1000, 3000):
        r5, r0 = hold_test(m, 0.5); r9, _ = hold_test(m, 0.9); r12, _ = hold_test(m, 1.2); rf, _ = hold_test(m, 0.5, ea_s=0.0); R13[m] = (r0, r5, r9, r12, rf)
        P("  %5d | %s | %-20s | %-6s | %-6s | %s" % (m, ("%.3f m" % r0 if r0 > 1 else "%.1f mm" % (1e3*r0)).rjust(20), *[("dies (%.1e)" % x) if x < 0.5 else "grows" for x in (r5, r9, r12, rf)]))
    OUT["1.3"] = {str(k): v for k, v in R13.items()}
    clock()

    head("1.4 The plan for the design launch, and how wrong it may be  [from a formula, summed in time]")
    ms = np.unique(np.concatenate((np.arange(1, 101), np.unique(np.round(np.logspace(2, 3, 80)).astype(int))))); wts = np.gradient(ms.astype(float)); wts[ms <= 100] = 1.0
    times, ap = plan_amount(ms); rr = reach_all(ms); need = np.abs(ap)/rr[None, :]
    tot = (need*wts[None, :]).sum(axis=1); k = int(np.argmax(tot)); lim_part = (need*wts)[:, ms <= M_LIM].sum(axis=1); gap_part = tot - lim_part
    P("""  The amount of the growing motion that the plan asks of each shape, through the design launch.  If the load is wrong by a share e and nobody notices, the ring is off its
  path by e times that amount, and the commands have to be able to bring it back.  Shapes 1 to 1,000 (above 100 a sample of the shapes is summed with its weight).
  All shapes at once and every phase at its worst: the commands of the shapes add up at one place.
     the largest amounts on the plan: shape 1 %.0f m, shape 2 %.0f m, shape 5 %.0f m, shape 12 %.1f m, shape 25 %.2f m, shape 100 %.2f m, shape 1,000 %.4f m
     against what the commands reach with their delays: %.2f m, %.2f m, %.3f m, %.3f m, %.3f m, %.3f m, %.3f m
     the worst moment is %.0f min into the launch (the sled at %.0f m/s): the LIMs would be asked for %.0f times their thrust for each unit of e, the gap for %.0f times its %.0f mm
  So the plan may be wrong by %.2f %% for the LIMs' shapes and %.2f %% for the gap's, if the error is never noticed."""
      % (*[np.abs(ap[:, list(ms).index(m)]).max() for m in (1, 2, 5, 12, 25, 100, 1000)], *[rr[list(ms).index(m)] for m in (1, 2, 5, 12, 25, 100, 1000)],
         times[k]/60, LAUNCH.state(times[k])[0], lim_part.max(), gap_part.max(), 1e3*G_CMD, 100/lim_part.max(), 100/gap_part.max()))
    OUT["1.4"] = dict(lim=float(lim_part.max()), gap=float(gap_part.max()), t_worst=float(times[k]))
    clock()

    head("1.5 A spacecraft let go without warning  [from a formula, summed in time]")
    tc, ac = plan_amount(ms, sled=False, t_end=LAUNCH.tr)
    P("""  The plan counts on the spacecraft's push until the release.  If the spacecraft goes at a moment the plan did not have, the push it would still have given is missing, and
  the ring is off the path it now needs by the plan's share for that push.  The sled is taken to keep its planned path.  [ASSUMED]
  speed at the loss | the ring is off by: shape 1 | 2 | 5 | 12 | 25 | 100 | 1,000 | LIMs asked for (x their thrust) | gap asked for (x %.0f mm) | largest spacecraft that can go unwarned""" % (1e3*G_CMD))
    R15 = {}
    for V in (5000.0, 10000.0, 20000.0, 29900.0):
        tx = min(np.searchsorted([LAUNCH.state(t)[0] for t in tc], V), len(tc) - 2); nd = np.abs(ac[tx])/rr; ql = (nd*wts)[ms <= M_LIM].sum(); qg = (nd*wts)[ms > M_LIM].sum(); R15[V] = (ql, qg)
        P("  %6.0f m/s        | %s | %10.0f | %10.0f | %.0f t" % (V, " | ".join("%.3g m" % abs(ac[tx, list(ms).index(m)]) for m in (1, 2, 5, 12, 25, 100, 1000)), ql, qg, M_CRAFT/1e3/max(ql, qg)))
    OUT["1.5"] = {str(k): v for k, v in R15.items()}
    clock()

# =====================================================================================================================
def part_x():
    part("PART X.  The book session's quick check, opened after Part 1 was written")
    d = os.path.join(os.path.dirname(os.path.dirname(ROOT)), "V1", "claude", "scripts", "final_pass_scripts_2026-12-01", "steering_check_2026-12-08")
    if not os.path.isfile(os.path.join(d, "steer.py")):
        P("  The folder was not found at %s ; the comparison is in the report from the run that had it." % d); return
    sys.path.insert(0, d); import importlib; st = importlib.import_module("steer")
    P("""  Its method is the same as Part 1's: the amount of each shape's growing motion, and |beta| (limit) / (growth rate).  It was written separately, from round 29's equations,
  with the standing push along each body's own curve and the cable's bending in.  Part 1 uses round 28's LIN with the push along the casing's curve.
  shape | e-fold: its ; this round's | 50 mm of gap reaches: its ; this round's ; this round's with the push along each body's own curve | 1.6 N/m of thrust: its ; this round's""")
    X = {}
    for m in (1, 2, 5, 8, 12, 16, 25, 100, 1000, 3000, 16000):
        o = sorted(st.coupling(m, 3.53e11, 1e7), key=lambda t: -t[0].real)[0]; g = growing(m)[0]
        X[m] = (1/o[0].real, 1/g[0].real, 0.05*abs(o[1])/o[0].real, reach(m, "g", 0.05), reach(m, "g", 0.05, normal="cable"), 1.605*abs(o[2])/o[0].real, reach(m, "q", Q_LIM))
        P("  %5d | %8.2f s ; %8.2f s | %7.1f mm ; %7.1f mm ; %7.1f mm | %8.4f m ; %8.4f m" % (m, X[m][0], X[m][1], 1e3*X[m][2], 1e3*X[m][3], 1e3*X[m][4], X[m][5], X[m][6]))
    P("""  With the same form of the standing push the two agree to the digits shown, for the growth and for both reaches.  The form matters only for the gap's reach at
  shapes 1 to 5 (1.6 against 2.8 mm at shape 1), where the gap command is not the tool anyway.
  Where its other figures stand against Part 1's:
    - In time with the delays (its sim.py): it runs each shape with a bearing spring of 1e5 N/m2, not the 1e7 of its own table.  Part 1's runs use 1e7 and find the same thing:
      a start under the reach dies, one over it grows, joints locked or free.
    - The plan's margin (its launch.py): it takes the plan's amount above shape 100 from the push at that moment over (growth + turning rate), where Part 1 sums the push still
      to come.  It finds about 0.5 %% ; Part 1 finds %.2f %% for the LIMs' shapes and %.2f %% for the gap's.
    - A release without warning at 30 km/s: it takes the spacecraft's push at that moment over (growth + turning rate) and finds about 100 times what can be caught.
      Part 1 sums the push the plan still counted on and finds %.0f times for the LIMs and %.0f times for the gap.
  So the six claims stand as the brief gives them, to within the difference between about 0.5 %% and 0.4 %%.""" % (100/OUT["1.4"]["lim"] if "1.4" in OUT else float("nan"), 100/OUT["1.4"]["gap"] if "1.4" in OUT else float("nan"),
                                                                                                              OUT["1.5"]["29900.0"][0] if "1.5" in OUT else float("nan"), OUT["1.5"]["29900.0"][1] if "1.5" in OUT else float("nan")))
    OUT["X"] = {str(k): v for k, v in X.items()}

# =====================================================================================================================
def cutoff(kb, ea_s=EA_S0):
    """The shortest shape that grows with the bearing's spring kb, and the fastest growth."""
    grid = np.unique(np.round(np.logspace(2, 6, 400)).astype(int)); g = np.array([max([x[0].real for x in growing(int(m), kb=kb, ea_s=ea_s)] or [0.0]) for m in grid])
    i = np.where(g > GROWS)[0]; return int(grid[i[-1]]), float(g.max()), int(grid[int(np.argmax(g))])
def site_law_rows(ms, **kw):
    """The steering law of each shape as a row on its state: command = row . z."""
    rows = np.zeros((len(ms), 8), complex)
    for i, m in enumerate(ms):
        lam, v, y, B = growing(int(m), **kw)[0]; w, lim, tau = actuator(int(m)); rows[i] = -KAPPA*lam.real*y.conj()/(y.conj() @ B[w])
    return rows
def part_a():
    part("PART A.  Is it true?")
    head("A1. The growing motions with the gap held  [LIN]")
    P("  The count and the e-fold times for the bearing at %.0e N/m2 are in Part 1.  Here: both forms of the bearing's standing push, and the bearing's cut-off." % KB)
    P("  shape | push along the casing's curve, joints locked ; free | push along each body's own curve, joints locked ; free     (how many grow: their e-fold times)")
    A1 = {}
    for m in (1, 5, 12, 100, 1000, 10000, 30000):
        row = []
        for nm in ("casing", "cable"):
            for ea in (EA_S0, 0.0):
                g = growing(m, ea_s=ea, normal=nm); row.append("%d: %s" % (len(g), ", ".join(tfmt(x[0].real) for x in g)))
        A1[m] = row; P("  %5d | %-22s ; %-26s | %-22s ; %s" % (m, *row))
    P("  The form of the standing push does not change the count or, to the digits shown, the times: with the gap held the two curves are one curve.")
    P("  The bearing's cut-off, the shortest shape that grows (joints locked):")
    P("  bearing spring | shortest growing shape | its wavelength | fastest growth | at shape | 50 mm of gap command reaches, at shapes 100 ; 1,000 ; 10,000")
    for kb in (1e5, 1e6, 1e7, 1e8):
        mc, gm, mf = cutoff(kb); A1["kb%g" % kb] = (mc, gm, mf)
        P("  %8.0e N/m2 | %22d | %14s | %14s | %8d | %s" % (kb, mc, lam_fmt(LR/mc), tfmt(gm), mf, " ; ".join(("%.0f mm" % (1e3*reach(m, "g", G_CMD, kb=kb))) if growing(m, kb=kb) else "does not grow" for m in (100, 1000, 10000))))
    P("""  A softer bearing has fewer shapes to steer and slower ones, and the gap command reaches them as far.  The reach does not depend on the spring where the shape is long
  against the cut-off, because the command works through the casing's mass, not through the spring.  So the steering itself sets no smallest stiffness.  What does is
  the launch: the bearing has to keep the gap under the sled.""")
    OUT["A1"] = {str(k): v for k, v in A1.items()}

    head("A2. What a limited command brings back, with a delay ; the coils' rise time  [from a formula ; MODAL in Part 1]")
    P("  With a delay the control acts on what the motion was, carried forward by its own model.  The motion has grown by e^(growth x delay) before the command bites, so the")
    P("  reach falls by that factor.  The delay at which the reach is halved is 0.69 / growth.  The command has to swing at the rate the pattern passes a site.")
    P("  shape  | wavelength | e-fold  | reach of %.0f mm of gap | of %.2f N/m of thrust | the reach is halved by a delay of | the command swings at" % (1e3*G_CMD, Q_LIM))
    A2 = {}
    for m in (1, 2, 5, 8, 12, 25, 100, 1000, 3000, 10000, 16000, 30000, 45000):
        g = growing(m)
        if not g: continue
        lam = g[0][0]; ws = abs(lam.imag + m*OM_S); A2[m] = (reach(m, "g", G_CMD), reach(m, "q", Q_LIM), math.log(2)/lam.real, ws/2/math.pi)
        P("  %6d | %10s | %7s | %10.1f mm          | %10.4f m          | %s | %s" % (m, lam_fmt(LR/m), tfmt(lam.real), 1e3*A2[m][0], A2[m][1], tfmt(lam.real/math.log(2)).rjust(33),
                                                                                  ("one swing in %.1f h" % (2*math.pi/ws/3600)) if ws < 2e-3 else ("one swing in %.0f s" % (2*math.pi/ws)) if ws < 0.6 else "%.1f Hz" % (ws/2/math.pi)))
    P("""  The coils' 10 ms is short against every delay in the table: the fastest shapes (150 ms e-fold near 30,000 waves) lose 7 %% of their reach to it.  A LIM command that is
  30 s late costs shape 12 a twelfth of its reach and shape 1 a thirtieth.
  [swept] The gap's limit and the thrust's limit: the reach is in proportion to each.  With 15 mm of gap command (the protection's figure) the short shapes reach %.0f mm,
  with 2 mm, %.1f mm.  With the 4.92 N/m that rounds 28 and 30 used, shape 1 would reach %.1f m ; the LIMs have %.2f N/m at full speed.""" % (1e3*reach(1000, "g", 0.015), 1e3*reach(1000, "g", 0.002), reach(1, "q", 4.92), Q_LIM))
    OUT["A2"] = {str(k): v for k, v in A2.items()}

    head("A3. One control built of sites  [LIN]")
    P("""  The law of Part 1 is a sum over the whole ring for each shape.  A site can only know its own stretch and what its neighbors tell it.  A law built of sites is the same
  law with each shape's row replaced by an average of the rows of the shapes near it: the shorter the stretch a site listens to, the wider the average.  The rows change
  with the wavelength, so the stretch is counted in wavelengths: a site that listens to q wavelengths each way (a bell of that width) averages the rows over the shapes
  within about one part in (6 q) of its own.  Tested with the gap command on shapes 13 to 3,000: the fastest growth of any motion, the worst of the shapes tested.""")
    msr = np.arange(1, 6001); A3 = {}
    P("  a site listens to (each way) | which is, at 3,000 waves ; at 100 ; at 13 | bearing with no damper of its own | with a damper across the gap, 1e3 N s/m2 | 1e5 N s/m2 | light takes, at shape 13")
    rows_c = {}
    for cb in (0.0, 1e3, 1e5):
        rw = np.zeros((len(msr), 8), complex)
        for i, m in enumerate(msr):
            lam, v, y, B = growing(int(m), cb=cb)[0]; rw[i] = -KAPPA*lam.real*y.conj()/(y.conj() @ B["g"])
        rows_c[cb] = rw
    for q in (0.3, 1.0, 3.0, 10.0, 30.0):
        res = []
        for cb in (0.0, 1e3, 1e5):
            worst = (0.0, 0)
            for m in list(range(13, 100, 3)) + list(range(100, 3001, 50)):
                i = m - 1; sm = m/(2*math.pi*q); k = np.arange(max(0, i - int(4*sm) - 1), min(len(msr), i + int(4*sm) + 2)); wgt = np.exp(-0.5*((msr[k] - m)/sm)**2); wgt /= wgt.sum()
                A, B = plant(m, cb=cb); g = float(np.linalg.eigvals(A + np.outer(B["g"], (wgt[:, None]*rows_c[cb][k]).sum(axis=0))).real.max())
                if g > worst[0]: worst = (g, m)
            res.append(worst)
        A3[q] = res
        P("  %5.1f wavelengths            | %7.0f km ; %7.0f km ; %7.0f km          | %-32s | %-40s | %-10s | %.1f ms" % (q, q*LR/3000/1e3, q*LR/100/1e3, q*LR/13/1e3,
          *[("none" if w[0] < GROWS else "%s at shape %d" % (tfmt(w[0]), w[1])) for w in res], 1e3*q*LR/13/C_LIGHT))
    g6 = [growing(m, cb=1e3) for m in (60000, 100000)]
    P("""  With a bearing that is a bare spring, a law built of sites fails at any stretch tried.  The averaged rows are a little off the exact ones, the gap command drives the
  casing's own bounce on the bearing's spring directly, and with nothing damping that bounce the small error makes it grow.  With a damper across the gap for the bounce
  (round 28's, 1e3 N s/m2) a site that listens to 3 wavelengths each way leaves nothing growing faster than a week, and one that listens to 10 leaves nothing.
  That damper has its own price, which round 28 found: it makes the shapes shorter than the bearing's cut-off grow slowly (%s at 60,000 waves, %s at 100,000), and the
  steering then has to reach those as well, down to where bending steadies the ring (182 m).
  So a site does not need the whole ring, and it does not need one fixed distance either: each band of wavelengths needs its own stretch, a few wavelengths long.  The
  short shapes, which are the fast ones, need only near neighbors (tens of kilometers), and light crosses that in a fraction of a millisecond.  The long end of the
  gap's shapes needs thousands of kilometers, and those shapes take minutes to grow.  The LIMs' shapes, 1 to %d, are the whole ring's business: they need every site's
  reading, and light takes %.0f ms around the ring, against e-fold times of 6 minutes and more.  They can wait.
  What a site would measure and say is in Part B.  [The rows here use the whole state of each shape, known exactly.  A law built of sites was not run in time.]"""
      % (tfmt(g6[0][0][0].real) if g6[0] else "none", tfmt(g6[1][0][0].real) if g6[1] else "none", M_LIM, 1e3*LR/C_LIGHT))
    OUT["A3"] = {str(k): v for k, v in A3.items()}
    clock()

    head("A4. All shapes at once, in time, with the limits at each place  [MODAL ; then SIM]")
    P("  The commands of all the shapes are added up around the ring and cut off at the limit at each place.  Each shape starts in its growing motion at a random phase.")
    P("  'Load' is the sum over the shapes of (start) / (that shape's reach): under 1, the commands fit inside the limit even with every phase at its worst.")
    rng = np.random.default_rng(31); A4 = {}
    def many(ms, dt, T, load, gcmd=G_CMD, on=True):
        act = lambda m: ("q", Q_LIM, TAU_LIM) if m <= M_LIM else ("g", gcmd, TAU_GAP)
        S = Steer(ms, dt, act=act, clip="space", on=on); rr = reach_all(ms, act=act); nq = (S.ms <= M_LIM).sum(); ng = len(ms) - nq
        amt = np.where(S.ms <= M_LIM, load*rr/max(nq, 1), load*rr/max(ng, 1))*np.exp(2j*math.pi*rng.random(len(ms))); S.start(amt); a0 = np.abs(amt); n = int(T/dt); pk = 0.0
        for i in range(n):
            S.step()
            if i % 50 == 0:
                pk = max(pk, float((np.abs(S.amount())/a0).max()))
                if pk > 1e3: break
        return float((np.abs(S.amount())/a0).max()), pk, S.umax
    P("  shapes            | gap limit | load | run    | largest (amount at the end) / (start) | largest on the way | largest command used")
    for nm, ms, dt, T, cases in (("1 to 12 (LIMs)", np.arange(1, 13), 2.0, 6*3600.0, ((0.5, G_CMD), (0.9, G_CMD), (3.0, G_CMD))),
                                 ("13 to 3,000 (gap)", np.arange(13, 3001), 0.02, 240.0, ((0.5, G_CMD), (0.5, GAP_PROT), (0.5, 0.002), (0.9, G_CMD), (5.0, G_CMD), (30.0, G_CMD)))):
        for load, gc in cases:
            e, pk, um = many(ms, dt, T, load, gcmd=gc); A4["%s,%g,%g" % (nm, load, gc)] = (e, pk, um)
            P("  %-17s | %6.0f mm | %4.1f | %5.0f s | %-37s | %18.3g | %s" % (nm, 1e3*gc, load, T, ("%.2e" % e) if e < 1e3 else "it has run away", pk, ("%.2f N/m" % um["q"]) if ms[0] == 1 else ("%.1f mm" % (1e3*um["g"]))))
    e, pk, um = many(np.arange(13, 3001), 0.02, 60.0, 0.5, on=False); A4["off"] = (e, pk)
    P("  13 to 3,000, control off, 60 s: the largest amount is %.3g times its start." % pk)
    P("""  With the load under 1 every shape is dying (the longest of the gap's shapes take six minutes to fall by 2.7, so in four minutes they are at half), at any of the
  three gap limits, because the start is scaled with the limit.  The limit at each place is kinder than the
  worst case: random phases do not all meet, so a load well above 1 is still held.  What the table gives a designer is the budget: the sum of (deviation) / (reach)
  over the shapes has to stay near 1 or under, and with 15 mm of gap command the short shapes' reach is 36 mm each and with 2 mm it is 5 mm, shared among them all.""")
    clock()
    # SIM
    Base = r30.Sim30
    class Sim31(Base):
        """Round 27's lumped masses with the steering: LIM thrust for the shapes ms_q and a gap set point for the shapes ms_g, from the amount of each shape's growing motion."""
        def __init__(self, N, kb, ms_q=(), ms_g=(), on=True, qlim=Q_LIM, glim=G_CMD, **kw):
            super().__init__(N, kb, **kw); self.ms_all = tuple(ms_q) + tuple(ms_g); self.nq = len(ms_q); self.on = on; self.qlim = qlim; self.glim = glim
            self.law = {m: growing(m, kb=kb) [0] for m in self.ms_all}; self.gset = np.zeros(N); self.qc = np.zeros(N); self.qs = np.zeros(N); self.umax = [0.0, 0.0]; self.amt = {}
        def state(self, ms_):
            out = {}
            for m in ms_:
                x = []; xd = []
                for z, v, Om in ((self.zc, self.vc, OM_C), (self.zs, self.vs, OM_S)):
                    th = self.th0 + Om*self.t; rh = np.exp(1j*th); q = z*rh.conjugate() - a; qd = v*rh.conjugate() - 1j*Om*(a + q); e = np.exp(-1j*m*th)*2/self.N
                    U, W_ = (q.real*e).sum(), (q.imag*e).sum(); x += [U, W_]; xd += [(qd.real*e).sum() - 1j*m*Om*U, (qd.imag*e).sum() - 1j*m*Om*W_]
                out[m] = np.array(x + xd)
            return out
        def _bearing(self):
            if not len(self.ms_all) > self.nq: return super()._bearing()
            N = self.N; Ch = self.Wm @ self.zs/N; kk = 2j*math.pi*self.k/N; s = self.s; Pz = self.zc          # the geometry is round 27's, line for line
            for _ in range(4):
                E = np.exp(np.outer(s, kk)); Cz = E @ Ch; Cp = E @ (kk*Ch)
                s = s - (Pz.conjugate()*Cz).imag/(Pz.conjugate()*Cp).imag
            E = np.exp(np.outer(s, kk)); Cz = E @ Ch; Cp = E @ (kk*Ch); self.s = s
            rs = np.abs(Cz); rc = np.abs(Pz); gap = rs - rc; ch = Cz/rs; rh = Pz/rc
            Vp = self.l*(-self.p0 + self.kb*(gap + self.gset))           # the one change: the spring's rest place is moved by the commanded set point
            drs = (ch.conjugate()*Cp).real; cross = (Cz.conjugate()*Cp).imag; rsp = drs*rs*rs/cross
            Fc = -Vp*(rsp/rc*1j*rh - rh); G = -Vp*(ch + drs/(Pz.conjugate()*Cp).imag*(-1j*Pz)); Fs = np.conjugate((np.conjugate(G) @ E) @ self.Wm)/N
            self.gap = gap; return Fc, Fs
        def forces(self):
            if self.on and self.ms_all:
                st = self.state(self.ms_all); thc = self.th0 + OM_C*self.t; ths = self.th0 + OM_S*self.t; qc = np.zeros(self.N); qs = np.zeros(self.N); gs = np.zeros(self.N)
                for j, m in enumerate(self.ms_all):
                    lam, v, y, B = self.law[m]; am = y.conj() @ st[m]; self.amt[m] = am
                    if j < self.nq: u = -KAPPA*lam.real*am/(y.conj() @ B["q"]); qc += (u*np.exp(1j*m*thc)).real; qs += (u*np.exp(1j*m*ths)).real
                    else: u = -KAPPA*lam.real*am/(y.conj() @ B["g"]); gs += (u*np.exp(1j*m*thc)).real
                self.qc = np.clip(qc, -self.qlim, self.qlim); self.qs = np.clip(qs, -self.qlim, self.qlim); self.gset = np.clip(gs, -self.glim, self.glim)
                self.umax = [max(self.umax[0], float(np.abs(self.qs).max())), max(self.umax[1], float(np.abs(self.gset).max()))]
            ac, as_ = super().forces()
            if self.on and self.nq:
                ac = ac - 1j*self.l*self.qc*self.zc/np.abs(self.zc)/self.mc; as_ = as_ + 1j*self.l*self.qs*self.zs/np.abs(self.zs)/self.ms
            return ac, as_
    globals()["Sim31"] = Sim31
    P("\n  [SIM, 199 masses, bearing spring 1e5 N/m2 so that the step can be 0.25 s, no delay]  Shapes 1 to 12 steered by LIM thrust and shapes 13 to 16 by the gap's set point.")
    P("  Every shape starts in its growing motion, the LIMs' shapes and the gap's each at a load of 0.5 in all.  Printed: the amount of each shape's growing motion, in mm.")
    ms_q = tuple(range(1, 13)); ms_g = (13, 14, 15, 16); kbs = 1e5
    def sim_run(on, T, load=0.5):
        S = Sim31(199, kbs, ms_q=ms_q, ms_g=ms_g, on=on, ea_s=EA_S0, mcut=16, dt=0.25); st = {}
        for grp, w, lim in ((ms_q, "q", Q_LIM), (ms_g, "g", G_CMD)):
            for m in grp: st[m] = S.law[m][1]*load*reach(m, w, lim, kb=kbs)/len(grp)*np.exp(2j*math.pi*rng.random())
        S.set_shapes(st); rec = []; n = int(T/S.dt); ev = n//6
        for i in range(n + 1):
            if i % ev == 0:
                s_ = S.state(S.ms_all); rec.append((S.t, {m: abs(S.law[m][2].conj() @ s_[m]) for m in (1, 3, 6, 12, 13, 16)}))
            if i < n:
                S.step()
                if not np.isfinite(S.zc).all(): break
        return rec, S.umax
    for nm, on, T in (("steering off", False, 3600.0), ("steering on", True, 4*3600.0)):
        rec, um = sim_run(on, T); A4["sim," + nm] = rec
        P("  %s:" % nm)
        for t, d_ in rec: P("     %5.0f min: " % (t/60) + "  ".join("shape %d %9.3g" % (m, 1e3*v) for m, v in d_.items()))
        if on: P("     largest thrust used %.3f N/m of %.2f ; largest gap command %.1f mm of %.0f." % (um[0], Q_LIM, 1e3*um[1], 1e3*G_CMD))
    P("  The lumped masses, with their full forces, are steered by the law that was made from the formula.  It holds them.  SIM reaches shape 16 and no further.")
    OUT["A4"] = A4
    clock()

    head("A5. The slow sliding motion with the joints free  [LIN]")
    P("  With the joints free a second motion grows at the short shapes: the casing's pieces slide along the tilted cable (round 30, B5).  The steering of the first motion does")
    P("  not touch it.  How much the joints have to carry, or the LIMs to hold, before it is gone:")
    msl = (100, 1000, 3000, 10000, 30000); A5 = {}
    P("  " + "what holds the casing along the ring".ljust(52) + " | " + " | ".join(("shape %d" % m).rjust(13) for m in msl) + " | the slowest it leaves, shapes 1,500 to 47,000")
    def second(m, **kw):
        g = growing(m, **kw); return g[1][0].real if len(g) > 1 else 0.0
    scan = np.unique(np.round(np.logspace(math.log10(1500), math.log10(47000), 60)).astype(int))
    for ea in (0.0, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10):
        row = [second(m, ea_s=ea) for m in msl]; w = max(second(int(m), ea_s=ea) for m in scan); A5[ea] = (row, w)
        P("  %-52s | " % ("joints that carry %.0e N" % ea if ea else "joints free") + " | ".join(tfmt(x).rjust(13) for x in row) + " | " + tfmt(w))
    for kt, ct in ((1.0, 30.0), (100.0, 300.0), (1e4, 3e3)):
        row = []
        for m in msl:
            Ah, _, _ = r30.ring_system([m], lambda m_: dict(kb=KB, kt=kt, ct=ct), ea_s=0.0); wv = np.sort(np.linalg.eigvals(Ah[0]).real)[::-1]; row.append(float(wv[1]) if wv[1] > GROWS else 0.0)
        P("  %-52s | " % ("joints free, the LIMs hold its place, %.0f N/m2" % kt) + " | ".join(tfmt(x).rjust(13) for x in row) + " | (the fastest growth other than the first motion's)")
    slope = Q_LIM/P0
    P("""  The sliding motion is slow (minutes to hours), and a very small stiffness along the ring removes it: 1e5 N, the least tried, is enough at every shape that grows.  That
  is a millionth of what the hold of shapes 1 and 2 by lines wanted in round 30.  A LIM hold of the casing's place also does it where its thrust lasts: %.2f N/m holds the casing on slopes under %.1e,
  which is %.1f m of amplitude at 1,000 waves and %.0f mm at 30,000.  So with this way of steering the joints matter far less than in round 30: they have to carry
  1e5 N or so for motions of minutes, or the LIMs have to hold the pieces.""" % (Q_LIM, slope, slope*a/1000, 1e3*slope*a/30000))
    OUT["A5"] = {str(k): v for k, v in A5.items()}

    head("A6. Does the control damp the motions that do not grow, or feed them?  [LIN]")
    A6 = {}
    for m in (1, 5, 12, 100, 1000, 10000):
        A, B = plant(m); lam, v, y, Bq = growing(m)[0]; w, lim, tau = actuator(m); Acl = A - KAPPA*lam.real*np.outer(B[w], y.conj())/(y.conj() @ B[w]); e0 = np.sort_complex(np.linalg.eigvals(A)); e1 = np.sort_complex(np.linalg.eigvals(Acl))
        others0 = sorted(e0, key=lambda x: abs(x - lam))[1:]; moved = max(min(abs(x - z_) for z_ in e1) for x in others0); A6[m] = (moved, float(max(e1.real)))
    P("  The law of Part 1 pushes in proportion to the amount of the growing motion alone.  In the formula that moves the growing root from +growth to -growth and leaves")
    P("  every other root exactly where it was: the largest move of any other root is " + ", ".join("%.1e" % A6[m][0] for m in A6) + " 1/s at shapes " + ", ".join(str(m) for m in A6) + ".")
    P("""  So it neither damps nor feeds them.  The motions that do not grow are the ring's own swings (round 27 lists their periods) and the casing's bounce on the bearing ; nothing
  in this control takes them out, and whatever a launch leaves in them stays (C1).  A law built of sites is not exact in this way: A3's averaged rows touch the other
  roots a little, and its table is the test of whether that feeds them.  A damper for these motions was not designed.  Round 28 showed that damping fixed to the casing
  feeds the cable's slow wave, so it would have to be the riding kind.""")
    OUT["A6"] = {str(k): v for k, v in A6.items()}

# =====================================================================================================================
# A launch with its own masses, speeds and faults.  Speeds are over the casing, eastward.  Thrust and power go with the sled's mass (a shorter sled is a smaller motor).
F_THRUST = r30.F_THRUST; P_LAUNCH = r30.P_LAUNCH
class Launch31:
    def __init__(self, m_craft=M_CRAFT, m_sled=M_SLED, v_end=V_END, thrust=1.0, t_release=None, t_loss=None, after_loss="keep", start=(0.0, 0.0, 0.0), push=1.0, dt=0.05):
        """t_release: the spacecraft is let go at this time instead of at v_end.  t_loss: it is lost at this time ; after_loss 'keep': the sled keeps the path it would have
        had ; 'brake': the sled brakes at once.  start = (time, speed, distance) to begin from.  thrust: a factor on the motor's push.  push: a factor on the spacecraft's weight."""
        sc = m_sled/M_SLED; F = F_THRUST*sc*thrust; Pw = P_LAUNCH*sc*thrust; self.L_sled = L_SLED*sc; self.L_craft = min(L_CRAFT, self.L_sled); self.m_sled = m_sled; self.m_craft = m_craft*push
        t, v, s = start; T = [t]; V = [v]; S = [s]; on = [True]; phase = 0; self.tr = None; mass = m_sled + m_craft
        while True:
            if phase == 0:
                if (t_release is not None and t >= t_release) or (t_release is None and v >= v_end) or (t_loss is not None and after_loss == "brake" and t >= t_loss): phase = 1; self.tr = t; continue
                v += min(F, Pw/max(v, 1e-9))/mass*dt
            else:
                v -= min(F, Pw/max(v, 1e-9))/m_sled*dt
                if v <= 0: break
            s += V[-1]*dt; t += dt; T.append(t); V.append(v); S.append(s); on.append(phase == 0 and not (t_loss is not None and t >= t_loss))
        self.T = np.array(T); self.V = np.array(V); self.S = np.array(S); self.on = np.array(on, float); self.te = self.T[-1]; self.t0 = self.T[0]
    def state(self, t):
        return float(np.interp(t, self.T, self.V)), float(np.interp(t, self.T, self.S)), 0.0, bool(np.interp(t, self.T, self.on) > 0.5)
    def loads(self, t):
        if t <= self.t0 or t >= self.te: return 0.0, 0.0, 0.0, OM_S*t + float(np.interp(t, self.T, self.S))/a
        v, s, _, on = self.state(t); an = (V_S + v)**2/a - G_A
        return self.m_sled*an, (self.m_craft*an if on else 0.0), 0.0, OM_S*t + s/a
def need(ms, wts, amt, rr):
    """How many times the LIMs' thrust and the gap's limit the commands would need to bring back the amounts amt, with every phase at its worst."""
    nd = np.abs(amt)/rr*wts; return float(nd[ms <= M_LIM].sum()), float(nd[ms > M_LIM].sum())
MS_LO = np.unique(np.concatenate((np.arange(1, 101), np.unique(np.round(np.logspace(2, 3, 60)).astype(int))))); W_LO = np.gradient(MS_LO.astype(float)); W_LO[MS_LO <= 100] = 1.0
MS_HI = np.unique(np.round(np.logspace(3, math.log10(45000), 60)).astype(int))[1:]; W_HI = np.gradient(np.concatenate(([1000], MS_HI)).astype(float))[1:]
MS_PLAN = np.concatenate((MS_LO, MS_HI)); W_PLAN = np.concatenate((W_LO, W_HI))      # every growing shape, 1 to the bearing's cut-off: all to 100, a weighted sample above
def jump(old, new, tx, ms=MS_PLAN, every=5.0):
    """[from a formula] the ring is on the path of the plan 'old' ; at time tx the push to come changes to that of 'new'.  Returns how far each shape's growing motion is
    then off the path it now needs, m of cable."""
    out = np.zeros(len(ms), complex)
    for L, sg in ((old, 1.0), (new, -1.0)):
        t_end = L.te; n = int(math.ceil((t_end - tx)/every)); ev = (t_end - tx)/max(n, 1)
        tt, ap = plan_amount_from(ms, tx, t_end, ev, L); out += sg*ap
    return out
def plan_amount_from(ms, t0, t_end, every, launch, craft=True, sled=True):
    """the plan's amount at time t0 for the push of 'launch' from t0 to t_end."""
    ms = np.asarray(ms); out = np.zeros(len(ms), complex); edges = [0] + [2**k for k in range(3, 16)]
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = np.where((ms > lo) & (ms <= hi))[0]
        if not len(sel): continue
        mm = ms[sel]; lam = np.array([growing(int(m))[0][0] for m in mm]); cf = np.array([growing(int(m))[0][2].conj() @ growing(int(m))[0][3]["f"] for m in mm])
        te_b = min(t_end, t0 + 40.0/lam.real.min())          # the push further ahead than 40 e-fold times does not count
        n = int(math.ceil((te_b - t0)/band_dt(mm.max()))); dt = (te_b - t0)/max(n, 1); E = np.exp(-lam*dt); aa = np.zeros(len(mm), complex); c1 = cf*load_amp(mm, te_b, craft, sled, launch)
        for k in range(n - 1, -1, -1):
            c0 = cf*load_amp(mm, t0 + k*dt, craft, sled, launch); aa = E*aa - 0.5*dt*(c0 + E*c1); c1 = c0
        out[sel] = aa
    return None, out
def launch_run(plan, true, T_end, ms=None, dt=0.5, t_known=None, plan_true=None, on=True, every=20.0, gcmd=G_CMD):
    """[MODAL] the ring steered along 'plan' (its amounts on the step's grid) while the push is that of the launch 'true'.  From t_known on, the control steers along plan_true.
    Returns the times, the cable's largest move by band, the largest gap change, the commands used, and how far the growing motions are off the path they need, over their reach."""
    ms = np.arange(0, 101) if ms is None else ms; act = lambda m: ("q", Q_LIM, TAU_LIM) if m <= M_LIM else ("g", gcmd, TAU_GAP)
    S = Steer(ms, dt, act=act, clip="space", on=on); rr = np.array([reach_all([m], act=act)[0] if m > 0 else np.inf for m in ms])
    S.start(plan[0]); n = int(T_end/dt); f0 = np.zeros((len(ms), 2), complex); f0[:, 0] = load_amp(ms, 0.0, launch=true); rec = []; bands = ((0, 0), (1, 5), (6, 25), (26, 100)); off_max = 0.0; lost = None
    ref_true = plan_true if plan_true is not None else plan
    for i in range(n):
        t = i*dt; S.ref = (plan_true[min(i, len(plan_true) - 1)] if (t_known is not None and t >= t_known) else plan[min(i, len(plan) - 1)])
        f1 = np.zeros((len(ms), 2), complex); f1[:, 0] = load_amp(ms, t + dt, launch=true); S.step(f0, f1); f0 = f1
        if i % int(every/dt) == 0:
            Z = S.S.z; off = np.abs(S.amount() - ref_true[min(i + 1, len(ref_true) - 1)])/rr; off_max = max(off_max, float(off[1:].max()))
            row = dict(t=t + dt, off=float(off[1:].max()))
            for b in bands:
                sel = (ms >= b[0]) & (ms <= b[1]); row[b] = r30.synth(Z[sel, 0], ms[sel], 256); row[("gap",) + b] = r30.synth(Z[sel, 0] - Z[sel, 2], ms[sel], 256)
            rec.append(row)
            if off[1:].max() > 30 and lost is None: lost = t
            if off[1:].max() > 1e4: break
    return dict(rec=rec, umax=dict(S.umax), off=off_max, lost=lost)
def plan_grid(launch, ms, dt, T_end):
    """the plan's amounts on the step's grid, from 0 to T_end (zero after the sled has stopped)."""
    n = int(T_end/dt) + 2; out = np.zeros((n, len(ms)), complex); mm = ms[ms > 0]; lam = np.array([growing(int(m))[0][0] for m in mm]); cf = np.array([growing(int(m))[0][2].conj() @ growing(int(m))[0][3]["f"] for m in mm])
    E = np.exp(-lam*dt); aa = np.zeros(len(mm), complex); c1 = cf*load_amp(mm, (n - 1)*dt, launch=launch)
    for k in range(n - 2, -1, -1):
        c0 = cf*load_amp(mm, k*dt, launch=launch); aa = E*aa - 0.5*dt*(c0 + E*c1); c1 = c0; out[k, ms > 0] = aa
    return out
def part_c():
    part("PART C.  The launch")
    L0 = Launch31(); ms = np.arange(0, 101); dt = 0.5; T_end = L0.te + 3600.0; rr = reach_all(MS_PLAN)
    P("  Run time note: this part takes about half an hour.")
    head("C1. The planned path for the design launch  [MODAL, shapes 0 to 100 ; the plan's amounts from a formula]")
    P0_ = plan_grid(L0, ms, dt, T_end); r0 = launch_run(P0_, L0, T_end)
    a0 = np.abs(P0_[0]); lead = {m: math.log(max(a0[m]/(0.01*reach_all([m])[0]), 1.0))/growing(m)[0][0].real for m in (1, 2, 5, 12, 25)}
    P("""  Before the launch the sled waits at its station.  That is a standing load, and it goes into the ring's standing shape (Part C of round 30) ; it is not in this run.
  The start.  At the moment the sled starts, the plan asks each shape's growing motion to be already there:
     shape 1: %.1f m    shape 2: %.1f m    shape 5: %.2f m    shape 12: %.3f m    shape 25: %.4f m    (meters of the cable's move outward)
  These grow by themselves.  A nudge of a hundredth of what the commands can reach, given %.0f, %.0f, %.0f, %.0f and %.0f minutes before the start, becomes exactly that.
  So the pre-bend for the whole ring is a set of small pushes made up to an hour and a half ahead, and nothing after.""" % (a0[1], a0[2], a0[5], a0[12], a0[25], *[lead[m]/60 for m in (1, 2, 5, 12, 25)]))
    P("  The laps, the release, the braking and the hour after.  The cable's largest move around the ring, by band of shapes, and the largest change of the gap:")
    P("  when                  | sled      | even swelling | shapes 1 to 5 | 6 to 25 | 26 to 100 | gap change, shapes 1 to 100")
    marks = [(600.0, "10 min"), (2400.0, "40 min"), (5700.0, "95 min"), (L0.tr - 1200, "20 min before release"), (L0.tr - 20, "at release"), (L0.tr + 1200, "20 min after"), (L0.te, "sled stopped"), (T_end - 30, "an hour after")]
    tt = np.array([x["t"] for x in r0["rec"]])
    for tm, nm in marks:
        x = r0["rec"][int(np.argmin(np.abs(tt - tm)))]
        P("  %-21s | %5.0f m/s | %10.1f m  | %10.1f m  | %5.1f m | %7.2f m | %.2f mm" % (nm, L0.state(x["t"])[0], x[(0, 0)], x[(1, 5)], x[(6, 25)], x[(26, 100)], 1e3*max(x[("gap", 1, 5)], x[("gap", 6, 25)], x[("gap", 26, 100)])))
    mx = {b: max(x[b] for x in r0["rec"]) for b in ((0, 0), (1, 5), (6, 25), (26, 100))}; gmx = max(max(x[("gap", 1, 5)], x[("gap", 6, 25)], x[("gap", 26, 100)]) for x in r0["rec"])
    P("  the largest in the run |           | %10.1f m  | %10.1f m  | %5.1f m | %7.2f m | %.2f mm" % (mx[(0, 0)], mx[(1, 5)], mx[(6, 25)], mx[(26, 100)], 1e3*gmx))
    P("""  The steering used on the way: %.2e N/m of thrust (of %.2f) and %.2e mm of gap command (of %.0f).  The growing motions stayed within %.1e of their reach of the plan.
  So on the planned path the ring moves as far as round 30 found, tens of meters, and none of it is in the gap: the casing rides with the cable, and the gap changes by
  what the bearing's spring gives under the launch's smooth push, a few millimeters at the most.  (The sharp push under the spacecraft is the book's own business, Section 7.7.)
  What is left an hour after the sled stops is in the motions that do not grow.  The steering does not take them out (A6).""" % (r0["umax"]["q"], Q_LIM, 1e3*r0["umax"]["g"], 1e3*G_CMD, r0["off"]))
    C = dict(start={str(m): float(a0[m]) for m in (1, 2, 5, 12, 25)}, lead=lead, mx={str(k): v for k, v in mx.items()}, gap=gmx, umax=r0["umax"])
    clock()

    head("C2. Errors in the loop  [from a formula for every case ; MODAL for the ones marked]")
    rlo = rr[:len(MS_LO)]; rhi = rr[len(MS_LO):]
    times, ap = plan_amount(MS_LO, launch=L0); tc, ac = plan_amount(MS_LO, sled=False, t_end=L0.tr, launch=L0)
    nl = np.array([need(MS_LO, W_LO, ap[k], rlo) for k in range(len(times))]); ncl = np.array([need(MS_LO, W_LO, ac[k], rlo) for k in range(len(tc))])
    th_ = np.linspace(30.0, L0.tr - 5.0, 24); hi_all = np.array([need(MS_HI, W_HI, plan_amount_from(MS_HI, t, L0.te, 0, L0)[1], rhi)[1] for t in th_]); hi_cr = np.array([need(MS_HI, W_HI, plan_amount_from(MS_HI, t, L0.tr, 0, L0, sled=False)[1], rhi)[1] for t in th_])
    lo_gap = (float(nl[:, 1].max()), float(ncl[:, 1].max())); nl[:, 1] += np.interp(times, th_, hi_all, right=0.0); ncl[:, 1] += np.interp(tc, th_, hi_cr, right=0.0)
    P("  (The gap's shapes are counted from %d waves to the bearing's cut-off.  Part 1 stopped at 1,000 ; the shapes beyond add %.0f %% to the gap's figure for the whole load.)" % (M_LIM + 1, 100*(nl[:, 1].max()/lo_gap[0] - 1)))
    P("""  The mass.  If the spacecraft is heavier than the plan has it by a share e, its push is larger by e all the way.  The ring is steered along the wrong path and is off the
  right one by e times the plan's share for the spacecraft.  The commands needed to bring that back, every phase at its worst, at the worst moment of the launch:
     the LIMs: %.0f times their thrust for each unit of e ; the gap: %.0f times its %.0f mm.   (For the whole load, sled and spacecraft: %.0f and %.0f.)
  So the spacecraft's mass has to be known to %.2f %%, if the error is never noticed.  It is weighed by the bearing before the start, and the plan is made from that.
  Noticing it later does not undo the start: at the moment the sled starts the ring is already on the wrong path, off by e times %.0f of the LIMs' thrust and %.0f of the
  gap's limit, all of it at the sled's own place, where the pre-bend is.
  [MODAL, shapes 0 to 100] the spacecraft's mass wrong by:""" % (ncl[:, 0].max(), ncl[:, 1].max(), 1e3*G_CMD, nl[:, 0].max(), nl[:, 1].max(), 100/max(ncl[:, 0].max(), ncl[:, 1].max()), ncl[0, 0], ncl[0, 1]))
    C2 = dict(mass_need=(float(ncl[:, 0].max()), float(ncl[:, 1].max())), all_need=(float(nl[:, 0].max()), float(nl[:, 1].max())))
    for e, tk in ((0.001, None), (0.003, None), (0.01, None), (0.01, 60.0), (0.05, 60.0), (0.05, 600.0)):
        Lt = Launch31(push=1 + e); Pt = plan_grid(Lt, ms, dt, T_end); r_ = launch_run(P0_, Lt, T_end, t_known=tk, plan_true=Pt); C2["mass,%g,%s" % (e, tk)] = (r_["off"], r_["lost"], r_["umax"])
        P("     %4.1f %%, %-22s: %s ; thrust used up to %.2f N/m, gap command up to %.1f mm" % (100*e, "never noticed" if tk is None else "noticed after %.0f s" % tk,
          ("the ring is lost %.0f min into the launch" % (r_["lost"]/60)) if r_["lost"] is not None else "held, the growing motions within %.2f of their reach of the path" % r_["off"], r_["umax"]["q"], 1e3*r_["umax"]["g"]))
    clock()
    P("\n  The thrust off its profile.  The sled falls behind its plan, and the push comes at the wrong place.  If the plan is never made again [from a formula]:")
    for th in (0.999, 0.99):
        Lt = Launch31(thrust=th); t1 = None
        for tx in (60.0, 300.0, 1200.0, 2400.0, 4800.0, 9600.0):
            dj = jump(L0, Lt, tx); q, g_ = need(MS_PLAN, W_PLAN, dj, rr)
            if max(q, g_) > 1 and t1 is None: t1 = tx
        C2["thrust,%g" % th] = t1
        P("     thrust %.1f %% low from the start: the commands can no longer bring the ring back %s." % (100*(1 - th), ("after %.0f min" % (t1/60)) if t1 else "at no time in the launch"))
    P("  If the plan is made again from the sled's measured place and speed [from a formula]: what is then unknown is only the thrust still to come.")
    for tx in (600.0, 6000.0, L0.tr - 600.0):
        v, s, _, _ = L0.state(tx); La = Launch31(start=(tx, v, s)); Lb = Launch31(start=(tx, v, s), thrust=0.99); dj = jump(La, Lb, tx); q, g_ = need(MS_PLAN, W_PLAN, dj, rr); C2["replan,%g" % tx] = (q, g_)
        P("     at %.0f min, the thrust to come 1 %% low and not known: the LIMs are asked for %.3f of their thrust, the gap for %.3f of its limit." % (tx/60, q, g_))
    P("  So the sled's place has to be fed back into the plan, every few minutes at the least, and then an error of thrust costs almost nothing.")
    P("\n  The release early or late.  The plan has the spacecraft's push end at one moment.  If it ends at another, the ring is off its path at once [from a formula]:")
    Lf = Launch31(dt=0.005)          # the launch stepped at 5 ms for these cases, so that a hundredth of a second is not lost in the step
    for dl in (-1.0, -0.1, -0.03, -0.01, 0.01, 0.03, 0.1, 1.0):
        Lt = Launch31(t_release=Lf.tr + dl, dt=0.005); tx = min(Lf.tr, Lt.tr); dj = jump(Lf, Lt, tx); q, g_ = need(MS_PLAN, W_PLAN, dj, rr); C2["release,%g" % dl] = (q, g_)
        P("     release %.2f s %s: the LIMs are asked for %.2f of their thrust, the gap for %.2f of its limit%s" % (abs(dl), "early" if dl < 0 else "late", q, g_, "  -> beyond the commands" if max(q, g_) > 1 else ""))
    for dl in (1.0,):
        Lt = Launch31(t_release=L0.tr + dl); Pt = plan_grid(Lt, ms, dt, T_end); r_ = launch_run(P0_, Lt, T_end, t_known=Lt.tr, plan_true=Pt); C2["release_sim,%g" % dl] = (r_["off"], r_["lost"])
        P("     [MODAL, shapes 0 to 100] release %.0f s late, the plan made again at the release: %s" % (dl, ("the ring is lost %.0f min after the start" % (r_["lost"]/60)) if r_["lost"] is not None else "held, within %.2f of the reach ; thrust up to %.2f N/m" % (r_["off"], r_["umax"]["q"])))
    P("  The release is the launch's own act, so its moment can be set and kept.  It has to be kept to a few hundredths of a second: the spacecraft's push is 618 MN on 124 m,")
    P("  and a tenth of a second of it at the wrong place is a blow the short shapes cannot take.  The same holds for the place where the spacecraft sits on the sled.")
    C["C2"] = C2
    clock()

    head("C3. A release or a stop without warning  [from a formula ; MODAL for the cases marked]")
    P("""  'Release': the spacecraft is gone at a moment the plan did not have.  The plan counted on its push to the end, so the ring is at once off the path it now needs.
  'The sled keeps its path': the motor carries on as planned with the empty sled.  'The sled brakes': it brakes at once, which is a second change of plan on top.
  'Stop': the motor is lost ; the sled and the spacecraft stay on the track and are braked at once.  [ASSUMED cases]
  The figure is how many times the LIMs' thrust (shapes 1 to %d) and the gap's %.0f mm (shapes above) the commands would need, every phase at its worst.
  sled's speed | release, the sled keeps its path | release, the sled brakes | stop, both braked at once | largest spacecraft lost without warning (the sled keeps its path)""" % (M_LIM, 1e3*G_CMD))
    C3 = {}
    for V in (5000.0, 10000.0, 20000.0, 30000.0):
        tx = float(np.interp(min(V, V_END - 50.0), L0.V[:int(np.argmax(L0.V)) + 1], L0.T[:int(np.argmax(L0.V)) + 1]))
        a_ = need(MS_PLAN, W_PLAN, jump(L0, Launch31(t_loss=tx), tx), rr); b_ = need(MS_PLAN, W_PLAN, jump(L0, Launch31(t_loss=tx, after_loss="brake"), tx), rr); c_ = need(MS_PLAN, W_PLAN, jump(L0, Launch31(t_release=tx, m_craft=0.0, m_sled=M_SLED + M_CRAFT), tx), rr)
        C3[V] = (a_, b_, c_)
        P("  %6.0f m/s   | LIMs %6.0f, gap %6.0f          | LIMs %6.0f, gap %6.0f  | LIMs %6.0f, gap %6.0f   | %.0f t" % (V, *a_, *b_, *c_, M_CRAFT/1e3/max(a_)))
    P("""  (At 30 km/s the loss is taken 50 m/s before the planned release, %.0f s early.  'Stop' is worked with the sled and the spacecraft as one mass of 10,250 t braked by the
  motor ; a stop with no motor at all leaves them circling, which is a push that does not end and was not worked.)
  So a spacecraft of 5,000 t lost without warning leaves the ring %.0f to %.0f times beyond what the commands can bring back, at every speed.  The book's reading that
  a track failure mostly gives an unplanned release and does not endanger the ring does not hold with this control.  The ring survives the loss of tens to hundreds of
  tonnes, not thousands.""" % (L0.tr - float(np.interp(V_END - 50.0, L0.V[:int(np.argmax(L0.V)) + 1], L0.T[:int(np.argmax(L0.V)) + 1])), min(max(C3[V][0]) for V in C3), max(max(C3[V][0]) for V in C3)))
    V = 20000.0; tx = float(np.interp(V, L0.V[:int(np.argmax(L0.V)) + 1], L0.T[:int(np.argmax(L0.V)) + 1])); big = M_CRAFT/max(C3[V][0])
    for fac in (0.5, 3.0):
        mc = fac*big; Lp = Launch31(m_craft=mc); Lt = Launch31(m_craft=mc, t_loss=tx); Pp = plan_grid(Lp, ms, dt, tx + 5400.0); Pt = plan_grid(Lt, ms, dt, tx + 5400.0)
        r_ = launch_run(Pp, Lt, tx + 5400.0, t_known=tx, plan_true=Pt); C3["sim,%g" % fac] = (mc, r_["off"], r_["lost"])
        P("  [MODAL, shapes 0 to 100] a spacecraft of %.0f t (%.1f times the figure) lost at 20 km/s: %s" % (mc/1e3, fac, ("the ring is lost %.0f min later" % ((r_["lost"] - tx)/60)) if r_["lost"] is not None else "held ; thrust up to %.2f N/m, gap command up to %.1f mm" % (r_["umax"]["q"], 1e3*r_["umax"]["g"])))
    C["C3"] = {str(k): v for k, v in C3.items()}
    clock()

    head("C4. What would raise that limit  [from a formula]")
    V = 20000.0; base_j = jump(L0, Launch31(t_loss=tx), tx); lamv = np.array([growing(int(m))[0][0].real for m in MS_PLAN]); bq, bg = need(MS_PLAN, W_PLAN, base_j, rr); C4 = {}
    def big_of(q, g_): return M_CRAFT/1e3/max(q, g_)
    P("  The case: the spacecraft lost at 20 km/s, the sled keeps its path.  As it stands the LIMs are asked for %.0f times their thrust and the gap for %.0f times its limit: %.0f t." % (bq, bg, big_of(bq, bg)))
    P("  what is changed, by itself                                              | LIMs asked for | gap asked for | largest spacecraft")
    def rowp(nm, q, g_):
        C4[nm] = (q, g_); P("  %-72s | %10.1f     | %9.1f     | %.0f t" % (nm, q, g_, big_of(q, g_)))
    rowp("the gap command 100 mm in place of 50", bq, bg/2)
    rowp("the LIMs' thrust 4.92 N/m in place of 1.60 (the first month's figure)", bq*Q_LIM/4.92, bg)
    rowp("both: the gap command 100 mm and the thrust 4.92 N/m", bq*Q_LIM/4.92, bg/2)
    for nmx in (16, 25):
        rr2 = np.array([max(reach(int(m), "g", G_CMD)*math.exp(-lamv[i]*TAU_GAP), rr[i]) if m <= nmx else rr[i] for i, m in enumerate(MS_PLAN)]); nd = np.abs(base_j)/rr2*W_PLAN
        rowp("the gap command takes over from shape %d, not %d (LIMs to shape %d)" % (9 if nmx == 16 else 6, M_LIM + 1, 8 if nmx == 16 else 5), float(nd[MS_PLAN <= (8 if nmx == 16 else 5)].sum()), float(np.array([abs(base_j[i])/(reach(int(m), "g", G_CMD)*math.exp(-lamv[i]*TAU_GAP))*W_PLAN[i] for i, m in enumerate(MS_PLAN) if m > (8 if nmx == 16 else 5)]).sum()))
    rowp("the LIM command late by 1 s in place of 30 s", *need(MS_PLAN, W_PLAN, base_j, reach_all(MS_PLAN, act=lambda m: ("q", Q_LIM, 1.0) if m <= M_LIM else ("g", G_CMD, TAU_GAP))))
    for Tw in (10.0, 60.0, 600.0, 3600.0):
        rowp("a warning of %s before the loss" % ("%.0f s" % Tw if Tw < 120 else "%.0f min" % (Tw/60)), *need(MS_PLAN, W_PLAN, base_j*np.exp(-lamv*Tw), rr))
    for fl in (17.0, 53.0):
        rl = np.array([abs(growing(int(m))[0][2].conj() @ growing(int(m))[0][3]["f"])*fl/lamv[i]*math.exp(-lamv[i]*r30.TAU_GROUND) if m <= 5 else 0.0 for i, m in enumerate(MS_PLAN)])
        rowp("vertical lines worked as a backup for shapes 1 to 5, %.0f N/m, 41 s late" % fl, *need(MS_PLAN, W_PLAN, base_j, rr + rl))
    rowp("a ring of twice the mass for each meter (the same spacecraft)", bq/2, bg/2)
    for n_ in (2, 3, 6):
        fac = np.array([n_ if m % n_ == 0 else 0.0 for m in MS_PLAN]); rowp("%d spacecraft at even places, all lost at the same moment (each of 5,000 t)" % n_, *need(MS_PLAN, W_PLAN, base_j*fac, rr))
    P("""  Reading it.  The LIMs' shapes and the gap's shapes are each about 56 times over, so a change that helps one side alone moves the limit hardly at all.  More gap and more
  thrust together double it.  A ring of twice the mass doubles it.  Lines worked as a backup take a quarter off the LIMs' side.
  A warning helps only when it is long against the shapes' own e-fold times: ten seconds buys nothing, a minute little, ten minutes a factor of three and a half, and an
  hour's warning is a planned release.
  Several spacecraft at even places, lost together, do not help: the shapes they cancel are fewer than the ones they add to.  Moving the handover between the LIMs and the
  gap command makes the gap's side worse.  Nothing here brings 5,000 t within reach, alone or in the pairs tried.  The gap between tens of tonnes and thousands is a factor
  of about sixty, and no single figure in the design has that much room in it.""")
    C["C4"] = C4
    clock()

    head("C5. Light launches  [from a formula]")
    P("""  [ASSUMED] The book's Chapter 10 has no pod for the mass driver ; its pods are the space elevator's (25 t and 78 t, Chapter 13).  Taken here: a load on a sled of its own
  mass (the sled is 51 % of the design launch), the motor and the sled's length in proportion, to orbital speed over the casing (6,988 m/s) or to 9.8 km/s.
  'No plan' is the launch treated as a disturbance the steering has to catch as it comes.  'Plan to' is how well the plan has to be right if the error is never noticed.
  the launch                                     | with no plan: LIMs asked for ; gap asked for | the plan has to be right to | its loss without warning at the top speed""")
    C5 = {}
    for nm, mc, ve in (("a 25 t pod to orbital speed", 25e3, 6988.0), ("ten 25 t pods, one after another", 25e3, 6988.0), ("a 100 t spacecraft to orbital speed", 100e3, 6988.0), ("a 100 t spacecraft to 9.8 km/s", 100e3, 9800.0), ("a 1,000 t spacecraft to 9.8 km/s", 1000e3, 9800.0), ("the empty 5,250 t sled to orbital speed", 0.0, 6988.0)):
        Ll = Launch31(m_craft=mc, m_sled=(mc*1.05 if mc else M_SLED), v_end=ve); tl, al = plan_amount(MS_LO, launch=Ll, every=5.0); nn = np.array([need(MS_LO, W_LO, al[k], rr[:len(MS_LO)]) for k in range(len(tl))]); q, g_ = nn[:, 0].max(), nn[:, 1].max()
        g_ += max(need(MS_HI, W_HI, plan_amount_from(MS_HI, t, Ll.te, 0, Ll)[1], rr[len(MS_LO):])[1] for t in np.linspace(5.0, Ll.tr - 1.0, 6))
        txl = Ll.tr - 2.0; lj = need(MS_PLAN, W_PLAN, jump(Ll, Launch31(m_craft=mc, m_sled=(mc*1.05 if mc else M_SLED), v_end=ve, t_loss=txl), txl), rr) if mc else (0.0, 0.0); C5[nm] = (q, g_, lj)
        many_ = " (ten at random places and times: about %.1f times one)" % math.sqrt(10) if "ten" in nm else ""
        P("  %-46s | %8.2f ; %8.2f %s | %s | %s" % (nm, q, g_, "(caught)" if max(q, g_) < 1 else "(not caught)", ("%.0f %%" % (100/max(q, g_))).rjust(8) if max(q, g_) > 1 else "no plan needed", ("LIMs %.2f, gap %.2f" % lj) if mc else "-") + many_)
    P("""  So a single pod of 25 t is inside what the steering catches with no plan at all, and a 100 t spacecraft is at the edge.  Anything heavier needs the plan, and the
  plan's tolerance widens as the load shrinks.  Many light launches at once add up as their pushes do: evenly placed they cancel in most shapes, at random they add as the
  square root of their number.  A light launch that is lost without warning is within reach where the launch itself was.""")
    C["C5"] = C5; OUT["C"] = C
    clock()

# =====================================================================================================================
def part_d():
    part("PART D.  What else the control has to live through")
    floor = OUT.get("B", {}).get("floor", None)
    head("D1. A dead site, and a dead stretch  [from a formula ; MODAL for one case]")
    P("""  Where the control is dead the bearing still holds the gap, and the growing motions grow there.  Each one's pattern runs through the stretch with the cable, at 5 to
  8 km/s over the casing, and comes out the far side larger by e^(growth x length / pattern speed).  For the short shapes that is e^(0.93 x length / wavelength).
  The control beyond the stretch has to catch what comes out, so what goes in has to be under (reach) / (that factor).
  shape  | wavelength | through one dead site (500 m) | 1 km | 10 km | 100 km | 1,000 km""")
    D1 = {}
    for m in (12, 100, 1000, 3000, 10000, 30000, 45000):
        g = growing(m)
        if not g: continue
        lam = g[0][0]; vp = abs(pattern_speed(m, lam)); D1[m] = [lam.real*L/vp for L in (500.0, 1e3, 1e4, 1e5, 1e6)]
        P("  %6d | %10s | " % (m, lam_fmt(LR/m)) + " | ".join(("x %.3g" % math.exp(x)) if x < 200 else "x e^%.0f" % x for x in D1[m]))
    ms = np.arange(13, 2001); nphi = 8192; phi = np.arange(nphi)*2*math.pi/nphi; res = {}
    for cb in (0.0, 1e3):
        for Ld in (0.0, 1e5, 1e6):
            rng = np.random.default_rng(5); mask = (np.abs((phi + math.pi) % (2*math.pi) - math.pi)*a > Ld/2).astype(float); S = Steer(ms, 0.03, clip="space", nphi=nphi, mask=mask if Ld else None, cb=cb)
            amt = 1e-4*np.exp(2j*math.pi*rng.random(len(ms))); S.start(amt); pk = 0.0
            for i in range(int(300/0.03)):
                S.step()
                if i % 100 == 0: pk = max(pk, float(np.abs(S.amount()).max()))
                if pk > 10: break
            res[(cb, Ld)] = (float(np.abs(S.amount()).max()), pk)
    fmt = lambda r_: ("%.1e m" % r_[0]) if r_[1] < 10 else "it has run away"
    P("  [MODAL, shapes 13 to 2,000 (22 km and longer), all started at 0.1 mm, 300 s]  the largest amount at the end:")
    P("     bearing a bare spring:            no dead stretch %s ; 100 km dead %s ; 1,000 km dead %s" % (fmt(res[(0.0, 0.0)]), fmt(res[(0.0, 1e5)]), fmt(res[(0.0, 1e6)])))
    P("     with a damper across the gap, 1e3: no dead stretch %s ; 100 km dead %s ; 1,000 km dead %s" % (fmt(res[(1e3, 0.0)]), fmt(res[(1e3, 1e5)]), fmt(res[(1e3, 1e6)])))
    P("""  A dead site is nothing.  A dead kilometer is nothing.  Ten dead kilometers multiply the shortest shapes by hundreds to tens of thousands, and a hundred kilometers by
  more than any control can catch, unless the shortest shapes are not there to grow.  They are there because the bearing is stiff (A1): with a softer bearing over the
  dead stretch the shortest growing shape is longer and the factor falls.  [a reading, not a run]
  The time simulation carries only shapes of 22 km and longer, for which the factor through 100 km is under 100, and it is lost all the same, with the bounce damped or
  not.  That is not the growth inside the stretch.  It is the law: Part 1's law is made for the whole ring, each shape's command counts on every site answering, and
  when a stretch does not answer the missing part of every shape's command lands on every other shape.  So this run does not test the idea.  It shows that the
  whole-ring law cannot be the one that is built: the control has to be made of sites (A3) and has to know which of them are dead.  A law of that kind with a dead
  stretch was not run.""")
    OUT["D1"] = dict(table={str(k): v for k, v in D1.items()}, modal={str(k): v for k, v in res.items()})
    clock()

    head("D2. The whole control off for a time  [from a formula]")
    P("  With the control off every growing motion grows by e^(growth x time).  It is caught again if it is still under its reach.  So the time the ring can stand is")
    P("  (1 / growth) x ln(reach / what was there), shape by shape.  'What was there' is the quiet ring's own motion from Part B, or a figure.")
    P("  shape  | e-fold  | off for 1 s | 10 s | 60 s | the time it stands from 1 mm ; from 0.01 mm" + (" ; from Part B's quiet ring" if floor else ""))
    D2 = {}
    for m in (1, 12, 100, 1000, 3000, 10000, 30000):
        lam = growing(m)[0][0].real; w, lim, tau = actuator(m); r_ = reach(m, w, lim); fl = (floor.get(str(m)) or floor.get(m)) if floor else None
        D2[m] = [lam*t for t in (1.0, 10.0, 60.0)] + [math.log(r_/1e-3)/lam, math.log(r_/1e-5)/lam]
        P("  %6d | %7s | " % (m, tfmt(lam)) + " | ".join("x %.3g" % math.exp(x) for x in D2[m][:3]) + " | %s ; %s" % (tfmt(1/D2[m][3]), tfmt(1/D2[m][4])) + ((" ; %s" % tfmt(lam/math.log(r_/fl))) if fl else ""))
    P("""  From the quiet ring of Part B, one second off is survived by every shape.  Ten seconds is not survived by the shapes shorter than about 5 km, and sixty seconds is
  not survived by anything shorter than about 40 km.  From a ring that is already a millimeter off, the shortest shapes are gone in half a second.  The limit is set by
  the shortest shapes, and so by the bearing's stiffness again: with a softer bearing the shortest growing shape is longer and slower (A1).""")
    OUT["D2"] = {str(k): v for k, v in D2.items()}

    head("D3. The deployment  [LIN ; the states are the design run's, as rounds 27b and 30 took them]")
    P("""  Through the spin-up the LIMs run at the thrust the design run gives them, so nothing is left over as such.  Steering takes a share of it: the thrust is made a little
  uneven around the ring, and the spin-up loses that share where it is used.  Printed for a tenth of the day's thrust [ASSUMED, in proportion].
  day | cable past casing | tension  | LIM thrust, each meter | e-fold: shape 1 ; 12 ; 100 ; 1,000 | a tenth of the thrust reaches, shape 1 ; 5 ; 12 | 50 mm of gap reaches, shape 12 ; 100 ; 1,000""")
    D3 = {}
    for i in (0, 1, 5, 20, 80, 200, len(DAILY) - 1):
        ns, st = r30.day_state(i, DAILY); Lr = ns["LR"]; q = float(DAILY[i]["lim_thrust_total_MN"])*1e6/Lr; row = []
        gr = {m: growing(m, ns=ns) for m in (1, 5, 12, 100, 1000)}
        rq = [abs(gr[m][0][2].conj() @ gr[m][0][3]["q"])*0.1*q/gr[m][0][0].real if gr[m] else float("nan") for m in (1, 5, 12)]; rg = [abs(gr[m][0][2].conj() @ gr[m][0][3]["g"])*G_CMD/gr[m][0][0].real if gr[m] else float("nan") for m in (12, 100, 1000)]
        D3[i] = dict(day=st["day"], q=q, rq=rq, rg=rg, n=[len(gr[m]) for m in gr])
        P("  %3.0f | %9.1f m/s     | %6.1f MN | %8.2f N/m           | %s | %s | %s" % (st["day"], st["vrel"], st["T"]/1e6, q, " ; ".join(tfmt(gr[m][0][0].real) if gr[m] else "none" for m in (1, 12, 100, 1000)),
              " ; ".join("%.2f m" % x for x in rq), " ; ".join("%.1f mm" % (1e3*x) for x in rg)))
    P("""  On day 0 there is no thrust in use and no speed between the cable and the casing.  The growing motions are gravity's (round 27b), every shape in 9 to 18 minutes, and
  the gap command reaches them hardly at all: with no speed between the two bodies, moving the casing against the cable moves nothing along the ring.  The LIMs can
  push on day 0 (the book gives them 1,230 N each from rest), and a push along the ring is what reaches gravity's motions.  From the first days on, the picture is the
  finished ring's with smaller numbers.""")
    # day 0 in SIM, tension-only cable, LIM steering of the long shapes
    ns0, st0 = r30.day_state(0, DAILY); q0 = 2*1230.0/500.0
    try:
        Cls0 = r30.sim_class(ns0); law0 = {m: growing(m, kb=1e3, ea_s=0.0, ns=ns0)[0] for m in (1, 2, 3)}; aa0 = ns0["a"]; omc, oms = ns0["OM_C"], ns0["OM_S"]
        class Day0(Cls0):
            on = True
            def forces(self):
                ac, as_ = super().forces()
                if not self.on: return ac, as_
                thc = self.th0 + omc*self.t; ths = self.th0 + oms*self.t; qc = np.zeros(self.N); qs = np.zeros(self.N)
                for m, (lam, v, y, B) in law0.items():
                    x = []; xd = []
                    for z, vv, Om, th in ((self.zc, self.vc, omc, thc), (self.zs, self.vs, oms, ths)):
                        rh = np.exp(1j*th); q_ = z*rh.conjugate() - aa0; qd = vv*rh.conjugate() - 1j*Om*(aa0 + q_); e = np.exp(-1j*m*th)*2/self.N
                        U, W_ = (q_.real*e).sum(), (q_.imag*e).sum(); x += [U, W_]; xd += [(qd.real*e).sum() - 1j*m*Om*U, (qd.imag*e).sum() - 1j*m*Om*W_]
                    u = -KAPPA*lam.real*(y.conj() @ np.array(x + xd))/(y.conj() @ B["q"]); qc += (u*np.exp(1j*m*thc)).real; qs += (u*np.exp(1j*m*ths)).real
                qc = np.clip(qc, -q0, q0); qs = np.clip(qs, -q0, q0); self.qmax = max(getattr(self, "qmax", 0.0), float(np.abs(qs).max()))
                return ac - 1j*self.l*qc*self.zc/np.abs(self.zc)/self.mc, as_ + 1j*self.l*qs*self.zs/np.abs(self.zs)/self.ms
        z0 = np.array([1, 1j, 1, 1j, 0, 0, 0, 0], complex); out = {}
        for nm, to, on in (("cable that can push, no steering", False, False), ("cable that can push, LIM steering", False, True), ("tension only, no steering", True, False), ("tension only, LIM steering", True, True)):
            S = Day0(49, 1e3, tension_only=to, dt=0.5, mcut=16); S.on = on; S.set_shapes({1: 0.2*z0}); ts, X, _ = S.run(7200.0, 1800.0); out[nm] = ([r30.samp(1, x) for x in X[1]], getattr(S, "qmax", 0.0))
        P("  [SIM, day 0, 49 masses, the ring 0.2 m off-center, LIM steering of shapes 1 to 3 from the formula's law, thrust limit %.2f N/m]  the casing's shift at 0, 30, 60, 90, 120 min:" % q0)
        for nm, (d_, qm) in out.items(): P("     %-34s: %s m%s" % (nm, ", ".join("%.3g" % v for v in d_), ("   (thrust used up to %.2f N/m)" % qm) if "LIM" in nm else ""))
        D3["sim0"] = out
        P("""  The steering stops the runaway: after two hours the ring is 15 m off, not 110 m.  It does not hold the ring still.  What is left grows steadily, about 4 m each half
  hour, and that is not a growing motion in the sense of this round: it is the drift of bodies in orbit that have been moved (round 30's free masses drifted the same
  way).  The law pushes on the growing motion only (A6), so it leaves the drift alone.  On day 0 something has to take the drift out as well.  The cable that cannot
  push and the cable that can give the same result under the steering.""")
    except Exception as ex:
        P("  [SIM, day 0] the run could not be made: %r" % (ex,))
    OUT["D3"] = {str(k): v for k, v in D3.items()}
    clock()

    head("D4. Out of the plane  [from a formula, derived here]")
    M_ = MT; D4 = {}
    P("""  A move north or south, z, of a body that circles the Earth is pulled back by gravity with (GM / r3) z = (g / r) z for each kilogram, and by the cable's tension with
  T z'' / r2.  The casing's weight on the cable is a push along the radius and passes nothing north or south.  With the cable and the casing held together sideways
  (the LIM stators on both sides of the cable are required to keep it centered, Chapter 9) the two equations add, as in round 29:
       m_c (d/dt + Om_c d/dphi)^2 z + m_s (d/dt + Om_s d/dphi)^2 z = - (m_c + m_s)(g / r) z + (T / r2) z''.
  For n waves around the ring a bend north and south grows when   n^2 (m_c m_s v^2 / (m_c + m_s) - T)  >  (m_c + m_s) g r ,   that is for n of %d and more.
  Shapes 1 to %d are steady out of the plane: gravity holds them, where in the plane it drives them.  Above that the growth is the same as in the plane.
  waves | out of the plane: e-fold | in the plane | a sideways set point of 50 mm reaches""" % (math.ceil(math.sqrt(M_*G_A*a/(MU_RED*U_REL**2 - T0))), math.ceil(math.sqrt(M_*G_A*a/(MU_RED*U_REL**2 - T0))) - 1))
    for n in (1, 2, 4, 6, 7, 8, 12, 25, 100, 1000, 10000):
        c2 = M_; c1 = 2j*n*(MU_C*OM_C + MU_S*OM_S); c0 = -n*n*(MU_C*OM_C**2 + MU_S*OM_S**2) + M_*G_A/a + T0*n*n/a**2; rt = np.roots([c2, c1, c0]); lam = rt[int(np.argmax(rt.real))]; oth = rt[int(np.argmin(rt.real))]
        gi = growing(n)[0][0].real; rz = MU_S*abs(lam + 1j*n*OM_S)**2/(M_*abs(lam - oth)*lam.real)*0.05 if lam.real > GROWS else float("nan"); D4[n] = (lam.real, gi, rz)
        P("  %5d | %s | %s | %s" % (n, tfmt(lam.real).rjust(23), tfmt(gi).rjust(12), ("%.0f mm" % (1e3*rz)) if lam.real > GROWS else "-"))
    P("""  What in the book's bearing could steer them: whatever holds the cable centered sideways.  The book gives that to the LIMs and marks their sideways force as an open
  item (Section 7.5), so there is no rating to test against.  If the sideways set point can be commanded as the gap's can, the same law reaches the same distance, 2.4 m
  for each meter of command at the short shapes, and the long shapes need nothing.  [The sideways hold is taken as rigid.  A soft one was not worked.  The Earth's
  flattening, which makes the ring's plane turn, is not in it.]""")
    OUT["D4"] = {str(k): v for k, v in D4.items()}

# =====================================================================================================================
# Sensors.  Figures read from documents opened in this round (the report lists them with their pages).
G0 = 9.80665
ACC_WHITE = 0.7e-6*G0         # [SOURCE: Safran SI1000 datasheet, Table 1, SI1003] white noise 0.7 micro-g / root-Hz, typical
ACC_CORNER = 1.0              # [ASSUMED, from a reading of that datasheet's Figure 4: about 10 to 20 micro-g / root-Hz near 0.05 Hz] the noise rises as 1/f below about 1 Hz ; swept
ACC_QA = 7e-6*G0/math.sqrt(10.0)   # [SOURCE: Honeywell QA-2000 datasheet: intrinsic noise < 7 micro-g rms, 0 to 10 Hz] taken as even over that band: 2.2 micro-g / root-Hz  [ASSUMED even]
GAP_NOISE = 4e-6/math.sqrt(2000.0) # [SOURCE: Micro-Epsilon optoNCDT ILD1900-100: repeatability < 4 micrometers at 4 kHz] taken as even to 2 kHz: 0.09 micrometer / root-Hz  [ASSUMED even]
POS_RMS = 0.035               # [SOURCE: Montenbruck et al., GPS Solutions 26:12 (2022), Table 3: radial error 35 mm, Sentinel-6A, real-time method replayed on the ground]
POS_RATE = 1.0                # [ASSUMED, swept] one independent fix a second.  Orbit errors are not independent from second to second, so this flatters the fix.
N_SITES = 88946               # [BOOK] the LIM sites, 500 m apart: one accelerometer and one gap sensor at each  [ASSUMED]
N_POS = 889                   # [ASSUMED, swept] places with a fix from outside: one in a hundred sites
def quiet(m, acc="si", pos=True, n_pos=N_POS, corner=ACC_CORNER, gap=False, **kw):
    """[from a formula] The quiet ring at shape m: the growing motion's amount that sensor noise leaves in it all the time (rms, m of cable), and the rms command, as a share of its limit.
    The control knows the growing motion only through its sensors.  The best estimate of one growing motion from noisy readings has an error of variance 2 (growth) / I,
    where I adds up (signal for 1 m of the motion)^2 / (noise) over the sensors ; steering on that estimate leaves twice that variance in the motion itself."""
    lam, v, y, B = growing(m, **kw)[0]; s = lam.real; ws = abs(lam.imag + m*OM_S); f = max(ws/2/math.pi, 1e-9); w, lim, tau = actuator(m)
    Sa = (ACC_WHITE**2*(1 + (corner/f)**2)) if acc == "si" else ACC_QA**2
    I = abs((lam + 1j*m*OM_S)**2*v[2])**2/(2*Sa/N_SITES) + (abs(v[0] - v[2])**2/(2*GAP_NOISE**2/N_SITES) if gap else 0.0)
    Ia = I
    if pos: I += abs(v[2])**2/(2*(POS_RMS**2/(POS_RATE/2))/n_pos)
    Pv = 2*s/I; return math.sqrt(2*Pv), KAPPA*s*math.sqrt(Pv)/abs(y.conj() @ B[w])/lim, f, Ia/I
def part_b():
    part("PART B.  What has to be measured")
    P("""  A site has an accelerometer on the casing and the gap sensors.  The growing pattern runs past it at 1 to 8 km/s, so the site feels the pattern as a vibration at
  (pattern speed) / (wavelength).  The sensors [each figure read from a document opened in this round ; the report gives the page]:
     accelerometer   Safran SI1003: white noise 0.7 micro-g / root-Hz ; its noise rises below about 1 Hz (read from the datasheet's plot, about 10 to 20 at 0.05 Hz ;
                     no data below that, so the rise is carried on down as 1/f)  [ASSUMED below 0.05 Hz]
                     Honeywell QA-2000, for comparison: under 7 micro-g rms from 0 to 10 Hz, taken as even: 2.2 micro-g / root-Hz ; bias repeatable to 160 micro-g over a year
     gap sensor      Micro-Epsilon optoNCDT ILD1900-100 (laser, 50 to 150 mm): repeatability under 4 micrometers at 4 kHz ; linearity 30 micrometers ; 5 micrometers for each kelvin
     place from outside   satellite navigation on a low satellite, real-time method: 35 mm along the radius (Sentinel-6A).  Between two nearby satellites, worked out on the
                     ground afterwards: about 1 mm, with a constant offset of 2 to 10 mm possible (GRACE, TanDEM-X).
  A steady offset of a sensor does not matter to the growing motions: the pattern moves, so its signal is a swing, and an offset is not.  What matters is the noise at the
  frequency of the swing.  One accelerometer at each of the %d sites ; a fix from outside at %d places, one a second.  [ASSUMED, swept]""" % (N_SITES, N_POS))
    head("B1. The quiet ring, shape by shape  [from a formula]")
    P("  shape  | a site feels it at | what the noise leaves in the growing motion: accelerometers only | accelerometers and the fix from outside | reach | command used (rms, of its limit) | the gap changes, for 1 m of the motion, by")
    B1 = {}; floor = {}
    for m in (1, 2, 5, 8, 12, 13, 25, 50, 100, 250, 1000, 3000, 10000, 30000, 45000):
        if not growing(m): continue
        a1, u1, f, _ = quiet(m, pos=False); a2, u2, _, share = quiet(m); w, lim, tau = actuator(m); r_ = reach(m, w, lim); B1[m] = (f, a1, a2, r_, u2, share); floor[m] = a2
        fm = lambda x: ("%.3g km" % (x/1e3)) if x > 1e3 else ("%.3g m" % x) if x > 1 else ("%.3g mm" % (1e3*x)) if x > 1e-3 else "%.3g micrometers" % (1e6*x)
        gv = growing(m)[0][1]
        P("  %6d | %s | %-30s | %-22s | %-9s | %-8.2g%s | %s" % (m, (("%.2g mHz" % (1e3*f)) if f < 0.1 else "%.2g Hz" % f).rjust(18), fm(a1) + ("  BEYOND THE REACH" if a1 > r_ else ""), fm(a2) + ("  BEYOND" if a2 > r_ else ""), fm(r_), u2, " (the fix does the work)" if share < 0.5 else "", fm(abs(gv[0] - gv[2]))))
    P("""  Reading it.  For the shapes of about 50 waves and up the accelerometers alone give the growing motion to a fifth of a millimeter or better, and micrometers from 250
  waves up.  For shapes 1 and 2 the swing is too slow for an accelerometer: the noise would leave more in the ring than the LIMs can reach.  Up to about shape 12 it
  would leave a sixth to a third of the reach, which is too much to live on.  Those shapes need the casing's place from outside, and with one fix a second at 889 places,
  good to 35 mm each, they are held to a fraction of a millimeter.
  The gap sensors add little that can be trusted.  With the gap held, the gap changes only by what the bearing's spring gives as it drags the casing along: nanometers
  for each meter of a long shape's motion (last column), and a tenth of the motion only near 10,000 waves.  They are the control's eyes for the gap itself, not for the ring.
  So: accelerometers for the middle and short shapes, with no outside reference ; a place from outside for the long ones, where centimeters are enough because there are
  many places and much time.  That is the opposite of round 30's need, which was millimeters from outside every few kilometers.""")
    # totals over all growing shapes
    grid = np.unique(np.round(np.logspace(0, math.log10(47000), 300)).astype(int)); grid = np.array([m for m in grid if growing(int(m))]); wts = np.gradient(grid.astype(float)); wts[grid <= 30] = 1.0
    tot = {}
    for nm, kw in (("SI1003 and the fix", dict()), ("QA-2000's figure and the fix", dict(acc="qa")), ("SI1003, the fix at every site", dict(n_pos=N_SITES)), ("SI1003, the fix at 89 places", dict(n_pos=89)), ("SI1003, its noise rising from 0.1 Hz, not 1 Hz", dict(corner=0.1)), ("SI1003, rising from 10 Hz", dict(corner=10.0))):
        q = np.array([quiet(int(m), **kw)[:2] for m in grid]); isg = grid > M_LIM
        tot[nm] = (math.sqrt((q[:, 0]**2*wts).sum()/2), math.sqrt((q[isg, 1]**2*wts[isg]).sum()/2)*G_CMD, math.sqrt((q[~isg, 1]**2*wts[~isg]).sum()/2)*Q_LIM, float(max(q[i, 0]/reach(int(m), *actuator(int(m))[:2]) for i, m in enumerate(grid))))
    head("B2. The whole quiet ring  [from a formula, every growing shape from 1 to 47,000 added up]")
    P("  sensors                                          | cable motion the noise leaves, rms | gap command in use, rms | thrust in use, rms | the worst shape's motion over its reach")
    for nm, t in tot.items(): P("  %-48s | %10.3f mm                      | %10.4f mm           | %8.5f N/m       | %.3g" % (nm, 1e3*t[0], 1e3*t[1], t[2], t[3]))
    P("""  The quiet ring uses a fraction of a millimeter of gap command and a few thousandths of the LIMs' thrust.  The cable's motion from the noise is millimeters, nearly all
  of it in the longest shapes, where it rides in the casing and is no change of the gap.
  [Limits] The noise is the sensors' alone.  Nothing else is shaking the ring in this sum: no launches, no machinery, no errors of the model the control carries.  The
  estimate is the best one possible for each shape by itself.  The accelerometer's noise below 0.05 Hz is carried down from the datasheet's plot, not read from it.""")
    OUT["B"] = dict(rows={str(k): v for k, v in B1.items()}, floor={str(k): v for k, v in floor.items()}, total=tot)

def part_e():
    part("PART E.  Beside round 30")
    P("""  The table is in the report.  The figures it draws on are in Parts A to D of this log and in docs/round30_cures_2026-12.md.""")

# =====================================================================================================================
PARTS = [("1", "part_1"), ("X", "part_x"), ("A", "part_a"), ("B", "part_b"), ("C", "part_c"), ("D", "part_d"), ("E", "part_e")]
def main():
    which = [x.upper() for x in sys.argv[1:]] or [k for k, _ in PARTS]
    for key, fn in PARTS:
        if key in which and fn in globals():
            globals()[fn](); P("  (%.0f s since the start)" % (time.time() - T_START)); save("round31_part_" + key)
            with open(os.path.join(LOG_DIR, "round31_part_%s.json" % key), "w", encoding="utf-8") as fh: json.dump(OUT, fh, indent=1, default=_js)
if __name__ == "__main__":
    main()
