#!/usr/bin/env python3
"""
Round 49: the reaction plate of the ring's LIMs seen from above (the solver; tools/round49_lim_check.py uses it).
Book: Orbital Ring Engineering, Volume I: Chapter 9 (a study; no default is changed, the book is not edited).
Run: imported; python tools/round49_plate.py runs its checks against known answers

Round 41 solved a slice of the plate in its cross-section and stepped it in time.  This is the other way around, and shares
no code with it.  The plate is a stack of thin sheets, each with a current that is free to turn in its own plane (a stream
function psi(x, y): K_x = d psi/dy, K_y = - d psi/dx, psi = 0 at both edges).  The stator stands still and every coil
carries current of one frequency, so the fields are taken apart into waves along the ring, exp(i(omega t - k x)).  The plate
runs through each of them at v and feels it at the frequency omega - k v.  Formulas: docs/round49_derivations_2026-12.md, V1 to V6.

For each k:   (R + i w' L) psi = - i w' Phi,   w' = omega - k v
   R  resistance of the sheets, L their own inductance (the kernel mu0 K0(|k| r) / 2 pi), Phi the stator's flux.
   heat for each meter of plate = sum over k of (1/2) psi* R psi;  force = sum of (heat at k) k / w'
"""
import math
import numpy as np
from scipy.special import k0 as K0
from scipy.linalg import eigh, cholesky, solve_triangular

MU0 = 4e-7 * math.pi
EULER = 0.5772156649015329


def _F4(u, v):
    """Fourth antiderivative of ln(sqrt(u^2 + v^2)), twice in u and twice in v (for the mean of ln r between two rectangles)"""
    r2 = u * u + v * v
    lg = np.log(np.where(r2 > 0, r2, 1.0))
    with np.errstate(divide='ignore', invalid='ignore'):
        a1 = np.where(u != 0, np.arctan(v / np.where(u != 0, u, 1.0)), 0.0)
        a2 = np.where(v != 0, np.arctan(u / np.where(v != 0, v, 1.0)), 0.0)
    return (u * u * v * v / 8.0 - (u ** 4 + v ** 4) / 48.0) * lg + u ** 3 * v / 6.0 * a1 + u * v ** 3 / 6.0 * a2 - 25.0 / 48.0 * u * u * v * v


def mean_log(y, a, z, b):
    """The mean of ln(distance) between every two of the rectangles with centers (y, z) and sides a (along y) and b (along z)"""
    dy = y[:, None] - y[None, :]; dz = z[:, None] - z[None, :]
    ai, aj = a[:, None] / 2, a[None, :] / 2
    bi, bj = b[:, None] / 2, b[None, :] / 2
    far = np.hypot(dy, dz) > 12 * np.maximum(np.maximum(ai + aj, bi + bj), 1e-12)
    tot = np.zeros_like(dy)
    for su, cu in ((1, ai + aj), (-1, ai - aj), (-1, aj - ai), (1, -ai - aj)):
        for sv, cv in ((1, bi + bj), (-1, bi - bj), (-1, bj - bi), (1, -bi - bj)):
            tot += su * sv * _F4(dy + cu, dz + cv)
    tot /= (a[:, None] * a[None, :] * b[:, None] * b[None, :])
    r = np.hypot(dy, dz)
    return np.where(far, np.log(np.where(r > 0, r, 1.0)), tot)


def graded(L, n, first):
    """n cells over the length L, the same from both ends, the outermost `first` wide and growing inward (first = 0: even)"""
    if not first or first >= L / n:
        return np.linspace(0.0, L, n + 1)
    m = n / 2.0
    lo, hi = 1.0, 10.0

    def half(q):
        c = q ** np.arange(n // 2)
        tot = 2 * c.sum() + (q ** (n // 2) if n % 2 else 0.0)
        return c, tot
    for _ in range(200):
        q = 0.5 * (lo + hi)
        if half(q)[1] * first < L:
            lo = q
        else:
            hi = q
    c, tot = half(q)
    cells = np.concatenate([c, [q ** (n // 2)] if n % 2 else [], c[::-1]]) * L / tot
    return np.concatenate([[0.0], np.cumsum(cells)])


class Sheets:
    """The plate: width w, thickness d, ny elements across the width, nz sheets through the thickness; y1 and z1 are the size of
    the cells at the edges and at the faces (0: all the same).  rho is one figure or a function rho(y, z) with y from the middle
    of the plate and z from its face nearest the coil."""

    def __init__(self, w, d, rho, ny=40, nz=5, y1=0.0, z1=0.0, even=True):
        self.w, self.d, self.ny, self.nz = w, d, ny, nz
        ye = graded(w, ny, y1) - w / 2; ze = graded(d, nz, z1)
        self.hy = np.diff(ye); self.hz = np.diff(ze)
        self.y = 0.5 * (ye[1:] + ye[:-1]); self.z = 0.5 * (ze[1:] + ze[:-1])
        # psi at the nodes -> (K_x x cell) in the elements (D) and (mean psi x cell) in the elements (S); psi is even in y
        n = ny - 1
        D = np.zeros((ny, n)); S = np.zeros((ny, n))
        for e in range(ny):
            if e > 0:
                D[e, e - 1] = -1.0; S[e, e - 1] = 0.5 * self.hy[e]
            if e < n:
                D[e, e] = 1.0; S[e, e] = 0.5 * self.hy[e]
        if even:
            m = (n + 1) // 2
            P = np.zeros((n, m))
            for j in range(m):
                P[j, j] = 1.0; P[n - 1 - j, j] = 1.0
        else:                                                                 # a source off the middle of the plate
            m = n; P = np.eye(n)
        self.D, self.S = D @ P, S @ P
        self.m = m
        # everything sheet by sheet: element (l, e) -> l ny + e
        self.Y = np.tile(self.y, nz); self.Z = np.repeat(self.z, ny)
        A = np.tile(self.hy, nz); B = np.repeat(self.hz, ny)
        self.lg = mean_log(self.Y, A, self.Z, B)
        self.r = np.hypot(self.Y[:, None] - self.Y[None, :], self.Z[:, None] - self.Z[None, :])
        self.lnr = np.log(np.where(self.r > 0, self.r, 1.0))
        self.DD = np.kron(np.eye(nz), self.D); self.SS = np.kron(np.eye(nz), self.S)
        rr = np.full(len(self.Y), float(rho)) if not callable(rho) else np.array([rho(y_, z_) for y_, z_ in zip(self.Y, self.Z)])
        self.rs = rr / (A * B)                                                # resistance of a cell for each meter, for a current given as cell totals

    def G(self, k):
        x = k * self.r
        with np.errstate(divide='ignore', invalid='ignore'):
            sm = np.where(self.r > 0, K0(np.where(self.r > 0, x, 1.0)) + self.lnr, -math.log(k / 2) - EULER)
        return (sm - self.lg) / (2 * math.pi)

    def matrices(self, k):
        """L and R for the wave number k: psi* L psi is twice the field energy for each meter, psi* R psi the heat."""
        G = self.G(k)
        L = MU0 * (self.DD.T @ (G @ self.DD) + k * k * (self.SS.T @ (G @ self.SS)))
        R = self.DD.T @ (self.rs[:, None] * self.DD) + k * k * (self.SS.T @ (self.rs[:, None] * self.SS))
        return 0.5 * (L + L.T), 0.5 * (R + R.T)

    def modes(self, k):
        """times tau_n and vectors v_n (v* R v = 1) of the plate's own currents at the wave number k"""
        L, R = self.matrices(k)
        return eigh(L, R)

    def flux_uniform(self, Bz=1.0):
        """Phi for a field Bz the same everywhere in the plate"""
        return np.tile(Bz * self.S.sum(axis=0), self.nz)


class Coil:
    """One loop (or a bundle of turns): stream function 1 A inside |y - y0| < a, at the height z0 above the plate's near face."""

    @staticmethod
    def flux(sh, k, halves, z0, n_sub=61, y0=0.0):
        """Phi in the plate for loops of the half-widths `halves`, each with 1 A, for a stream function of unit amplitude at k: the two
        sides (currents along x at +- a) and the cross currents between them, through the same kernel.  y0: the loops' middle off the plate's.  One column for each loop."""
        halves = np.atleast_1d(np.asarray(halves, float))
        dz = sh.Z + z0; Y = sh.Y - y0
        g1 = K0(k * np.hypot(Y[:, None] + halves, dz[:, None])) - K0(k * np.hypot(Y[:, None] - halves, dz[:, None]))
        x, wx = np.polynomial.legendre.leggauss(n_sub)
        # the cross currents run between -a and a: one Gauss rule over the widest loop would miss the steps, so each loop has its own
        g2 = np.stack([(K0(k * np.hypot(Y[:, None] - a * x, dz[:, None])) * wx).sum(axis=1) * a for a in halves], axis=1)
        return MU0 / (2 * math.pi) * (sh.DD.T @ g1 + k * k * (sh.SS.T @ g2))


def bz_of_loop(k, y, z, a):
    """Bz at the places y, z above a loop of half-width a with 1 A, its stream function 1 x exp(-i k x): k^2 x (the part of the
    cross currents) - d(A_x)/dy."""
    e = 1e-4
    y = np.asarray(y, float)
    ys = (np.arange(401) + 0.5) * (2 * a / 401) - a

    def Ax(yy):
        return MU0 / (2 * math.pi) * (K0(k * np.hypot(yy + a, z)) - K0(k * np.hypot(yy - a, z)))
    Ay = MU0 / (2 * math.pi) * K0(k * np.hypot(y[..., None] - ys, z)).sum(axis=-1) * (2 * a / 401)
    return k * k * Ay - (Ax(y + e) - Ax(y - e)) / (2 * e)


# ---------------------------------------------------------------------------------------------------------------- the stator
class Stator:
    """The sites and their coils, as the drive Phi(k) of the plate for each wave k.
    tau_p pole pitch, n_p pole pitches for each LIM, spacing of the sites.  Coil j of a LIM begins at j tau_p / 3 and is one pole pitch
    long; its current lags the one before by 60 degrees (R+, B-, G+, R-, B+, G-, Figure 9.1).  kind:
       'sine'    round 41's wave: B0 = 1 T, the same across the plate, 1 inside n_p tau_p, rising over `ramp` at each end
       'coils'   the coils as wound: turns side by side in a sheet `sheet` wide whose middle turn is w_coil wide, 1 A in n_turns turns;
                 `spread` is the length along the ring over which the turns' ends are laid out (0: the sheet turns the corner flat)."""

    def __init__(self, sh, tau_p=100.0, n_p=3, spacing=500.0, kind='coils', w_coil=2.0, n_turns=165, sheet=0.6699, gap=0.2, spread=0.0, ramp=2.0, n_b=12,
                 kmax=20.0, n_sites=2, phases=None, taper=None, lim_len=None):
        self.sh, self.tau_p, self.spacing = sh, tau_p, spacing
        self.k0 = math.pi / tau_p
        Lam = n_sites * spacing
        self.Lam = Lam
        if phases is None:
            phases = -self.k0 * spacing * np.arange(n_sites)               # every site a piece of one wave
        n = np.arange(1, int(kmax * Lam / (2 * math.pi)) + 1)
        ks = 2 * math.pi * n / Lam
        self.k = np.concatenate([ks, -ks])                                  # signed
        site = np.zeros(len(self.k), complex)
        for s in range(n_sites):
            site += np.exp(1j * phases[s] + 1j * self.k * s * spacing)
        keep = np.abs(site) > 1e-9 * n_sites
        self.k, site = self.k[keep], site[keep]
        kk = self.k
        ak = np.abs(kk); uk, inv = np.unique(np.round(ak, 12), return_inverse=True)
        self.uk, self.inv = uk, inv
        if kind == 'sine':
            q = kk - self.k0
            L = n_p * tau_p if lim_len is None else lim_len
            X = (L - ramp) * np.sinc(q * (L - ramp) / (2 * math.pi)) * np.sinc(q * ramp / (2 * math.pi)) * np.exp(1j * q * L / 2)
            amp = (site * X / Lam)[:, None]                                 # one shape
            self.shapes = ['uniform']
        else:
            xi = (np.arange(n_b) + 0.5) / n_b * 2 - 1                       # -1 inner turn .. +1 outer turn
            a = w_coil / 2 + xi * sheet / 2
            e = xi * max(spread, sheet) / 2
            j = np.arange(3 * n_p)
            ph = np.exp(-1j * j * math.pi / 3)
            if taper is not None:
                ph = ph * np.asarray(taper)
            P = np.exp(1j * np.outer(kk, j * tau_p / 3)) @ ph               # the row of coils
            amp = np.zeros((len(kk), n_b), complex)
            for b in range(n_b):
                ln = tau_p + 2 * e[b]
                amp[:, b] = site * P * ln * np.sinc(kk * ln / (2 * math.pi)) * np.exp(1j * kk * tau_p / 2) / Lam * (n_turns / n_b)
            self.shapes = a
        self.kind, self.amp, self.gap = kind, amp, gap
        self._solve()

    def _solve(self):
        sh = self.sh
        nk = len(self.uk)
        M = sh.m * sh.nz
        self.tau = np.zeros((nk, M)); nshape = self.amp.shape[1]
        proj = np.zeros((nk, M, nshape))
        for i, k in enumerate(self.uk):
            tau, V = sh.modes(k)
            self.tau[i] = tau
            if self.kind == 'sine':
                F = sh.flux_uniform()[:, None]
            else:
                F = Coil.flux(sh, k, self.shapes, self.gap)
            proj[i] = V.T @ F
        c = np.einsum('kms,ks->km', proj[self.inv], self.amp)               # modal drive for each signed k
        self.c2 = np.abs(c) ** 2
        self.taus = self.tau[self.inv]

    def run(self, v, v_slip, s=1.0, amps=1.0, split=False):
        """Mean force and heat for each meter of plate (N/m, W/m): the plate at v, the main wave ahead of it by v_slip, for `amps` in the coils (or
        tesla, for 'sine'); s = rho of the plate / rho the solver was made with."""
        w = self.k0 * (v + v_slip)
        wp = w - self.k * v                                                 # the frequency the plate feels
        t = self.taus / s
        pk = 0.5 * amps ** 2 * np.sum(self.c2 / s * (wp[:, None] ** 2) / (1.0 + (wp[:, None] * t) ** 2), axis=1)
        fk = np.where(np.abs(wp) > 1e-12, pk * self.k / np.where(np.abs(wp) > 1e-12, wp, 1.0), 0.0)
        if split:
            return float(fk.sum()), float(pk.sum()), fk, pk
        return float(fk.sum()), float(pk.sum())

    def site(self, v, v_slip, s=1.0, amps=1.0):
        """Force (N) and heat (W) of one LIM"""
        f, p = self.run(v, v_slip, s, amps)
        return f * self.spacing, p * self.spacing


def still_loop(sh, v, a_y, b_x, z0, y0, amps, Lam, kmax):
    """A still loop (half-width a_y across, half-length b_x along the motion, z0 above the plate's face, its middle y0 off the plate's)
    with steady current; the plate runs past at v.  Returns drag, lift and the side force on the loop (N; side: + toward +y)."""
    n = np.arange(1, int(kmax * Lam / (2 * math.pi)) + 1)
    D = Lf = G = 0.0
    e = 1e-3 * z0
    for k in 2 * math.pi * n / Lam:
        X = 2 * b_x * np.sinc(k * b_x / math.pi) / Lam * amps
        tau, V = _cache_modes(sh, k)
        f = lambda dz, dy: Coil.flux(sh, k, a_y, z0 + dz, y0=y0 + dy)[:, 0]
        c = V.T @ f(0, 0)
        cz = V.T @ (f(e, 0) - f(-e, 0)) / (2 * e); cy = V.T @ (f(0, e) - f(0, -e)) / (2 * e)
        wp = -k * v
        q = -1j * wp * c / (1 + 1j * wp * tau)                                  # the plate's modes for 1 A of this wave
        # a still field is a sum over +k and -k; the mean over the length of two real waves is 2 Re
        D += 2 * np.sum(np.abs(q) ** 2) / v * X * X * Lam
        Lf += 2 * np.real(np.sum(np.conj(q) * cz)) * X * X * Lam
        G += 2 * np.real(np.sum(np.conj(q) * cy)) * X * X * Lam
    return D, Lf, G


MULCAHY = ((3.0, 4.19, 1.50, 0.0), (2.0, 4.28, 1.55, 0.19), (1.0, 3.80, 1.54, 0.55), (0.5, 3.28, 1.41, 1.04), (0.0, 2.34, 1.19, 1.27), (-0.5, 0.95, 0.74, 1.16), (-1.0, 0.42, 0.48, 0.65))


def measurement(log=print, sigma=2.459e7):
    """Mulcahy, Hull, Almer and Rossing (1992): a magnet at and over the edge of an aluminium strip that runs past it"""
    W, T, h = 0.1016, 0.0064, 0.0127
    sh = Sheets(W, T, 1.0 / sigma, 48, 4, 0.0008, 0.0, even=False)
    out = []
    for yh, L_, D_, G_ in MULCAHY:
        Ystar = yh * h
        y0 = W / 2 - Ystar - 0.0127
        d, l, g = still_loop(sh, 36.1, 0.0127, 0.0254, h + 0.0032, y0, 6000.0, 1.2, 450.0)
        out.append((yh, L_, l, D_, d, G_, g))
        log('   Y*/h %5.1f | lift %5.2f measured %6.2f here | drag %5.2f %6.2f | side %5.2f %6.2f' % out[-1])
    return out


# ---------------------------------------------------------------------------------------------------------------- checks
def checks(log=print):
    out = {}
    log('CHECKS OF THE SOLVER AGAINST KNOWN ANSWERS')
    # 1 slow loss of a strip
    rho, w, d = 7.11e-7, 1.2, 0.2
    log(' 1. A strip in a slowly changing even field: the heat has to be d w^3 (dB/dt)^2 / (12 rho) for each meter (textbook).')
    for ny, nz in ((20, 4), (40, 6), (80, 8)):
        sh = Sheets(w, d, rho, ny, nz)
        tau, V = sh.modes(1e-5)
        c = V.T @ sh.flux_uniform()
        log('    cut %d x %d: %.6g against %.6g;  slowest time %.3f ms' % (ny, nz, np.sum(c ** 2), d * w ** 3 / (12 * rho), 1e3 * tau[-1]))
        out['tau_%d_%d' % (ny, nz)] = tau[-1]
    # 2 thin strip: Brandt
    log(' 2. A thin strip (one sheet): its slowest time in units of mu0 x (half width) x d / (2 pi rho).')
    for ny in (40, 80, 160, 320):
        sh = Sheets(w, 0.0002, rho, ny, 1)
        tau, V = sh.modes(1e-5)
        log('    %d across: tau / (mu0 (w/2) d / (2 pi rho)) = %.4f' % (ny, tau[-1] / (MU0 * w / 2 * 0.0002 / (2 * math.pi * rho))))
        out['thin_%d' % ny] = tau[-1] / (MU0 * w / 2 * 0.0002 / (2 * math.pi * rho))
    # 3 wide sheet under a wave
    log(' 3. A sheet much wider than the wave is long: each wave has to die in mu0 d / (2 rho k).')
    ww, dd, k = 40.0, 0.002, 2 * math.pi / 2.0
    sh = Sheets(ww, dd, rho, 400, 1)
    st = np.sort(sh.modes(k)[0])[::-1]
    sh_u = sh.flux_uniform(); tau, V = sh.modes(k); c = V.T @ sh_u
    tw = float(np.sum(c ** 2 * tau) / np.sum(c ** 2))
    log('    sheet %.0f m wide, wave %.0f m long: the time of the evenly driven current %.5g s against %.5g s' % (ww, 2 * math.pi / k, tw, MU0 * dd / (2 * rho * k)))
    out['wide'] = (tw, MU0 * dd / (2 * rho * k))
    # 4 drag and lift of a coil over a wide thin sheet (Reitz: drag = lift limit x ...)
    log(' 4. A still coil (2 m x 1 m, 1,000 A, 0.3 m up) over a thin sheet that runs past: the textbook has drag power / image force with one speed')
    log('    w0 = 2 rho / (mu0 d).  In waves: drag = sum over kx, ky of (mu0 / 4)(kx^2/q ..)...; done here as a double sum over kx and ky with no edges.')
    a, b, z0, I = 1.0, 0.5, 0.3, 1000.0                                     # half length along x, half width across y
    rho_s, ds = 2.82e-8, 0.005
    w0 = 2 * rho_s / (MU0 * ds)
    Lam = 60.0
    sh = Sheets(16.0, ds, rho_s, 320, 1)
    n = np.arange(1, 160); ks = 2 * math.pi * n / Lam
    for v in (0.3 * w0, w0, 3 * w0, 10 * w0):
        F = 0.0
        for k in ks:
            X = 2 * a * np.sinc(k * a / math.pi) / Lam * I
            tau, V = _cache_modes(sh, k)
            c = V.T @ Coil.flux(sh, k, b, z0 - sh.z[0])[:, 0] * X
            wp = k * v
            P = 2 * 0.5 * np.sum(c ** 2 * wp ** 2 / (1 + (wp * tau) ** 2)) * 2 * 1.0     # both signs of k; |amplitude| complex form (factor 2: a still field is not halved)
            F += P / v * Lam / 1.0
        # infinite sheet, double integral
        kx = (np.arange(4000) + 0.5) * 0.005; ky = (np.arange(4000) + 0.5) * 0.005
        KX, KY = np.meshgrid(kx, ky, indexing='ij'); q = np.hypot(KX, KY)
        psi = I * 4 * a * b * np.sinc(KX * a / math.pi) * np.sinc(KY * b / math.pi)
        Bz = 0.5 * MU0 * q * np.exp(-q * z0) * psi
        wp = KX * v; t = MU0 * ds / (2 * rho_s * q)
        heat = (ds / rho_s) * Bz ** 2 * wp ** 2 / q ** 2 / (1 + (wp * t) ** 2)
        Fa = 4 * heat.sum() * 0.005 ** 2 / (2 * math.pi) ** 2 / v
        log('    v / w0 = %5.2f: drag %.4f N here, %.4f N for the endless sheet' % (v / w0, F, Fa))
        out['reitz_%.1f' % (v / w0)] = (F, Fa)
    return out


def _cache_modes(sh, k):
    """the modes of a plate at k, kept on the plate itself (not by its id, which Python gives to the next plate)"""
    if not hasattr(sh, '_mc'):
        sh._mc = {}
    if k not in sh._mc:
        sh._mc[k] = sh.modes(k)
    return sh._mc[k]


if __name__ == '__main__':
    import sys
    measurement() if 'M' in sys.argv[1:] else checks()
