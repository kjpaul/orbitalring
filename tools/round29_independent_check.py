#!/usr/bin/env python3
"""
Round 29: an independent check of rounds 27, 27b and 28.

This file was written BEFORE anything from rounds 26 to 28 was opened. It uses
the book's figures only, and the equations are derived in
docs/round29_independent_check_2026-12.md from Newton's second law.

It changes no default and imports nothing from the other tools.

Sections (each prints to the console and to runs/round29_logs/):
  A  the steady ring, and the one-radius tension formula (question d)
  B  the straight cable through a stationary mass: rigid gap and spring gap
  C  the check against Doare (2010), J. Sound Vib. 329, 72-83
  D  the ring with gravity: growth of every shape, and the shift (questions a, e)
  E  a load that stands on the casing (question b)
  F  a load that moves along the casing (question c)
  G  the deployment: tension, growth, and where the cable would go slack
  H  dampers and bearing laws in the straight model (doubts 3 and 4)

Sign conventions: angles are positive eastward. The casing turns eastward
(Omega_s > 0), the cable westward (Omega_c < 0). Radial displacement u is
positive outward, tangential displacement w positive eastward. Time dependence
is exp(lambda t), shape exp(i n phi). A shape grows when Re(lambda) > 0.
"""
import os
import sys
import numpy as np

# ----------------------------------------------------------------- the book
GM = 3.986004418e14      # m^3/s^2
M_C = 103569.0           # cable with its plates, kg/m
M_S = 12000.0            # casing, kg/m
V_C = 8331.0             # cable speed, m/s, westward
V_S = 516.0              # casing speed, m/s, eastward
R_OP = 7078137.0         # operating radius, m
R_BUILD = 6905500.0      # build radius, m
T_BOOK = 683.0e9         # N
E_CABLE = 500e9          # Pa
A_CABLE = 54.64          # m^2
EA_C = E_CABLE * A_CABLE
U_REL = V_C + V_S        # 8847 m/s
M_TOT = M_C + M_S
MU = M_C * M_S / M_TOT   # reduced mass per metre

LOGDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "runs", "round29_logs")
os.makedirs(LOGDIR, exist_ok=True)


class Tee:
    def __init__(self, name):
        self.f = open(os.path.join(LOGDIR, name), "w", encoding="utf-8")

    def __call__(self, *a):
        s = " ".join(str(x) for x in a)
        print(s)
        self.f.write(s + "\n")

    def close(self):
        self.f.close()


# ------------------------------------------------------------ steady state
def steady(r=R_OP, v_c=V_C, v_s=V_S, m_c=M_C, m_s=M_S):
    """Radial balance of the two bodies. The casing carries no hoop tension
    (expansion joints). Returns g, the bearing load f0 (N/m, the cable pushes
    the casing outward) and the cable tension T."""
    g = GM / r**2
    f0 = m_s * (g - v_s**2 / r)
    T = m_c * v_c**2 - m_c * g * r - f0 * r
    return g, f0, T


def params(r=R_OP, v_c=V_C, v_s=V_S, m_c=M_C, m_s=M_S, EA_c=EA_C, EA_s=0.0, T=None):
    g, f0, Tb = steady(r, v_c, v_s, m_c, m_s)
    return dict(R=r, g=g, f0=f0, T=Tb if T is None else T, m_c=m_c, m_s=m_s,
                Oc=-v_c / r, Os=v_s / r, EA_c=EA_c, EA_s=EA_s)


# ---------------------------------------------------- the ring's equations
def body_blocks(n, m, Om, T, EA, g, R):
    """2x2 blocks (rows radial, tangential; columns u, w) of one body, as the
    coefficients of lambda^2, lambda^1, lambda^0 in (inertia - forces) = 0.
    Derived in the report, Part 2."""
    i = 1j
    A2 = np.array([[m, 0], [0, m]], dtype=complex)
    A1 = np.array([[2 * i * n * Om * m, -2 * Om * m],
                   [2 * Om * m, 2 * i * n * Om * m]], dtype=complex)
    A0 = np.array([[m * (-n**2 * Om**2 - Om**2 - 2 * g / R) + (T * n**2 + EA) / R**2,
                    -2 * i * n * Om**2 * m + i * n * (T + EA) / R**2],
                   [2 * i * n * Om**2 * m - i * n * (T + EA) / R**2,
                    -m * n**2 * Om**2 + EA * n**2 / R**2]], dtype=complex)
    return A2, A1, A0


def ring_matrices(n, P, gap="rigid", kappa=0.0, c_casing=0.0, c_cable=0.0, c_abs_cable=0.0):
    """Quadratic pencil A2 l^2 + A1 l + A0.
    gap='rigid': unknowns [u, w_c, w_s].  gap='spring': [u_c, w_c, u_s, w_s].
    kappa: bearing spring, N/m per m. c_casing: damper on the gap rate as the
    casing sees it. c_cable: damper on the gap rate as the cable sees it.
    c_abs_cable: a damper on the cable's own sideways speed in the cable's
    frame, with no reaction on the casing (a thought experiment)."""
    i = 1j
    R, g, f0 = P["R"], P["g"], P["f0"]
    c2, c1, c0 = body_blocks(n, P["m_c"], P["Oc"], P["T"], P["EA_c"], g, R)
    s2, s1, s0 = body_blocks(n, P["m_s"], P["Os"], 0.0, P["EA_s"], g, R)
    # the standing bearing load, turned with the slope and spread with the strain
    c0 = c0.copy(); s0 = s0.copy()
    c0[0, 1] += f0 * i * n / R
    c0[1, 0] += -f0 * i * n / R
    s0[0, 1] += -f0 * i * n / R
    s0[1, 0] += f0 * i * n / R
    if gap == "rigid":
        A = []
        for c, s in ((c2, s2), (c1, s1), (c0, s0)):
            M = np.zeros((3, 3), dtype=complex)
            M[0, 0] = c[0, 0] + s[0, 0]
            M[0, 1] = c[0, 1]; M[0, 2] = s[0, 1]
            M[1, 0] = c[1, 0]; M[1, 1] = c[1, 1]
            M[2, 0] = s[1, 0]; M[2, 2] = s[1, 1]
            A.append(M)
        return A
    A = []
    for c, s in ((c2, s2), (c1, s1), (c0, s0)):
        M = np.zeros((4, 4), dtype=complex)
        M[:2, :2] = c; M[2:, 2:] = s
        A.append(M)
    A2, A1, A0 = A
    # dN = kappa (u_c - u_s) + c_casing D_s (u_c - u_s) + c_cable D_c (u_c - u_s)
    # cable radial residual gets +dN, casing radial residual gets -dN
    k0 = kappa + c_casing * i * n * P["Os"] + c_cable * i * n * P["Oc"]
    k1 = c_casing + c_cable
    for row, sgn in ((0, 1.0), (2, -1.0)):
        A0[row, 0] += sgn * k0; A0[row, 2] -= sgn * k0
        A1[row, 0] += sgn * k1; A1[row, 2] -= sgn * k1
    A0[0, 0] += c_abs_cable * i * n * P["Oc"]
    A1[0, 0] += c_abs_cable
    return A2, A1, A0


def pencil_eigs(A2, A1, A0, vectors=False):
    N = A2.shape[0]
    A2i = np.linalg.inv(A2)
    C = np.zeros((2 * N, 2 * N), dtype=complex)
    C[:N, N:] = np.eye(N)
    C[N:, :N] = -A2i @ A0
    C[N:, N:] = -A2i @ A1
    if vectors:
        w, v = np.linalg.eig(C)
        return w, v[:N, :]
    return np.linalg.eigvals(C)


def ring_growth(n, P, **kw):
    lam = pencil_eigs(*ring_matrices(n, P, **kw))
    j = np.argmax(lam.real)
    return lam[j].real, lam[j].imag, lam


# --------------------------------------------------------------- straight
def straight_rigid_growth(k, T=None, U=U_REL, m_c=M_C, m_s=M_S, EI=0.0, S=0.0, c=0.0):
    """(m_c+m_s) y_tt + 2 m_c U y_xt + (m_c U^2 - T) y_xx + EI y_xxxx + S y + c y_t = 0
    with y = exp(i(kx - w t)). Returns max Im(w)."""
    T = T_BOOK if T is None else T
    a = -(m_c + m_s)
    b = 2 * m_c * U * k - 1j * c
    cc = -(m_c * U**2 - T) * k**2 + EI * k**4 + S
    w = np.roots([a, b, cc])
    return max(w.imag)


def straight_spring_roots(k, kappa, T=None, U=U_REL, m_c=M_C, m_s=M_S,
                          c_casing=0.0, c_cable=0.0, c_abs_cable=0.0):
    """Cable: m_c (d_t + U d_x)^2 y_c = T y_c'' - F - c_abs (d_t + U d_x) y_c
       Casing: m_s d_t^2 y_s = +F
       F = kappa (y_c - y_s) + c_casing d_t (y_c - y_s) + c_cable (d_t + U d_x)(y_c - y_s)
    In lambda (time exp(lambda t), space exp(ikx))."""
    T = T_BOOK if T is None else T
    i = 1j
    A2 = np.array([[m_c, 0], [0, m_s]], dtype=complex)
    A1 = np.array([[2 * i * k * U * m_c, 0], [0, 0]], dtype=complex)
    A0 = np.array([[-m_c * U**2 * k**2 + T * k**2, 0], [0, 0]], dtype=complex)
    k0 = kappa + c_cable * i * k * U
    k1 = c_casing + c_cable
    for row, sgn in ((0, 1.0), (1, -1.0)):
        A0[row, 0] += sgn * k0; A0[row, 1] -= sgn * k0
        A1[row, 0] += sgn * k1; A1[row, 1] -= sgn * k1
    A0[0, 0] += c_abs_cable * i * k * U
    A1[0, 0] += c_abs_cable
    return pencil_eigs(A2, A1, A0)


# ------------------------------------------------------------------ parts
def part_A(out):
    out("=" * 78)
    out("A. THE STEADY RING AND THE ONE-RADIUS TENSION (question d)")
    out("=" * 78)
    g, f0, T = steady()
    out(f"g at 7,078,137 m                    {g:.4f} m/s^2")
    out(f"bearing load f0 = m_s (g - v_s^2/r)  {f0:,.0f} N/m   (g_net = {f0 / M_S:.4f} m/s^2)")
    out(f"cable tension from the balance       {T / 1e9:.2f} GN   (book: 683.0 GN)")
    out(f"reduced mass mu = m_c m_s/(m_c+m_s)  {MU:,.1f} kg/m")
    out(f"mu U^2 at U = 8,847 m/s              {MU * U_REL**2 / 1e9:.2f} GN")
    out(f"m_c U^2                              {M_C * U_REL**2 / 1e9:.1f} GN")
    out(f"m_c U^2 - T (the book's 7,400 GN)    {(M_C * U_REL**2 - T) / 1e9:.1f} GN")
    out(f"wave speed sqrt(T/m_c)               {np.sqrt(T / M_C):.0f} m/s")
    out("")
    out("One radius, both bodies start at circular speed v0, the LIMs conserve")
    out("momentum: T = mu U^2 exactly (algebra in the report). Numerical check:")
    for r in (R_BUILD, R_OP):
        v0 = np.sqrt(GM / r)
        for U in (1000.0, 4000.0, 8847.0):
            vc = v0 + M_S * U / M_TOT          # westward speeds
            vs_w = v0 - M_C * U / M_TOT        # westward, may be negative
            g = GM / r**2
            Tn = M_C * vc**2 + M_S * vs_w**2 - M_TOT * g * r
            out(f"  r = {r:,.0f} m  U = {U:6.0f}  T = {Tn / 1e9:9.3f} GN   mu U^2 = {MU * U**2 / 1e9:9.3f} GN"
                f"   ratio {Tn / (MU * U**2):.12f}")
    out("")
    out("With the rise from the build radius (angular momentum conserved):")
    v0b = np.sqrt(GM / R_BUILD)
    v_cm = v0b * R_BUILD / R_OP
    v0f = np.sqrt(GM / R_OP)
    out(f"  circular speed at the build radius       {v0b:.1f} m/s")
    out(f"  momentum speed at 7,078,137 m            {v_cm:.1f} m/s  (book's bodies: "
        f"{(M_C * V_C - M_S * V_S) / M_TOT:.1f} m/s)")
    out(f"  circular speed at 7,078,137 m            {v0f:.1f} m/s")
    loss = M_TOT * (v0f**2 - v_cm**2)
    out(f"  T = mu U^2 - (m_c+m_s)(v0^2 - v_cm^2) = {MU * U_REL**2 / 1e9:.2f} - {loss / 1e9:.2f}"
        f" = {(MU * U_REL**2 - loss) / 1e9:.2f} GN")
    out(f"  closed form of the loss, (m_c+m_s)(GM/r)(1 - r_b/r) = "
        f"{M_TOT * GM / R_OP * (1 - R_BUILD / R_OP) / 1e9:.2f} GN")
    out(f"  strain (r - r_b)/r_b = {(R_OP - R_BUILD) / R_BUILD:.5f};  EA x strain = "
        f"{EA_C * (R_OP - R_BUILD) / R_BUILD / 1e9:.1f} GN")
    out(f"  T / (mu U^2) = {T / (MU * U_REL**2):.4f}")
    out(f"  relative speed at which mu U^2 = 683.0 GN: {np.sqrt(T_BOOK / MU):.0f} m/s")
    return T


def part_B(out, T):
    out("")
    out("=" * 78)
    out("B. THE STRAIGHT CABLE THROUGH A STATIONARY MASS")
    out("=" * 78)
    out("Rigid gap: (m_c+m_s) w^2 - 2 m_c U k w + (m_c U^2 - T) k^2 = 0")
    out("  discriminant/k^2 = (m_c+m_s) T - m_c m_s U^2 ; steady when T >= mu U^2")
    d = M_TOT * T - M_C * M_S * U_REL**2
    out(f"  (m_c+m_s) T - m_c m_s U^2 = {d:.4e}  -> {'steady' if d >= 0 else 'a bend GROWS'}")
    cg = np.sqrt((MU * U_REL**2 - T) / M_TOT)
    out(f"  growth rate = k x sqrt((mu U^2 - T)/(m_c+m_s)) = k x {cg:.1f} m/s")
    out(f"  the bend travels at m_c U/(m_c+m_s) = {M_C * U_REL / M_TOT:.0f} m/s with the cable, over the casing")
    out("  wavelength      growth rate      e-folding time")
    for lam in (44473e3, 4447e3, 1000e3, 100e3, 10e3, 1e3):
        k = 2 * np.pi / lam
        s = straight_rigid_growth(k, T=T)
        out(f"  {lam / 1e3:9.0f} km   {s:.4e} 1/s   {1 / s:10.2f} s   (formula {k * cg:.4e})")
    out("")
    out("Spring across the gap, stiffness kappa = m_s (2 pi f_b)^2. Largest growth")
    out("rate over all wavelengths from 44,473 km down to 20 m, no damping:")
    ks = 2 * np.pi / np.geomspace(44473e3, 20.0, 6000)
    for fb in (0.01, 0.1, 1.0, 10.0, 100.0):
        kap = M_S * (2 * np.pi * fb)**2
        gr = np.array([max(straight_spring_roots(k, kap, T=T).real) for k in ks])
        j = np.argmax(gr)
        band = ks[gr > 1e-9 * max(gr.max(), 1e-30)]
        out(f"  f_b = {fb:6.2f} Hz  kappa = {kap:.3e} N/m2  max growth {gr[j]:.4e} 1/s at "
            f"wavelength {2 * np.pi / ks[j] / 1e3:.3f} km; unstable from {2 * np.pi / band.min() / 1e3:.0f} km"
            f" down to {2 * np.pi / band.max():.1f} m")
    out("")
    out("Same, with the tension raised to mu U^2 (the one-radius value), f_b = 1 Hz:")
    kap = M_S * (2 * np.pi * 1.0)**2
    for Tt, name in ((MU * U_REL**2 * 1.0001, "T = mu U^2 x 1.0001"), (2 * MU * U_REL**2, "T = 2 mu U^2"),
                     (1.2 * M_C * U_REL**2, "T = 1.2 m_c U^2 (subsonic)")):
        gr = np.array([max(straight_spring_roots(k, kap, T=Tt).real) for k in ks])
        j = np.argmax(gr)
        out(f"  {name:28s} max growth {gr[j]:.4e} 1/s at wavelength {2 * np.pi / ks[j] / 1e3:.3f} km")


def part_C(out):
    out("")
    out("=" * 78)
    out("C. CHECK AGAINST DOARE (2010), J. Sound Vib. 329, pp. 72-83")
    out("=" * 78)
    out("His Eq. (1), p. 73, is my rigid-gap equation with bending EI, foundation S,")
    out("tension N and a viscous damper c added: fluid mass M = my cable m_c, pipe")
    out("mass m = my casing m_s. beta = M/(M+m). v = U sqrt(M/N) (tensioned pipe),")
    out("v = U sqrt(beta) tau/eta with tau = sqrt((M+m)/S), eta = (EI tau^2/(M+m))^(1/4).")

    def crit(fn_growth, lo, hi):
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if fn_growth(mid) > 0:
                hi = mid
            else:
                lo = mid
        return 0.5 * (lo + hi)

    EI = 1.0e15   # any value; the criteria below do not depend on it
    out("")
    out("Tensioned pipe, N = 683.0 GN, EI = 1e15 N m2 (arbitrary):")
    out("  beta      v_i mine (no damping)   Eq.(15) sqrt(1/(1-beta))   v_i mine (damped)   Eq.(18)")
    for mc, ms in ((M_C, M_S), (50000.0, 50000.0), (20000.0, 80000.0)):
        beta = mc / (mc + ms)
        eta = np.sqrt(EI / T_BOOK)
        kk = np.geomspace(1e-4, 30, 500) / eta

        def g_und(U):
            return max(straight_rigid_growth(k, T=T_BOOK, U=U, m_c=mc, m_s=ms, EI=EI) for k in kk) - 1e-12

        def g_dmp(U):
            tau = np.sqrt(EI * (mc + ms)) / T_BOOK
            cdim = 0.05 * (mc + ms) / tau
            return max(straight_rigid_growth(k, T=T_BOOK, U=U, m_c=mc, m_s=ms, EI=EI, c=cdim) for k in kk) - 1e-12

        Uu = crit(g_und, 10.0, 1e6)
        Ud = crit(g_dmp, 10.0, 1e6)
        sc = np.sqrt(mc / T_BOOK)
        out(f"  {beta:.4f}    {Uu * sc:.4f}                  {np.sqrt(1 / (1 - beta)):.4f}"
            f"                     {Ud * sc:.4f}              1")
    out(f"  In metres per second for the book's pair: undamped limit {np.sqrt(T_BOOK / MU):.0f} m/s,")
    out(f"  damped limit sqrt(N/M) = {np.sqrt(T_BOOK / M_C):.0f} m/s. The book runs at 8,847 m/s,"
        f" v = {U_REL * np.sqrt(M_C / T_BOOK):.3f}.")
    out(f"  Eq.(16): absolute if v > sqrt(8/(8-9 beta)); for beta = {M_C / M_TOT:.4f}, 8 - 9 beta ="
        f" {8 - 9 * M_C / M_TOT:.4f} < 0, so convective.")
    out("")
    out("Pipe on an elastic foundation, N = 0, EI = 1e15 N m2, S = 1e3 N/m2 (arbitrary):")
    out("  beta      v_i mine (no damping)   Eq.(9) sqrt(2/(1-beta))    v_i mine (damped)   Eq.(11) sqrt(2)")
    S = 1.0e3
    for mc, ms in ((M_C, M_S), (50000.0, 50000.0), (20000.0, 80000.0)):
        beta = mc / (mc + ms)
        tau = np.sqrt((mc + ms) / S)
        eta = (EI * tau**2 / (mc + ms))**0.25
        kk = np.geomspace(0.02, 30, 3000) / eta

        def g_und(U):
            return max(straight_rigid_growth(k, T=0.0, U=U, m_c=mc, m_s=ms, EI=EI, S=S) for k in kk) - 1e-12

        def g_dmp(U):
            cdim = 0.05 * (mc + ms) / tau
            return max(straight_rigid_growth(k, T=0.0, U=U, m_c=mc, m_s=ms, EI=EI, S=S, c=cdim) for k in kk) - 1e-12

        Uu = crit(g_und, 1.0, 1e6)
        Ud = crit(g_dmp, 1.0, 1e6)
        sc = np.sqrt(beta) * tau / eta
        out(f"  {beta:.4f}    {Uu * sc:.4f}                  {np.sqrt(2 / (1 - beta)):.4f}"
            f"                     {Ud * sc:.4f}              {np.sqrt(2):.4f}")


def part_D(out):
    out("")
    out("=" * 78)
    out("D. THE RING WITH GRAVITY (questions a and e)")
    out("=" * 78)
    P = params()
    out("Checks of the ring equations against known cases:")
    # 1. a ring of free particles in orbit: Hill's equations, frequencies 0 and Omega
    r = R_OP; v0 = np.sqrt(GM / r); Om = v0 / r
    A = body_blocks(1, 1.0, Om, 0.0, 0.0, GM / r**2, r)
    lam = pencil_eigs(*A)
    out(f"  1. free particles in orbit, n = 1: max growth {max(lam.real):.2e} 1/s; frequencies seen from"
        f" the ground frame of the stars: {np.sort(np.abs(lam.imag)) / Om} x Omega")
    out("     (expected: no growth; epicyclic frequency Omega, shifted by n Omega: 0, 0, 1, 2... )")
    # 2. an inextensible hoop in orbit, no tension: shift grows at Omega/sqrt(2)
    A = body_blocks(1, 1.0, Om, 0.0, 1e9 * r**2 * Om**2, GM / r**2, r)
    lam = pencil_eigs(*A)
    out(f"  2. stiff hoop at circular speed, n = 1: growth {max(lam.real):.6e} 1/s;"
        f" hand result Omega/sqrt(2) = {Om / np.sqrt(2):.6e} 1/s")
    # 3. large n, rigid gap: the straight formula
    cg = np.sqrt((MU * U_REL**2 - P["T"]) / M_TOT)
    for n in (1000, 100000):
        gr, _, _ = ring_growth(n, P)
        out(f"  3. ring, rigid gap, n = {n}: growth {gr:.6e} 1/s; straight formula (n/R) x {cg:.1f} = {n / r * cg:.6e}")

    out("")
    out("Growth of the shapes n = 1 to 30, book's ring at 700 km. Rigid gap. Casing")
    out("with no stiffness along its length (expansion joints, EA_s = 0):")
    out("   n    growth 1/s     e-fold       pattern speed over the casing, m/s")
    rows = []
    for n in list(range(1, 31)) + [50, 100, 300, 1000, 3000, 10000]:
        gr, im, _ = ring_growth(n, P)
        # pattern angular speed = -Im(lambda)/n ; speed over the casing
        vp = (-im / n - P["Os"]) * r
        rows.append((n, gr))
        if gr > 1e-12:
            ef = 1 / gr
            efs = f"{ef / 3600:8.2f} h" if ef > 3600 else f"{ef:8.1f} s"
            out(f"  {n:5d}  {gr:.4e}   {efs}   {vp:10.0f}")
        else:
            out(f"  {n:5d}  no growth ({gr:.1e})")
    ngrow = sum(1 for n, g_ in rows if g_ > 1e-12)
    out(f"  shapes that grow: {ngrow} of {len(rows)} listed")

    out("")
    out("Variants at n = 1, 2, 3, 10, 100 (growth 1/s):")
    variants = [
        ("book, EA_s = 0", params()),
        ("casing EA_s = 3.53e11 N", params(EA_s=3.53e11)),
        ("cable inextensible (EA x 1e4)", params(EA_c=EA_C * 1e4)),
        ("T set to mu U^2 = 841.7 GN (*)", None),
    ]
    for name, PP in variants:
        if PP is None:
            # a ring brought to speed at ONE radius: both start at v0(R_OP)
            v0 = np.sqrt(GM / R_OP)
            vc = v0 + M_S * U_REL / M_TOT
            vs_e = -(v0 - M_C * U_REL / M_TOT)
            PP = params(v_c=vc, v_s=vs_e)
            name += f" v_c={vc:.0f}, v_s={vs_e:.0f}, T={PP['T'] / 1e9:.1f}"
        s = "  ".join(f"n={n}: {ring_growth(n, PP)[0]:.3e}" for n in (1, 2, 3, 10, 100))
        out(f"  {name}")
        out(f"      {s}")
    out("  (*) the same relative speed reached at one radius: T = mu U^2, the edge of the straight criterion")

    out("")
    out("The shift, n = 1 (question e), book's ring, rigid gap:")
    lam, vec = pencil_eigs(*ring_matrices(1, P), vectors=True)
    for j in np.argsort(-lam.real):
        x = vec[:, j] / vec[0, j] if abs(vec[0, j]) > 1e-12 else vec[:, j]
        out(f"  lambda = {lam[j].real:+.4e} {lam[j].imag:+.4e} i   [u, w_c, w_s] = "
            f"[{x[0]:.3f}, {x[1]:.3f}, {x[2]:.3f}]")
    gr = max(lam.real)
    out(f"  largest growth {gr:.4e} 1/s: e-folding {1 / gr:.0f} s = {1 / gr / 60:.1f} min")
    out(f"  for comparison, a rigid hoop that does not turn: sqrt(g/2R) = {np.sqrt(P['g'] / (2 * r)):.4e} 1/s"
        f" ({1 / np.sqrt(P['g'] / (2 * r)) / 60:.1f} min)")
    out("")
    out("With a spring across the gap (ring model), growth 1/s:")
    for fb in (0.1, 1.0, 10.0):
        kap = M_S * (2 * np.pi * fb)**2
        s = "  ".join(f"n={n}: {ring_growth(n, P, gap='spring', kappa=kap)[0]:.3e}" for n in (1, 2, 10, 100, 1000))
        out(f"  f_b = {fb:5.1f} Hz: {s}")
    return P


def load_response(P, q_per_m, L, V_over_casing=0.0, nmax=None, npts=121, span_factor=3.0, hold_casing=False):
    """Steady shape of the ring (rigid gap) under a radial load q (N/m, positive
    outward, so a weight is negative) spread evenly over an arc of length L on
    the casing, the load moving at V over the casing (east positive).
    hold_casing: the casing is held in place along its length (by the LIMs or
    the anchor lines; an assumption). A load that stands needs it: with the
    casing free to slide along the ring and no stiffness along its length,
    the standing bearing load on a tilted cable has nothing to push against
    and no steady shape exists.
    Returns local profile, the n = 0, 1 parts, and the sum of n >= 2."""
    R = P["R"]
    OmL = P["Os"] + V_over_casing / R
    if nmax is None:
        nmax = int(8 * 2 * np.pi * R / L)   # terms fall as 1/n^3
    half = L / (2 * R)
    xs = np.linspace(-span_factor * half, span_factor * half, npts)   # angles near the load
    ring = np.linspace(-np.pi, np.pi, 721)
    local = np.zeros(npts); whole = np.zeros(ring.size)
    low = {}
    chunk = 200000
    for n0 in range(1, nmax + 1, chunk):
        ns = np.arange(n0, min(n0 + chunk, nmax + 1))
        lamn = -1j * ns * OmL
        qn = q_per_m * L / (2 * np.pi * R) * np.sinc(ns * half / np.pi)
        un = np.empty(ns.size, dtype=complex)
        # vectorised 3x3 solve
        A = np.zeros((ns.size, 3, 3), dtype=complex)
        # build by evaluating the pencil for each n (analytic in n)
        for idx_body, (m, Om, T, EA, sgn, col) in enumerate((
                (P["m_c"], P["Oc"], P["T"], P["EA_c"], +1.0, 1),
                (P["m_s"], P["Os"], 0.0, P["EA_s"], -1.0, 2))):
            D = lamn + 1j * ns * Om
            g, f0 = P["g"], P["f0"]
            Tc = T + sgn * f0 * R            # tension plus the standing bearing load
            A[:, 0, 0] += m * (D**2 - Om**2 - 2 * g / R) + (T * ns**2 + EA) / R**2
            A[:, 0, col] += -2 * Om * m * D + 1j * ns * (Tc + EA) / R**2
            A[:, col, 0] += 2 * Om * m * D - 1j * ns * (Tc + EA) / R**2
            A[:, col, col] += m * D**2 + EA * ns**2 / R**2
        if hold_casing:
            A[:, 2, 2] += 1.0e15
        F = np.zeros((ns.size, 3, 1), dtype=complex); F[:, 0, 0] = qn
        x = np.linalg.solve(A, F)
        un = x[:, 0, 0]
        for n, u in zip(ns[:5], un[:5]):
            if n <= 5 and n0 == 1:
                low[int(n)] = u
        sel = ns >= 2
        local += 2 * np.real(np.exp(1j * np.outer(xs, ns[sel])) @ un[sel])
        if n0 == 1:
            nn = ns[sel][:5000]
            whole += 2 * np.real(np.exp(1j * np.outer(ring, nn)) @ un[sel][:5000])
    # n = 0: uniform load; each body keeps its angular momentum
    K0 = sum(m * (3 * Om**2 - 2 * P["g"] / R) for m, Om in ((P["m_c"], P["Oc"]), (P["m_s"], P["Os"]))) \
        + (P["EA_c"] + P["EA_s"]) / R**2
    u0 = q_per_m * L / (2 * np.pi * R) / K0
    return dict(xs=xs * R, local=local, ring=ring, whole=whole, low=low, u0=u0)


def part_E(out, P):
    out("")
    out("=" * 78)
    out("E. A LOAD THAT STANDS ON THE CASING (question b)")
    out("=" * 78)
    T = P["T"]; Teff = M_C * U_REL**2 - T
    out("Straight, rigid gap, steady in the casing's frame:  (T - m_c U^2) y'' = -q")
    out("  so under the load y'' = +q/(m_c U^2 - T): the curvature has the OPPOSITE")
    out("  sign to a string under tension. At a point load P the slope turns by")
    out("  P/(m_c U^2 - T) in the direction of the push, and only downstream.")
    gnet = P["f0"] / M_S
    cases = [
        ("Sec. 3.2 station, 20,000 kg/m on 1 km", 8000.0 * gnet, 1000.0, "11.6 mm"),
        ("Sec. 3.2 station, 100,000 kg/m on 100 m", 88000.0 * gnet, 100.0, "1.3 mm"),
        ("Sec. 16.2 Starship, 40 MN on 124 m", 40e6 / 124.0, 124.0, "< 0.2 mm"),
    ]
    out("")
    out("Ring model: the casing is held in place along its length (assumed; see the tool).")
    out("Bend across the loaded stretch (middle of the load against its two ends).")
    out("'toward the Earth' positive; q is the extra weight per metre.")
    for name, q, L, book in cases:
        out(f"  {name}")
        out(f"    extra load {q / 1e3:.1f} kN/m over {L:.0f} m = {q * L / 1e6:.1f} MN   (book: {book})")
        out(f"    string on 683 GN, q L^2/(8T):               {q * L**2 / (8 * T) * 1e3:+.3f} mm (a sag)")
        out(f"    string on 7,400 GN (the book's T_eff):      {q * L**2 / (8 * Teff) * 1e3:+.4f} mm (a sag)")
        out(f"    derived here, -q L^2/(8 (m_c U^2 - T)):     {-q * L**2 / (8 * Teff) * 1e3:+.4f} mm (a hump)")
        res = load_response(P, -q, L, hold_casing=True)
        xs, loc = res["xs"], res["local"]
        mid = loc[np.argmin(np.abs(xs))]
        edge = 0.5 * (np.interp(-L / 2, xs, loc) + np.interp(L / 2, xs, loc))
        out(f"    ring model, sum of harmonics n >= 2:        {-(mid - edge) * 1e3:+.4f} mm "
            f"(middle minus ends, toward the Earth positive)")
        up = np.interp(-L / 2, xs, loc); dn = np.interp(L / 2, xs, loc)
        out(f"      radial place of the cable at the west end {np.interp(-L / 2, xs, loc):+.4f} m, middle"
            f" {mid:+.4f} m, east end {np.interp(L / 2, xs, loc):+.4f} m (outward positive)")
        w = res["whole"]
        out(f"      whole-ring shape from n >= 2: from {w.min():+.2f} m to {w.max():+.2f} m (outward positive);"
            f" at the load {w[w.size // 2]:+.2f} m")
        out(f"      slope change scale P R/(m_c U^2 - T) = {q * L * P['R'] / Teff:.2f} m;"
            f"  on static tension P R/T = {q * L * P['R'] / T:.1f} m")
        out(f"      n = 0 (ring-average radius): {res['u0']:+.3f} m;  n = 1 (shift), amplitude"
            f" 2|u_1| = {2 * abs(res['low'][1]):.2f} m, sign at the load {np.sign(res['low'][1].real):+.0f}")
        out(f"      n = 2, 3 amplitudes 2|u_n|: {2 * abs(res['low'][2]):.2f} m, {2 * abs(res['low'][3]):.2f} m")
    out("")
    out("Note: the steady shapes above exist as solutions, but the rigid-gap ring is")
    out("unstable (Part D), so none of them would be held. No anchor lines in this model.")


def part_F(out, P):
    out("")
    out("=" * 78)
    out("F. A LOAD THAT MOVES ALONG THE CASING (question c)")
    out("=" * 78)
    T = P["T"]
    out("Straight, rigid gap, steady in the load's frame, load speed V over the casing")
    out("(east positive; the cable runs west at 8,847 m/s over the casing):")
    out("   [T - m_s V^2 - m_c (V + 8847)^2] y'' = -q")
    out("K(V) = m_s V^2 + m_c (V + U)^2 - T is never zero: its least value is")
    out(f"mu U^2 - T = {(MU * U_REL**2 - T) / 1e9:.1f} GN at V = -m_c U/(m_c+m_s) = {-M_C * U_REL / M_TOT:.0f} m/s (westward).")
    out("")
    out("   V east   K(V) GN   cable past load   sled net weight      bend across a 10 km sled")
    out("   m/s                m/s               N per kg (down +)    of 1,025 kg/m, mm (hump +)")
    msled = 1025.0; L = 10000.0
    for V in (0, 500, 1000, 2000, 4000, 6000, 6988, 8000, 10000, 15000, 20000, 25000, 30000):
        K = M_S * V**2 + M_C * (V + U_REL)**2 - T
        wnet = P["g"] - (V_S + V)**2 / P["R"]
        q = msled * wnet
        out(f"  {V:6d}   {K / 1e9:9.0f}   {V + U_REL:8.0f}        {wnet:+8.3f}            {q * L**2 / (8 * K) * 1e3:+9.3f}")
    out("   V west")
    for V in (1000, 4000, 6279, 7928, 8847, 11415, 15000, 30000):
        K = M_S * V**2 + M_C * (U_REL - V)**2 - T
        Kc = M_C * (U_REL - V)**2 - T
        wnet = P["g"] - (V_S - V)**2 / P["R"]
        q = msled * wnet
        out(f"  {V:6d}   {K / 1e9:9.0f}   {U_REL - V:8.0f}        {wnet:+8.3f}            {q * L**2 / (8 * K) * 1e3:+9.3f}"
            f"    (cable alone: {Kc / 1e9:+.0f} GN)")
    out("")
    out("Ring model check (rigid gap, harmonics n >= 2), 10 km sled, bend across it:")
    for V in (0.0, 10000.0, 30000.0, -7928.0):
        wnet = P["g"] - (V_S + V)**2 / P["R"]
        q = msled * wnet
        res = load_response(P, -q, L, V_over_casing=V, nmax=400000, hold_casing=(V == 0.0))
        xs, loc = res["xs"], res["local"]
        mid = loc[np.argmin(np.abs(xs))]
        edge = 0.5 * (np.interp(-L / 2, xs, loc) + np.interp(L / 2, xs, loc))
        K = M_S * V**2 + M_C * (V + U_REL)**2 - T
        out(f"  V = {V:+8.0f} m/s: ring {(mid - edge) * 1e3:+9.3f} mm outward at the middle;"
            f" straight formula {q * L**2 / (8 * K) * 1e3:+9.3f} mm")
    out("")
    out("Spring across the gap, steady in the load's frame (casing has no stiffness")
    out("of its own in this model): behind the load both bodies ripple with wavenumber")
    out("  k_w^2 = kappa [1/(m_s V^2) + 1/(m_c (V+U)^2 - T)]")
    out("   V east m/s    wavelength of the ripple, m, for f_b = 1 Hz and 10 Hz")
    for V in (100, 1000, 5000, 10000, 30000):
        s = []
        for fb in (1.0, 10.0):
            kap = M_S * (2 * np.pi * fb)**2
            kw = np.sqrt(kap * (1 / (M_S * V**2) + 1 / (M_C * (V + U_REL)**2 - T)))
            s.append(f"{2 * np.pi / kw:10.1f}")
        out(f"  {V:8d}      {s[0]}   {s[1]}")
    out("  (to first order the casing ripples at V/f_b: the load sets the casing ringing on the bearing)")


def deployment_state(U):
    """Both bodies start at circular speed at the build radius. Total masses and
    total angular momentum are kept. The radius follows the cable's stretch.
    Returns r, T, v_c (west), v_s (east), m_c, m_s at relative speed U."""
    v0b = np.sqrt(GM / R_BUILD)
    mc_b = M_C * R_OP / R_BUILD
    ms_b = M_S * R_OP / R_BUILD

    def state(r):
        mc = mc_b * R_BUILD / r; ms = ms_b * R_BUILD / r
        vcm = v0b * R_BUILD / r                # westward
        vc = vcm + ms * U / (mc + ms)
        vs_w = vcm - mc * U / (mc + ms)
        T = mc * vc**2 + ms * vs_w**2 - (mc + ms) * GM / r
        return T, vc, -vs_w, mc, ms

    lo, hi = R_BUILD, R_BUILD * 1.2
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        T = state(mid)[0]
        if T - EA_C * (mid - R_BUILD) / R_BUILD > 0:
            lo = mid
        else:
            hi = mid
    r = 0.5 * (lo + hi)
    T, vc, vs, mc, ms = state(r)
    return r, T, vc, vs, mc, ms


def part_G(out):
    out("")
    out("=" * 78)
    out("G. THE DEPLOYMENT (doubt 1; question d)")
    out("=" * 78)
    out("Relative speed U, radius from the cable's stretch, angular momentum kept.")
    out("Rigid gap, casing EA_s = 0. 'slack at' is the shift amplitude at which the")
    out("growing n = 1 shape would need the cable's tension to pass through zero.")
    out("")
    out("     U     alt    T      mu U^2   T/muU^2   growth n=1   n=2        n=100      slack at")
    out("    m/s    km     GN     GN                 1/s          1/s        1/s        m")
    for U in (0.0, 1.0, 10.0, 100.0, 500.0, 1000.0, 2000.0, 4000.0, 6000.0, 8000.0, 8847.0):
        r, T, vc, vs, mc, ms = deployment_state(U)
        P = params(r=r, v_c=vc, v_s=vs, m_c=mc, m_s=ms, T=T)
        mu = mc * ms / (mc + ms)
        g1 = ring_growth(1, P)[0]; g2 = ring_growth(2, P)[0]; g100 = ring_growth(100, P)[0]
        lam, vec = pencil_eigs(*ring_matrices(1, P), vectors=True)
        j = np.argmax(lam.real)
        x = vec[:, j]
        eps_per_u = abs((x[0] + 1j * x[1]) / r) / abs(x[0])      # strain per metre of radial amplitude
        tau = EA_C * eps_per_u                                  # N of tension swing per metre
        slack = T / tau if tau > 0 else float("inf")
        ratio = T / (mu * U**2) if U > 0 else float("nan")
        out(f"  {U:6.0f}  {(r - 6378137) / 1e3:6.1f}  {T / 1e9:7.2f}  {mu * U**2 / 1e9:7.2f}  {ratio:7.4f}"
            f"   {g1:.3e}   {g2:.3e}  {g100:.3e}  {slack:10.3g}")
    r, T, vc, vs, mc, ms = deployment_state(U_REL)
    out(f"  end state: r = {r:,.0f} m, T = {T / 1e9:.2f} GN, v_c = {vc:.1f}, v_s = {vs:.1f}  (book: 7,078,137; 683.0; 8,331; 516)")
    out("")
    out("Day 0 by hand (report, Part 2): an inextensible hoop at circular speed, shifted")
    out("by a, needs a tension swing of 1.5 (m_c+m_s) g a cos(phi) around the ring.")
    gb = GM / R_BUILD**2
    out(f"  at the build radius: 1.5 x {M_TOT * R_OP / R_BUILD:,.0f} kg/m x {gb:.3f} m/s2 = "
        f"{1.5 * M_TOT * R_OP / R_BUILD * gb / 1e6:.3f} MN per metre of shift.")
    out("  With T = 0 half of the ring would have to push. A cable cannot.")


def part_H(out, T):
    out("")
    out("=" * 78)
    out("H. DAMPERS AND BEARING LAWS, STRAIGHT MODEL (doubts 3 and 4)")
    out("=" * 78)
    out("Spring f_b = 1 Hz across the gap. Damper sizes as a fraction zeta of the")
    out("critical damping of the casing on the bearing, c = 2 zeta sqrt(kappa m_s).")
    out("Largest growth rate, 1/s, over wavelengths 44,473 km to 20 m:")
    ks = 2 * np.pi / np.geomspace(44473e3, 20.0, 3000)
    kap = M_S * (2 * np.pi * 1.0)**2
    ccrit = 2 * np.sqrt(kap * M_S)

    def scan(**kw):
        gr = np.array([max(straight_spring_roots(k, kap, T=kw.pop("Tt", T) if False else T, **kw).real) for k in ks])
        j = np.argmax(gr)
        return gr[j], 2 * np.pi / ks[j]

    def scanT(Tt, **kw):
        gr = np.array([max(straight_spring_roots(k, kap, T=Tt, **kw).real) for k in ks])
        j = np.argmax(gr)
        return gr[j], 2 * np.pi / ks[j]

    out("  law                                              zeta    max growth    at wavelength")
    g0, l0 = scan()
    out(f"  spring only                                      -       {g0:.4e}   {l0 / 1e3:.3f} km")
    for z in (0.01, 0.1, 1.0, 10.0):
        g_, l_ = scan(c_casing=z * ccrit)
        out(f"  + damper on the gap rate, casing's frame         {z:<6}  {g_:.4e}   {l_ / 1e3:.3f} km")
    for z in (0.01, 0.1, 1.0, 10.0):
        g_, l_ = scan(c_cable=z * ccrit)
        out(f"  + damper on the gap rate, cable's frame          {z:<6}  {g_:.4e}   {l_ / 1e3:.3f} km")
    for z in (0.01, 0.1, 1.0, 10.0):
        g_, l_ = scan(c_abs_cable=z * ccrit)
        out(f"  + damper on the cable's own sideways speed,      {z:<6}  {g_:.4e}   {l_ / 1e3:.3f} km")
    out("    in the cable's frame, no reaction on the casing (cannot be built from the casing)")
    out("")
    out("The same three with the tension at 1.2 mu U^2 (above the rigid-gap edge):")
    Tt = 1.2 * MU * U_REL**2
    g_, l_ = scanT(Tt)
    out(f"  spring only                                      -       {g_:.4e}   {l_ / 1e3:.3f} km")
    for z in (0.1, 1.0):
        g_, l_ = scanT(Tt, c_casing=z * ccrit)
        out(f"  + damper on the gap rate, casing's frame         {z:<6}  {g_:.4e}   {l_ / 1e3:.3f} km")
        g_, l_ = scanT(Tt, c_cable=z * ccrit)
        out(f"  + damper on the gap rate, cable's frame          {z:<6}  {g_:.4e}   {l_ / 1e3:.3f} km")
    out("")
    out("Any law at all that holds the gap: add the two equations of motion and the")
    out("bearing force drops out, whatever its law. With y_c = y_s the sum is the")
    out("rigid-gap equation, which has no bearing in it. (Algebra in the report.)")
    out("")
    out("Growth against wavelength for the spring alone, f_b = 1 Hz (rigid-gap value beside it):")
    cg = np.sqrt((MU * U_REL**2 - T) / M_TOT)
    for lam in (44473e3, 4447e3, 444.7e3, 100e3, 30e3, 10e3, 3e3, 1e3, 300.0, 100.0):
        k = 2 * np.pi / lam
        gr = max(straight_spring_roots(k, kap, T=T).real)
        out(f"  {lam / 1e3:10.1f} km   {gr:.4e} 1/s    rigid gap {k * cg:.4e} 1/s")


def schur_radial(n, lam, m, Om, T, EA, g, R, f0sgn_f0):
    """Radial impedance of one body at (n, lambda): Z u = radial force on it,
    with its own motion along the ring solved for (no force along the ring)."""
    A2, A1, A0 = body_blocks(n, m, Om, T, EA, g, R)
    A0 = A0.copy()
    A0[0, 1] += f0sgn_f0 * 1j * n / R
    A0[1, 0] += -f0sgn_f0 * 1j * n / R
    A = A2 * lam**2 + A1 * lam + A0
    return A[0, 0] - A[0, 1] * A[1, 0] / A[1, 1]


def part_I(out):
    """Written AFTER rounds 27, 27b and 28 were opened: direct checks of their
    particular figures with this round's own equations."""
    out("")
    out("=" * 78)
    out("I. CHECKS OF PARTICULAR FIGURES IN ROUNDS 27, 27b AND 28 (written after Step 3)")
    out("=" * 78)
    P = params()
    T = P["T"]; R = P["R"]
    D = MU * U_REL**2 - T
    out("I1. Round 28 A2, rigid gap with bending: cut-off where EI k^2 = mu U^2 - T")
    for EI in (8.82e12 + 1.244e14, 1.244e14, 8.82e12):
        kc = np.sqrt(D / EI); kf = kc / np.sqrt(2)
        rate = kf * np.sqrt((D - EI * kf**2) / M_TOT)
        out(f"    EI = {EI:.3e}: steady below {2 * np.pi / kc:.0f} m; fastest {1e3 / rate:.0f} ms at {2 * np.pi / kf:.0f} m")
    out("    (round 28: 182 m, 49 ms, 257 m; cable alone 176 m; casing alone 47 m)")

    out("I2. Round 28 A3, spring 1e7 N/m2 (no bending): cut-off, fastest growth")
    ks = 2 * np.pi / np.geomspace(200e3, 100.0, 8000)
    for kap in (1e5, 1e7):
        gr = np.array([max(straight_spring_roots(k, kap, T=T).real) for k in ks])
        j = np.argmax(gr); band = ks[gr > 1e-6]
        out(f"    kappa = {kap:.0e}: steady below {2 * np.pi / band.max():.0f} m; fastest {1e3 / gr[j]:.0f} ms at"
            f" {2 * np.pi / ks[j]:.0f} m   (round 28: 1e5: 9.4 km, 1.5 s, 14.0 km; 1e7: 936 m, 150 ms, 1.4 km)")

    out("I3. Round 28 A6: the casing mass at which the straight test passes")
    out(f"    tension held at 683.0 GN: m_s < T m_c/(m_c U^2 - T) = {T_BOOK * M_C / (M_C * U_REL**2 - T_BOOK):,.0f} kg/m (round 28: 9,529)")
    lo, hi = 1000.0, 12000.0
    for _ in range(80):
        ms = 0.5 * (lo + hi)
        g, f0, Tm = steady(m_s=ms)
        if Tm * (M_C + ms) - M_C * ms * U_REL**2 > 0:
            lo = ms
        else:
            hi = ms
    g, f0, Tm = steady(m_s=lo)
    out(f"    tension from the balance: {lo:,.0f} kg/m at T = {Tm / 1e9:.1f} GN (round 28: 10,673 kg/m; 757.3 GN at 10,665)")

    out("I4. Casing free along the ring (EA_s = 0) against 3.53e11 N, spring gap, growth 1/s")
    for kap in (1e3, 1e5):
        for n in (1, 1000, 10000, 16000):
            a = ring_growth(n, params(), gap="spring", kappa=kap)[0]
            b = ring_growth(n, params(EA_s=3.53e11), gap="spring", kappa=kap)[0]
            fa = f"{1 / a / 60:.2f} min" if a > 1e-7 else "none"
            fb = f"{1 / b / 60:.2f} min" if b > 1e-7 else "none"
            out(f"    kappa {kap:.0e}, n = {n:6d}: EA_s = 0: {fa:>10s};  EA_s = 3.53e11: {fb:>10s}")
    out("    (round 27 A3: 1e3: 4.3 min at 1,000 and 0.4 min at 10,000; 1e5: 0.1 and 4.3. Round 28: steady with a stiff casing)")

    out("I5. Round 27 A3: the even swelling, n = 0")
    K0 = sum(m * (3 * Om**2 - 2 * P["g"] / R) for m, Om in ((M_C, P["Oc"]), (M_S, P["Os"]))) + EA_C / R**2
    out(f"    period 2 pi sqrt(M/K0) = {2 * np.pi * np.sqrt(M_TOT / K0) / 60:.1f} min (round 27: 41.7 min)")

    out("I6. The gap swing any law must allow. From the two radial equations,")
    out("    Z_c u_c = -F and Z_s u_s = +F whatever F is, so (Z_c + Z_s) u_c = Z_s (u_c - u_s).")
    out("    For a motion exp(lambda t) the gap swing is |Z_c+Z_s|/|Z_s| per metre of cable,")
    out("    for EVERY law that acts across the gap only. Least value over all steady motions")
    out("    (real frequency), short shapes, where the rigid-gap ring has no steady motion of its own:")
    PP = params(EA_s=3.53e11)
    D_ = MU * U_REL**2 - T
    for n in (64, 250, 1000, 4000):
        om = np.linspace(-3, 3, 6001) * n * abs(PP["Oc"])
        Zc = np.array([schur_radial(n, 1j * w, M_C, PP["Oc"], PP["T"], PP["EA_c"], PP["g"], R, +PP["f0"]) for w in om])
        Zs = np.array([schur_radial(n, 1j * w, M_S, PP["Os"], 0.0, PP["EA_s"], PP["g"], R, -PP["f0"]) for w in om])
        with np.errstate(divide="ignore", invalid="ignore"):
            rr = np.abs(Zc + Zs) / np.abs(Zs)
        out(f"    n = {n:5d}: {np.nanmin(rr):.3f} m of gap per metre of cable")
    K = M_C * U_REL**2 - T
    out(f"    straight, by hand: (m_c+m_s)(mu U^2 - T)/(m_s (m_c U^2 - T)) = {M_TOT * D_ / (M_S * K):.4f}")
    out("    For shapes 1 to 16 the rigid-gap ring has steady motions of its own beside the growing")
    out("    one, so this floor is zero there and says nothing. Round 28's B1 figures (69.8 m ... 1.89 m)")
    out("    belong to one particular law and were not reproduced here.")

    out("I7. Round 28's 'law' in this round's straight model:")
    out("    F = -k_a y_s - c_a dy_s/dt + eta k^2 (d/dt + U d/dx) y_c ; F on the casing, -F on the cable")
    ka, ca, eta = 10.8, 504.0, 1e11

    def law_growth(k, eta_on=True, kgap=0.0, cgap=0.0, ka_=ka, ca_=ca):
        i = 1j
        e = eta * k**2 if eta_on else 0.0
        # unknowns y_c, y_s ; residual = inertia - forces
        A2 = np.array([[M_C, 0], [0, M_S]], dtype=complex)
        A1 = np.array([[2 * i * k * U_REL * M_C + e, -ca_],
                       [-e, ca_]], dtype=complex)
        A0 = np.array([[-M_C * U_REL**2 * k**2 + T * k**2 + e * i * k * U_REL, -ka_],
                       [-e * i * k * U_REL, ka_]], dtype=complex)
        for row, sgn in ((0, 1.0), (1, -1.0)):
            A0[row, 0] += sgn * kgap; A0[row, 1] -= sgn * kgap
            A1[row, 0] += sgn * cgap; A1[row, 1] -= sgn * cgap
        return max(pencil_eigs(A2, A1, A0).real)

    for lam_km in (400.0, 209.0, 100.0, 44.5, 20.0, 11.1, 6.3):
        k = 2 * np.pi / (lam_km * 1e3)
        a = law_growth(k)
        b = law_growth(k, eta_on=False)
        c = law_growth(k, kgap=100.0)
        d = law_growth(k, eta_on=False, ka_=0.0, ca_=0.0)
        out(f"    {lam_km:6.1f} km: the law {a:+.3e} 1/s; hold alone {b:+.3e}; law + 100 N/m2 on the gap {c:+.3e};"
            f" no force law at all {d:+.3e}")
    out("    (round 28 B2: no growth from 100 waves down; hold alone grows slowly or not; a spring left on the gap brings growth back)")

    out("I8. Where the cable would go slack: amplitude at which the growing shape needs zero tension")
    out("      U m/s    T GN     n = 1        n = 2        n = 8        n = 100")
    for U in (1.0, 10.0, 100.0, 500.0, 2000.0, 8847.0):
        r, Tt, vc, vs, mc, ms = deployment_state(U)
        PP = params(r=r, v_c=vc, v_s=vs, m_c=mc, m_s=ms, T=Tt)
        row = []
        for n in (1, 2, 8, 100):
            lam, vec = pencil_eigs(*ring_matrices(n, PP), vectors=True)
            x = vec[:, np.argmax(lam.real)]
            tau = EA_C * abs((x[0] + 1j * n * x[1]) / r) / abs(x[0])
            row.append(f"{Tt / tau:10.3g} m")
        out(f"    {U:7.0f}  {Tt / 1e9:7.3f}  " + "  ".join(row))


def main():
    which = sys.argv[1:] or list("ABCDEFGHI")
    T = steady()[2]
    P = params()
    if "A" in which:
        o = Tee("A_steady_and_tension.txt"); part_A(o); o.close()
    if "B" in which:
        o = Tee("B_straight.txt"); part_B(o, T); o.close()
    if "C" in which:
        o = Tee("C_doare_check.txt"); part_C(o); o.close()
    if "D" in which:
        o = Tee("D_ring.txt"); part_D(o); o.close()
    if "E" in which:
        o = Tee("E_standing_load.txt"); part_E(o, P); o.close()
    if "F" in which:
        o = Tee("F_moving_load.txt"); part_F(o, P); o.close()
    if "G" in which:
        o = Tee("G_deployment.txt"); part_G(o); o.close()
    if "H" in which:
        o = Tee("H_dampers.txt"); part_H(o, T); o.close()
    if "I" in which:
        o = Tee("I_checks_of_rounds_27_28.txt"); part_I(o); o.close()


if __name__ == "__main__":
    main()
