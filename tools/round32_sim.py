"""Round 32: time simulations of masses, springs, gravity and the bearing's force.

Written new for round 32 (2026-12-09), from Newton's second law. Nothing is
imported from the tools of rounds 26 to 31, and nothing here comes from the
launch loop literature.

Two models, both made of point masses that are moved forward in time by the
forces on them (velocity Verlet):

Stretch   a straight stretch. The cable is a row of masses joined by springs
          that runs along x on a conveyor. Between two eyelets (x = 0 and
          x = L) it is free; outside them a guide holds it on the axis. A
          casing (a second row of masses that does not run, with no tension
          along it) can ride on the cable through the bearing.

Ring      the closed ring around a point-mass Earth, in its own plane. The
          cable masses run retrograde, the casing masses go with the Earth,
          and the bearing joins each casing mass to the cable beside it.

The bearing's force acts between a casing mass and the two cable masses on
either side of it (shared by how close each is), equal and opposite, across
the gap. Its law is the caller's choice; the book gives none.

Book: Orbital Ring Engineering, Volume I (report only, nothing is written to
the book).
"""
from __future__ import annotations

import math
import numpy as np

# ---------------------------------------------------------------- the book's figures
GM = 3.986004418e14          # m^3/s^2
R_RING = 7_078_137.0         # m, 700 km
M_CABLE = 103_569.0          # kg/m, cable with its hardware
M_CASING = 12_000.0          # kg/m
V_CABLE = 8_330.8            # m/s, retrograde, in space
V_CASING = 516.1             # m/s, with the Earth
V_REL = V_CABLE + V_CASING   # 8,846.9 m/s, the cable past the casing
EA_CABLE = 500e9 * 54.64     # N, 500 GPa on 54.64 m^2
T_BOOK = 683.0e9             # N
G_RING = GM / R_RING**2      # 7.9561 m/s^2
G_NET = G_RING - V_CASING**2 / R_RING   # 7.918 m/s^2 on the casing
V_ORBIT = math.sqrt(GM / R_RING)        # 7,504.3 m/s
CIRC = 2.0 * math.pi * R_RING
OMEGA_E = V_CASING / R_RING

GAP = 0.100                  # m
GAP_PROTECT = 0.015          # m, the protection acts at this error
RATING_COMP = 2 * 287e3      # N/m, a pair of compensation tracks
CAP_SUPPORT = 2 * 245.5e3    # N/m, the two support tracks at their cap


def overlap(lo, hi, a, b):
    """Length of [lo, hi] that lies inside [a, b] (arrays lo, hi)."""
    return np.clip(np.minimum(hi, b) - np.maximum(lo, a), 0.0, None)


# =====================================================================================
#                                       STRETCH
# =====================================================================================
class Stretch:
    """A straight stretch of running cable, with or without the casing riding on it.

    Cable: n masses at spacing d on a conveyor of length ltot (periodic in x).
    Each is joined to the next by a spring of stiffness EA / rest length, set
    so that the tension is `tension` at spacing d. All masses start with
    speed v along +x.

    Free span 0 < x < span. For span < ltot the rest is the guide: there each
    cable mass is pulled to the axis (y = 0) by a spring and a damper that act
    on that mass (so the damping is of the cable's own motion). With
    guide = 0 the stretch is periodic: what leaves at x = ltot comes in at 0.

    Casing (optional): masses at fixed x, spacing dk, free in y only, no
    tension along it, an optional bending stiffness EI (a truss), each mass
    joined to the cable by the bearing.

    Bearing force on a casing mass, upward, for each meter of casing:
        f = ff - kb * (gap - gset) - cb * d(gap)/dt + extra
    gap = y_casing - y_cable at that place (0 is the 100 mm design gap),
    d(gap)/dt is what a gap sensor on the casing sees. The same force acts
    downward on the cable. `ff` is the commanded (feed-forward) support, here
    the known load standing on that casing mass. `law` can replace the whole
    expression (see _bearing).
    """

    def __init__(self, span=20e3, guide=4e3, d=10.0, v=0.0, tension=T_BOOK,
                 mc=M_CABLE, ea=EA_CABLE, casing=False, dk=None, mk=M_CASING,
                 kb=1e6, cb=0.0, ei=0.0, wg=200.0, zg=1.0, ramp_len=None,
                 casing_from=None, casing_to=None, law=None, lawpar=None,
                 hinge_every=None):
        self.span = float(span)
        self.ltot = float(span + guide)
        self.n = int(round(self.ltot / d))
        self.d = self.ltot / self.n
        self.periodic = guide <= 0.0
        self.v0 = float(v)
        self.mc = mc
        self.tension0 = tension
        self.ea = ea
        self.m = mc * self.d                      # mass of one cable mass
        self.l0 = self.d / (1.0 + tension / ea)   # rest length
        self.ks = ea / self.l0
        self.x = np.arange(self.n) * self.d
        self.y = np.zeros(self.n)
        self.vx = np.full(self.n, self.v0)
        self.vy = np.zeros(self.n)
        self.wg = wg
        self.zg = zg
        self.ramp_len = ramp_len if ramp_len is not None else max(5 * self.d, 0.02 * max(guide, 1.0))
        self.t = 0.0
        # load pushed directly on the cable (Part A steps 1 and 2)
        self.cable_load = None      # (x0, length, func(t) -> N, downward positive)
        # casing
        self.casing = casing
        self.law = law
        self.lawpar = lawpar or {}
        self.kb = kb
        self.cb = cb
        self.ei = ei
        self.work_bearing = 0.0     # work done by the bearing's force on the two bodies
        self.work_load = 0.0
        self.work_guide = 0.0
        self.eta = 0.0              # 1/s, a drag on the cable's sideways speed as seen from the ground,
                                    # used only to let a slow string come to rest (0 = none)
        self.cable_force = None     # round 33: function (stretch, x of each cable mass) -> N on each cable mass
        self.moving = []            # round 33: functions (stretch, t) -> (load N/m down, commanded support N/m)
        if casing:
            dk = dk or self.d
            a = 0.0 if casing_from is None else casing_from
            b = (self.ltot if self.periodic else self.span) if casing_to is None else casing_to
            self.nk = int(round((b - a) / dk))
            self.dk = (b - a) / self.nk
            self.xk = a + (np.arange(self.nk) + 0.5) * self.dk
            self.yk = np.zeros(self.nk)
            self.vyk = np.zeros(self.nk)
            self.mk_line = np.full(self.nk, mk)      # kg/m, casing with what stands on it
            self.ff = np.zeros(self.nk)              # N/m, commanded support
            self.casing_force = np.zeros(self.nk)    # N/m, outside force on the casing (down = negative)
            self.extra = np.zeros(self.nk)           # N/m, added bearing force (patterns)
            self.gset = np.zeros(self.nk)
            self.yref = np.zeros(self.nk)            # reference shape for laws that use one
            self.gap_prev = None
            self.loads = []                          # (weights per node [m of load on node], func(t) N, mass kg)
            self.fb_last = np.zeros(self.nk)
            self.hinge = None
            if hinge_every:
                # no bending moment carried at these joints
                self.hinge = (np.floor((self.xk - a) / hinge_every)).astype(int)
        self._acc()

    # ------------------------------------------------------------------ loads
    def set_cable_load(self, x0, length, func):
        self.cable_load = (x0, length, func)

    def add_casing_load(self, x0, length, func, mass=0.0, feed_forward=True, ff_shape=None):
        """A load standing on the casing over [x0 - length/2, x0 + length/2].

        func(t) is its weight in N (downward). mass is its inertia in kg.
        With feed_forward the bearing's commanded support is raised by the
        same weight, at the same place, unless ff_shape (N/m per N of load,
        one value per casing mass, summing to 1/dk) says where instead.
        """
        w = overlap(self.xk - self.dk / 2, self.xk + self.dk / 2, x0 - length / 2, x0 + length / 2)
        w = w / max(w.sum(), 1e-30)            # share of the load on each casing mass
        self.mk_line = self.mk_line + mass * w / self.dk
        shape = None
        if feed_forward:
            shape = (w / self.dk) if ff_shape is None else ff_shape
        self.loads.append((w, func, shape))

    # ------------------------------------------------------------------ forces
    def _bearing(self, gap, gapdot, t):
        """Bearing force on each casing mass, N per meter of casing, upward."""
        if self.law is not None:
            return self.law(self, gap, gapdot, t)
        return self.ff - self.kb * (gap - self.gset) - self.cb * gapdot + self.extra

    def _acc(self):
        n, d = self.n, self.d
        x, y = self.x, self.y
        # springs between each mass and the next (periodic)
        dx = np.empty(n)
        dx[:-1] = x[1:] - x[:-1]
        dx[-1] = x[0] + self.ltot - x[-1]
        dx = (dx + 0.5 * self.ltot) % self.ltot - 0.5 * self.ltot
        dy = np.empty(n)
        dy[:-1] = y[1:] - y[:-1]
        dy[-1] = y[0] - y[-1]
        ln = np.hypot(dx, dy)
        ten = self.ks * (ln - self.l0)
        self.ten = ten
        fxs = ten * dx / ln
        fys = ten * dy / ln
        fx = fxs.copy()
        fy = fys.copy()
        fx[1:] -= fxs[:-1]
        fx[0] -= fxs[-1]
        fy[1:] -= fys[:-1]
        fy[0] -= fys[-1]
        xm = x % self.ltot
        self._fg = None
        self._flc = None
        self._fbk = None
        fgy = np.zeros(n) if (not self.periodic or self.eta > 0.0) else None
        if not self.periodic:
            ing = xm > self.span
            if ing.any():
                xi = xm[ing]
                ramp = np.minimum(1.0, np.minimum((xi - self.span), (self.ltot - xi)) / self.ramp_len)
                fgy[ing] = -self.m * ramp * (self.wg**2 * y[ing] + 2 * self.zg * self.wg * self.vy[ing])
        if self.eta > 0.0:
            fgy += -self.m * self.eta * self.vy
        if fgy is not None:
            fy += fgy
            self._fg = fgy
        if self.cable_load is not None:
            x0, length, func = self.cable_load
            w = overlap(xm - d / 2, xm + d / 2, x0 - length / 2, x0 + length / 2)
            sw = w.sum()
            if sw > 0:
                fl = -func(self.t) * w / sw
                fy += fl
                self._flc = fl
        if self.cable_force is not None:                 # round 33: any given sideways force on the cable masses (N, up positive)
            fcf = self.cable_force(self, xm)
            fy += fcf
            self._flc = fcf if self._flc is None else self._flc + fcf
        if self.casing:
            # cable masses in order of x, with one more on each side for the seam
            i0 = int(np.argmin(xm))
            order = (np.arange(n) + i0) % n
            xs = xm[order]
            idx = np.searchsorted(xs, self.xk, side='right') - 1     # -1 .. n-1
            ia = order[idx]                    # idx = -1 gives the last mass, which is right
            ib = order[(idx + 1) % n]
            xa = np.where(idx >= 0, xs[idx], xs[-1] - self.ltot)
            xb = np.where(idx + 1 < n, xs[(idx + 1) % n], xs[0] + self.ltot)
            dxab = xb - xa
            s = (self.xk - xa) / dxab
            ya, yb = y[ia], y[ib]
            ycab = (1 - s) * ya + s * yb
            gap = self.yk - ycab
            # what a gap sensor on the casing sees change, with the cable running under it
            sdot = -((1 - s) * self.vx[ia] + s * self.vx[ib]) / dxab
            gapdot = self.vyk - ((1 - s) * self.vy[ia] + s * self.vy[ib]) - (yb - ya) * sdot
            self.gap = gap
            self.gapdot = gapdot
            self.vy_cable_at = (1 - s) * self.vy[ia] + s * self.vy[ib]
            self._ia, self._ib, self._s = ia, ib, s
            # commanded support and loads
            ff = np.zeros(self.nk)
            fload = np.zeros(self.nk)
            for (w, func, shape) in self.loads:
                f = func(self.t)
                fload -= f * w / self.dk
                if shape is not None:
                    ff += f * shape
            for mv in self.moving:                           # round 33: loads that travel along the casing
                q, c = mv(self, self.t)                      # N/m downward on each casing mass, N/m commanded support
                fload -= q
                ff += c
            self.ff = ff
            fb = self._bearing(gap, gapdot, self.t)          # N/m on the casing, upward
            self.fb_last = fb
            fbn = fb * self.dk                                # N on each casing mass
            # on the cable: equal and opposite, shared between the two masses; the small
            # part along x is what the same force does when the cable is tilted
            slope = (yb - ya) / dxab
            bcy = np.bincount(ia, weights=-fbn * (1 - s), minlength=n) + np.bincount(ib, weights=-fbn * s, minlength=n)
            bcx = (np.bincount(ia, weights=fbn * slope * (1 - s), minlength=n)
                   + np.bincount(ib, weights=fbn * slope * s, minlength=n))
            fy += bcy
            fx += bcx
            flk = (fload + self.casing_force) * self.dk
            fk = fbn + flk
            if self.ei > 0.0:
                fk += self._bending()
            self.ayk = fk / (self.mk_line * self.dk)
            self._fbk = (bcx, bcy, fbn, flk)
        self.ax = fx / self.m
        self.ay = fy / self.m

    def _power(self):
        """Power of the bearing's pair of forces, of the loads, and of the guide and drag,
        with the velocities as they are now (W)."""
        pb = pl = pg = 0.0
        if self._fg is not None:
            pg = float(np.dot(self._fg, self.vy))
        if self._flc is not None:
            pl += float(np.dot(self._flc, self.vy))
        if self._fbk is not None:
            bcx, bcy, fbn, flk = self._fbk
            pb = float(np.dot(bcx, self.vx - self.v0) + self.v0 * bcx.sum() + np.dot(bcy, self.vy) + np.dot(fbn, self.vyk))
            pl += float(np.dot(flk, self.vyk))
        return pb, pl, pg

    def _bending(self):
        """Force on each casing mass from the truss's bending stiffness (N)."""
        yk, dk = self.yk, self.dk
        if self.periodic:
            curv = (np.roll(yk, -1) - 2 * yk + np.roll(yk, 1)) / dk**2
            mom = self.ei * curv
            return -(np.roll(mom, -1) - 2 * mom + np.roll(mom, 1)) / dk**2 * dk
        curv = np.zeros(self.nk)
        curv[1:-1] = (yk[2:] - 2 * yk[1:-1] + yk[:-2]) / dk**2
        mom = self.ei * curv                 # free ends: no moment there
        if self.hinge is not None:
            jo = np.nonzero(np.diff(self.hinge))[0]
            mom[jo] = 0.0
            mom[jo + 1] = 0.0
        self.moment = mom
        q = np.zeros(self.nk)
        q[1:-1] = (mom[2:] - 2 * mom[1:-1] + mom[:-2]) / dk**2
        q[0] = (mom[1] - mom[0]) / dk**2
        q[-1] = (mom[-2] - mom[-1]) / dk**2
        return -q * dk

    # ------------------------------------------------------------------ time step
    def step(self, dt):
        """One step of velocity Verlet. Forces that depend on speed (dampers, the law's
        rate terms) are worked out with the speed predicted for the end of the step."""
        h = 0.5 * dt
        self.vx += h * self.ax
        self.vy += h * self.ay
        if self.casing:
            self.vyk += h * self.ayk
        # work of the forces that are not springs between the masses: the half-step
        # velocities with the mean of the old and new force is exact for this scheme
        pa = self._power()
        if self.casing:
            self.yk += dt * self.vyk
        self.x += dt * self.vx
        self.y += dt * self.vy
        self.t += dt
        ax0, ay0 = self.ax, self.ay
        self.vx += h * ax0
        self.vy += h * ay0
        if self.casing:
            ayk0 = self.ayk
            self.vyk += h * ayk0
        self._acc()
        self.vx -= h * ax0
        self.vy -= h * ay0
        if self.casing:
            self.vyk -= h * ayk0
        pb = self._power()
        self.vx += h * self.ax
        self.vy += h * self.ay
        if self.casing:
            self.vyk += h * self.ayk
        self.work_bearing += h * (pa[0] + pb[0])
        self.work_load += h * (pa[1] + pb[1])
        self.work_guide += h * (pa[2] + pb[2])

    def run(self, t_end, dt, rec_every=None, rec=None):
        nst = int(round((t_end - self.t) / dt))
        k = max(1, int(round(rec_every / dt))) if rec_every else None
        for i in range(nst):
            self.step(dt)
            if k and (i + 1) % k == 0 and rec is not None:
                rec(self)

    # ------------------------------------------------------------------ bookkeeping
    def energy(self):
        """Kinetic energy of everything and the springs' energy (J). The energy of the
        cable's run along x is taken out (v0), so that small changes can be seen."""
        ke = 0.5 * self.m * float(np.sum((self.vx - self.v0) ** 2 + self.vy**2))
        # the part of the run's energy that the masses exchange
        ke += self.m * self.v0 * float(np.sum(self.vx - self.v0))
        ln = self.ten / self.ks + self.l0
        pe = 0.5 * self.ks * float(np.sum((ln - self.l0) ** 2 - (self.d - self.l0) ** 2))
        if self.casing:
            ke += 0.5 * float(np.sum(self.mk_line * self.dk * self.vyk**2))
            if self.ei > 0.0:
                if self.periodic:
                    curv = (np.roll(self.yk, -1) - 2 * self.yk + np.roll(self.yk, 1)) / self.dk**2
                else:
                    curv = np.zeros(self.nk)
                    curv[1:-1] = (self.yk[2:] - 2 * self.yk[1:-1] + self.yk[:-2]) / self.dk**2
                    if self.hinge is not None:
                        jo = np.nonzero(np.diff(self.hinge))[0]
                        curv[jo] = 0.0
                        curv[jo + 1] = 0.0
                pe += 0.5 * self.ei * float(np.sum(curv**2)) * self.dk
        return ke + pe

    def momentum_y(self):
        p = self.m * float(np.sum(self.vy))
        if self.casing:
            p += float(np.sum(self.mk_line * self.dk * self.vyk))
        return p

    def profile(self):
        """Cable's shape over the conveyor, sorted by x."""
        xm = self.x % self.ltot
        o = np.argsort(xm)
        return xm[o], self.y[o]

    def tension_mean(self):
        return float(self.ten.mean())


# =====================================================================================
#                                        RING
# =====================================================================================
class Ring:
    """The closed ring in its own plane, around a point-mass Earth.

    Cable: n masses joined by springs into a loop, running retrograde
    (clockwise, the angle of each mass falls). Casing: nk masses going with
    the Earth (counter-clockwise). Gravity is GM / r^2 toward the center on
    every mass. Nothing holds the ring to the Earth unless a hold is added.

    The cable's rest length is set so that the ring starts in balance on the
    circle of radius `radius` at the given speeds; the tension that balance
    asks for is `self.tension0` (it is found, not put in).

    Bearing between each casing mass and the cable beside it, for each meter
    of casing, pushing the casing outward (and the cable inward):
        f = ff - kb * (gap - gset) - cb * d(gap)/dt
    with gap = r_casing - r_cable at the casing mass's angle (0 is the design
    gap of 100 mm), ff the commanded support (the weight of the casing mass
    and of what is known to stand on it, at the design radius). `law` can
    replace the expression. The force is shared between the two cable masses
    on either side; angular momentum is kept exactly by the way it is shared.

    Casing joints: 'slide' leaves each casing mass free along the ring;
    'carry' joins neighbors by springs (ea_casing) that start with no force.
    """

    def __init__(self, n=1440, nk=None, radius=R_RING, v_cable=V_CABLE, v_casing=V_CASING,
                 mc=M_CABLE, mk=M_CASING, ea=EA_CABLE, kb=1e4, cb=0.0, law=None, lawpar=None,
                 joints='slide', ea_casing=1e11, casing=True, tension=None, gm=GM):
        self.gm = gm
        self.n = n
        self.nk = nk or n
        self.r0 = radius
        self.mc, self.mk0 = mc, mk
        self.casing = casing
        self.v_cable, self.v_casing = v_cable, v_casing
        th = 2 * np.pi * np.arange(n) / n
        self.xc = radius * np.cos(th)
        self.yc = radius * np.sin(th)
        # retrograde: clockwise
        self.vxc = v_cable * np.sin(th)
        self.vyc = -v_cable * np.cos(th)
        self.dl = 2 * np.pi * radius / n               # arc for each cable mass
        self.m = mc * self.dl
        g = gm / radius**2
        self.g_net = g - v_casing**2 / radius
        w_casing = mk * self.g_net if casing else 0.0  # N/m the casing presses on the cable
        chord = 2 * radius * math.sin(math.pi / n)
        # balance of one cable mass on the circle: 2 T sin(pi/n) = m (v^2/r - g) - w * arc
        t_need = (self.m * (v_cable**2 / radius - g) - w_casing * self.dl) / (2 * math.sin(math.pi / n))
        self.tension0 = t_need if tension is None else tension
        self.l0 = chord / (1.0 + self.tension0 / ea)
        self.ks = ea / self.l0
        self.ea = ea
        self.kb, self.cb = kb, cb
        self.law = law
        self.lawpar = lawpar or {}
        self.joints = joints
        self.t = 0.0
        if casing:
            nk = self.nk
            thk = 2 * np.pi * (np.arange(nk) + 0.5) / nk
            self.xk = radius * np.cos(thk)
            self.yk = radius * np.sin(thk)
            self.vxk = -v_casing * np.sin(thk)
            self.vyk = v_casing * np.cos(thk)
            self.dlk = 2 * np.pi * radius / nk
            self.mkn = np.full(nk, mk * self.dlk)       # kg on each casing mass
            self.load_mass = np.zeros(nk)               # kg of load on each casing mass
            self.gset = np.zeros(nk)
            self.rref = np.full(nk, radius)
            self.extra_r = np.zeros(nk)                 # N, outside radial force on casing masses
            self.extra_t = np.zeros(nk)                 # N, outside force along the ring on casing masses
            self.ea_casing = ea_casing
            self.lk0 = 2 * radius * math.sin(math.pi / nk)
            self.hold = None                            # function(self) -> (fr, ft) outside forces on casing
            self._has_extra = False                     # set True when extra_r / extra_t are used
            self.lim = None                             # function(self) -> ft between casing and cable
        self.work_bearing = 0.0
        self.work_outside = 0.0
        self.work_mass = 0.0
        self._acc()

    # ------------------------------------------------------------------ helpers
    def polar_cable(self):
        r = np.hypot(self.xc, self.yc)
        th = np.arctan2(self.yc, self.xc)
        return r, th

    def polar_casing(self):
        r = np.hypot(self.xk, self.yk)
        th = np.arctan2(self.yk, self.xk)
        return r, th

    def set_load(self, masses):
        """Mass of load standing on each casing mass (kg). It has weight and inertia."""
        d = masses - self.load_mass
        # the load comes on at the speed of the casing under it: energy that comes with it
        rk = np.hypot(self.xk, self.yk)
        self.work_mass += float(np.sum(d * (0.5 * (self.vxk**2 + self.vyk**2) - self.gm / rk)))
        self.load_mass = masses.copy()

    # ------------------------------------------------------------------ forces
    def _bearing(self, gap, gapdot):
        if self.law is not None:
            return self.law(self, gap, gapdot)
        ff = (self.mkn + self.load_mass) * self.g_net / self.dlk
        return ff - self.kb * (gap - self.gset) - self.cb * gapdot

    def _acc(self):
        n = self.n
        xc, yc = self.xc, self.yc
        rc2 = xc * xc + yc * yc
        rc = np.sqrt(rc2)
        gf = -self.gm / (rc2 * rc)
        fx = self.m * gf * xc
        fy = self.m * gf * yc
        # springs
        dx = np.empty(n)
        dy = np.empty(n)
        dx[:-1] = xc[1:] - xc[:-1]
        dx[-1] = xc[0] - xc[-1]
        dy[:-1] = yc[1:] - yc[:-1]
        dy[-1] = yc[0] - yc[-1]
        ln = np.sqrt(dx * dx + dy * dy)
        ten = self.ks * (ln - self.l0)
        self.ten = ten
        fxs = ten * dx / ln
        fys = ten * dy / ln
        fx += fxs
        fy += fys
        fx[1:] -= fxs[:-1]
        fx[0] -= fxs[-1]
        fy[1:] -= fys[:-1]
        fy[0] -= fys[-1]
        self._fb = None
        if self.casing:
            xk, yk = self.xk, self.yk
            rk2 = xk * xk + yk * yk
            rk = np.sqrt(rk2)
            mtot = self.mkn + self.load_mass
            gk = -self.gm / (rk2 * rk)
            fkx = mtot * gk * xk
            fky = mtot * gk * yk
            thc = np.arctan2(yc, xc)
            thk = np.arctan2(yk, xk)
            two_pi = 2 * np.pi
            # the cable masses in order of angle, starting from the one at the smallest angle
            rel_c = (thc - thc[0]) % two_pi          # 0 for mass 0, rising with the index
            rel_k = (thk - thc[0]) % two_pi
            ia = np.searchsorted(rel_c, rel_k, side='right') - 1
            ib = ia + 1
            wrap = ib >= n
            ib[wrap] = 0
            tha = rel_c[ia]
            thb = rel_c[ib]
            thb[wrap] += two_pi
            dth = thb - tha
            s = (rel_k - tha) / dth
            ra, rb = rc[ia], rc[ib]
            dr = rb - ra
            gap = rk - ((1 - s) * ra + s * rb)
            # rates
            rdc = (xc * self.vxc + yc * self.vyc) / rc
            tdc = (xc * self.vyc - yc * self.vxc) / rc2
            rdk = (xk * self.vxk + yk * self.vyk) / rk
            tdk = (xk * self.vyk - yk * self.vxk) / rk2
            sdot = (tdk - ((1 - s) * tdc[ia] + s * tdc[ib])) / dth
            gapdot = rdk - ((1 - s) * rdc[ia] + s * rdc[ib]) - dr * sdot
            self.gap, self.gapdot = gap, gapdot
            self._rk, self._rc, self._rdk, self._rdc = rk, rc, rdk, rdc
            self._tdk = tdk
            self._ia, self._ib, self._s = ia, ib, s
            self._thk, self._thc = thk, thc
            fb = self._bearing(gap, gapdot) * self.dlk       # N on each casing mass, outward
            self.fb = fb
            slope = dr / dth                                  # dr/dtheta of the cable there
            # casing: radial fb, along the ring -fb * slope / r
            frk = fb
            ftk = -fb * slope / rk
            # cable masses: radial -fb * share, along the ring +fb * slope * share / r
            wa = 1 - s
            frc = np.bincount(ia, weights=-fb * wa, minlength=n) + np.bincount(ib, weights=-fb * s, minlength=n)
            torq = np.bincount(ia, weights=fb * slope * wa, minlength=n) + np.bincount(ib, weights=fb * slope * s, minlength=n)
            ftc = torq / rc
            if self.lim is not None:
                # a force along the ring between each casing mass and the cable (the LIMs)
                fl = self.lim(self)                           # N on the casing mass, prograde
                self.f_lim = fl
                ftk = ftk + fl
                tq = np.bincount(ia, weights=-fl * rk * wa, minlength=n) + np.bincount(ib, weights=-fl * rk * s, minlength=n)
                ftc = ftc + tq / rc
            ux, uy = xk / rk, yk / rk
            bkx = frk * ux - ftk * uy
            bky = frk * uy + ftk * ux
            fkx += bkx
            fky += bky
            okx = oky = None
            ex_r = self.extra_r
            ex_t = self.extra_t
            if self.hold is not None:
                hr, ht = self.hold(self)
                ex_r = ex_r + hr
                ex_t = ex_t + ht
            if self.hold is not None or self._has_extra:
                okx = ex_r * ux - ex_t * uy
                oky = ex_r * uy + ex_t * ux
                fkx += okx
                fky += oky
            if self.joints == 'carry':
                nk = self.nk
                ddx = np.empty(nk)
                ddy = np.empty(nk)
                ddx[:-1] = xk[1:] - xk[:-1]
                ddx[-1] = xk[0] - xk[-1]
                ddy[:-1] = yk[1:] - yk[:-1]
                ddy[-1] = yk[0] - yk[-1]
                lk = np.sqrt(ddx * ddx + ddy * ddy)
                tk = self.ea_casing / self.lk0 * (lk - self.lk0)
                self.ten_casing = tk
                gx = tk * ddx / lk
                gy = tk * ddy / lk
                fkx += gx
                fky += gy
                fkx[1:] -= gx[:-1]
                fkx[0] -= gx[-1]
                fky[1:] -= gy[:-1]
                fky[0] -= gy[-1]
            self.axk = fkx / mtot
            self.ayk = fky / mtot
            ucx, ucy = xc / rc, yc / rc
            bcx = frc * ucx - ftc * ucy
            bcy = frc * ucy + ftc * ucx
            fx += bcx
            fy += bcy
            self._fb = (bcx, bcy, bkx, bky, okx, oky)
        self.ax = fx / self.m
        self.ay = fy / self.m

    def _power(self):
        """Power of the bearing's pair of forces (with the LIMs') and of the outside forces (W)."""
        if self._fb is None:
            return 0.0, 0.0
        bcx, bcy, bkx, bky, okx, oky = self._fb
        pb = float(np.dot(bcx, self.vxc) + np.dot(bcy, self.vyc) + np.dot(bkx, self.vxk) + np.dot(bky, self.vyk))
        po = 0.0
        if okx is not None:
            po = float(np.dot(okx, self.vxk) + np.dot(oky, self.vyk))
        return pb, po

    # ------------------------------------------------------------------ time step
    def step(self, dt):
        """One step of velocity Verlet. Forces that depend on speed (dampers, the law's
        rate terms) are worked out with the speed predicted for the end of the step."""
        h = 0.5 * dt
        self.vxc += h * self.ax
        self.vyc += h * self.ay
        if self.casing:
            self.vxk += h * self.axk
            self.vyk += h * self.ayk
        pa = self._power()
        self.xc += dt * self.vxc
        self.yc += dt * self.vyc
        if self.casing:
            self.xk += dt * self.vxk
            self.yk += dt * self.vyk
        self.t += dt
        ax0, ay0 = self.ax, self.ay
        self.vxc += h * ax0
        self.vyc += h * ay0
        if self.casing:
            axk0, ayk0 = self.axk, self.ayk
            self.vxk += h * axk0
            self.vyk += h * ayk0
        self._acc()
        self.vxc -= h * ax0
        self.vyc -= h * ay0
        if self.casing:
            self.vxk -= h * axk0
            self.vyk -= h * ayk0
        pb = self._power()
        self.vxc += h * self.ax
        self.vyc += h * self.ay
        if self.casing:
            self.vxk += h * self.axk
            self.vyk += h * self.ayk
        self.work_bearing += h * (pa[0] + pb[0])
        self.work_outside += h * (pa[1] + pb[1])

    def run(self, t_end, dt, rec_every=None, rec=None, stop=None):
        nst = int(round((t_end - self.t) / dt))
        k = max(1, int(round(rec_every / dt))) if rec_every else None
        for i in range(nst):
            self.step(dt)
            if k and (i + 1) % k == 0:
                if rec is not None:
                    rec(self)
                if stop is not None and stop(self):
                    return False
        return True

    # ------------------------------------------------------------------ bookkeeping
    def energy(self):
        """Kinetic + gravity + springs (J), with the starting value's size in mind:
        differences of this number are what is compared with the work done."""
        rc = np.hypot(self.xc, self.yc)
        e = float(np.sum(0.5 * self.m * (self.vxc**2 + self.vyc**2) - self.gm * self.m / rc))
        ln = self.ten / self.ks + self.l0
        e += 0.5 * self.ks * float(np.sum((ln - self.l0) ** 2))
        if self.casing:
            rk = np.hypot(self.xk, self.yk)
            mt = self.mkn + self.load_mass
            e += float(np.sum(0.5 * mt * (self.vxk**2 + self.vyk**2) - self.gm * mt / rk))
            if self.joints == 'carry':
                e += 0.5 * self.ea_casing / self.lk0 * float(np.sum((self.ten_casing * self.lk0 / self.ea_casing) ** 2))
        return e

    def ang_momentum(self):
        """Angular momentum about the Earth's center, counter-clockwise positive (kg m^2/s)."""
        l = self.m * float(np.sum(self.xc * self.vyc - self.yc * self.vxc))
        if self.casing:
            mt = self.mkn + self.load_mass
            l += float(np.sum(mt * (self.xk * self.vyk - self.yk * self.vxk)))
        return l

    def shape_modes(self, which='cable', nmax=None):
        """Size of each shape of the ring's radius: mode 0 is the mean radius less the
        design radius, mode 1 is off-center, 2 is oval, and so on (m, amplitude)."""
        if which == 'cable':
            r, th = self.polar_cable()
        else:
            r, th = self.polar_casing()
        o = np.argsort(th)
        r, th = r[o], th[o]
        nn = r.size
        # masses are close to evenly spaced in angle; project on cos and sin directly
        nmax = nmax or min(64, nn // 4)
        u = r - self.r0
        out = np.empty(nmax + 1)
        out[0] = u.mean()
        w = np.diff(np.concatenate([th, [th[0] + 2 * np.pi]]))
        w = 0.5 * (w + np.roll(w, 1))
        for k in range(1, nmax + 1):
            a = np.sum(u * np.cos(k * th) * w) / np.pi
            b = np.sum(u * np.sin(k * th) * w) / np.pi
            out[k] = math.hypot(a, b)
        return out

    def mode_ab(self, k, which='cable'):
        """cos and sin parts of shape k of the radius (m), in space-fixed axes."""
        if which == 'cable':
            r, th = self.polar_cable()
        else:
            r, th = self.polar_casing()
        o = np.argsort(th)
        r, th = r[o], th[o]
        w = np.diff(np.concatenate([th, [th[0] + 2 * np.pi]]))
        w = 0.5 * (w + np.roll(w, 1))
        u = r - self.r0
        return (float(np.sum(u * np.cos(k * th) * w) / np.pi), float(np.sum(u * np.sin(k * th) * w) / np.pi))


# =====================================================================================
#                 A bearing law that follows the cable's smoothed path
# =====================================================================================
class FollowStretch:
    """Bearing law for Stretch (see the report, Part D.4).

    The casing knows the gap all along itself, its own shape and its own
    sideways speed. From the gap and its own shape it knows the cable's shape.
    All shapes are counted from a reference shape `ref`. The law:
      - smooths the cable's shape over the length `lf`; bends of the cable
        shorter than that pass through the gap and are not followed,
      - asks the casing to stand at 1/gam of that smoothed shape,
      - opens the gap a little more in proportion to how fast the casing's
        smoothed shape passes an observer riding along at speed `u` (tau),
      - pushes with a spring (k) and a damper (c) on the error between where
        the casing is and where it is asked to be,
      - and, if ti is given, moves the reference slowly to where the cable
        stands, so that the gap goes back to its design value in the long run.
    Error:  e = S[y_cable - ref] - gam * (y_casing - ref) - tau * S[d/dt y_casing + u d/dx y_casing]
    Force on the casing, each meter, upward:  f = ff + k * e + c * d/dt( S[y_cable] - gam * y_casing )
    S[] is the smoothing. The same force acts downward on the cable.
    """

    def __init__(self, k=1e6, gam=1.0, tau=0.0, zeta=0.3, lf=5e4, u=None, mk=M_CASING,
                 mc=M_CABLE, v=V_REL, ti=None, t2=300.0):
        self.k, self.gam, self.tau, self.lf = k, gam, tau, lf
        self.c = 2 * zeta * math.sqrt(k * mk / gam)
        self.u = gam * mc * v / (gam * mc + mk) if u is None else u
        self.ti, self.t2 = ti, t2
        self._w = None
        self.z = None
        self.t_last = None

    def _smooth(self, st, a):
        if st.periodic:
            if self._w is None:
                kk = 2 * np.pi * np.fft.rfftfreq(st.nk, st.dk)
                self._w = np.exp(-0.5 * (kk * self.lf) ** 2)
            return np.fft.irfft(np.fft.rfft(a) * self._w, st.nk)
        from scipy.ndimage import gaussian_filter1d
        return gaussian_filter1d(a, self.lf / st.dk, mode='nearest', truncate=3.0)

    def __call__(self, st, gap, gapdot, t):
        if self.ti is not None:
            if self.z is None:
                self.z = np.zeros(st.nk)
                self.t_last = t
            dt = t - self.t_last
            if dt > 0:
                self.z += dt * (gap - self.z) / self.t2
                st.yref -= dt * self.z / self.ti      # gap = y_casing - y_cable; the cable stands at y_casing - gap
                self.t_last = t
        yk = st.yk - st.yref
        if st.periodic:
            dydx = (np.roll(yk, -1) - np.roll(yk, 1)) / (2 * st.dk)
        else:
            dydx = np.gradient(yk, st.dk)
        sc = self._smooth(st, yk - gap)               # the cable's smoothed shape
        e = sc - self.gam * yk
        if self.tau:
            e = e - self.tau * self._smooth(st, st.vyk + self.u * dydx)
        edot = self._smooth(st, st.vyk - gapdot) - self.gam * st.vyk
        return st.ff + self.k * e + self.c * edot + st.extra


class FollowRing:
    """The same law on the ring, shape by shape around the ring (shape 0 is the mean
    radius, 1 is off-center, 2 is oval, ...). The reference `rg.rref` is a radius for
    each casing mass. gam and tau can differ for the shapes below n_low.
    u is the observer's speed for the tau term, along the cable's direction of travel,
    relative to the casing.
    """

    def __init__(self, ring, k=3e4, gam=1.0, tau=0.0, zeta=0.3, lf=2e5, u=None,
                 n_low=0, gam_low=None, tau_low=None, ti=None, t2=300.0, c_abs=0.0, ref='gap', h_low=False):
        nk = ring.nk
        # round 33: ref='casing' makes the reference the known standing shape (self.ff_ref, set by
        # the caller, m from the design radius) plus a trim that moves slowly (time ti) to where
        # the casing stands. ref='gap' is round 32's return, driven by the gap.
        self.ref_mode = ref
        self.ff_ref = np.zeros(nk)
        self.trim = np.zeros(nk)
        self.nk = nk
        nn = np.arange(nk // 2 + 1)
        self.nn = nn
        kk = nn / ring.r0
        self.h = np.exp(-0.5 * (kk * lf) ** 2)
        if h_low:
            self.h[nn < n_low] = 1.0        # round 33: no smoothing for the long shapes the casing copies fully
        gam_low = gam if gam_low is None else gam_low
        tau_low = tau if tau_low is None else tau_low
        self.gam_n = np.where(nn < n_low, gam_low, gam).astype(float)
        self.tau_n = np.where(nn < n_low, tau_low, tau).astype(float)
        self.k = k
        self.c = 2 * zeta * math.sqrt(k * ring.mk0 / max(gam, 1.0))
        vrel = ring.v_cable + ring.v_casing
        self.u = gam * ring.mc * vrel / (gam * ring.mc + ring.mk0) if u is None else u
        self.r0 = ring.r0
        self.ti, self.t2 = ti, t2
        self.z = np.zeros(nk)
        self.t_last = ring.t
        self.c_abs = c_abs

    def __call__(self, rg, gap, gapdot):
        nk = self.nk
        if self.ref_mode == 'casing':
            dt = rg.t - self.t_last
            if dt > 0 and self.ti is not None:
                self.trim += dt * (rg._rk - self.r0 - self.ff_ref - self.trim) / self.ti
            self.t_last = rg.t
            rg.rref = self.r0 + self.ff_ref + self.trim
        elif self.ref_mode == 'feed':
            # the known standing shape plus round 32's slow return driven by the gap itself, so
            # that the gap goes to its design value at every place in the long run
            dt = rg.t - self.t_last
            if dt > 0 and self.ti is not None:
                self.z += dt * (gap - self.z) / self.t2
                self.trim -= dt * self.z / self.ti
            self.t_last = rg.t
            rg.rref = self.r0 + self.ff_ref + self.trim
        elif self.ti is not None:
            dt = rg.t - self.t_last
            if dt > 0:
                self.z += dt * (gap - self.z) / self.t2
                rg.rref -= dt * self.z / self.ti
                self.t_last = rg.t
        u = rg._rk - rg.rref
        uh = np.fft.rfft(u)
        ch = np.fft.rfft(u - gap)                     # the cable's shape, seen from the casing
        vh = np.fft.rfft(rg._rdk)
        gh = np.fft.rfft(gapdot)
        # the cable runs toward falling angle: d/dx along its travel is -(1/r) d/dtheta
        du = -(1j * self.nn) * uh / self.r0
        eh = self.h * ch - self.gam_n * uh - self.tau_n * self.h * (vh + self.u * du)
        edh = self.h * (vh - gh) - self.gam_n * vh
        ff = (rg.mkn + rg.load_mass) * rg.g_net / rg.dlk
        f = ff + np.fft.irfft(self.k * eh + self.c * edh, nk)
        if self.c_abs:
            f = f - self.c_abs * rg._rdk
        return f


# =====================================================================================
#                                 Round 33 additions
# =====================================================================================
class FollowFine:
    """The following law for a stretch with ends (round 33).

    The same law as FollowStretch, with three choices for the reference shape:
      ref='flat'    the reference is the straight line the cable arrives on,
      ref='follow'  the reference moves slowly (time ti) to where the casing stands,
                    so that the law answers only a shape that is moving,
      ref='known'   the caller sets st.yref (ref_fn(st, t)), for example the corner that
                    a known load makes in the cable's path.
    The smoothing is done with one FFT on the casing's shape continued flat past its
    ends. The force is split into the commanded support st.ff and the feedback part,
    which is kept in self.f_feedback (N/m).
    """

    def __init__(self, k=1e7, gam=1.5, tau=1.0, zeta=0.3, lf=5e3, u=None, mk=M_CASING,
                 mc=M_CABLE, v=V_REL, ref='flat', ti=20.0, ref_fn=None):
        self.k, self.gam, self.tau, self.lf = k, gam, tau, lf
        self.c = 2 * zeta * math.sqrt(k * mk / gam)
        self.u = gam * mc * v / (gam * mc + mk) if u is None else u
        self.ref, self.ti, self.ref_fn = ref, ti, ref_fn
        self.plan = None            # (movement m, its rate m/s) of the casing that is planned (the gap as a tool)
        self._w = None
        self.t_last = None
        self.f_feedback = None

    def _smooth(self, st, a):
        if self._w is None:
            fill = int(math.ceil(6.0 * self.lf / st.dk)) + 2
            self._nfft = 1 << int(math.ceil(math.log2(st.nk + fill)))
            kk = 2 * np.pi * np.fft.rfftfreq(self._nfft, st.dk)
            self._w = np.exp(-0.5 * (kk * self.lf) ** 2)
            self._buf = np.empty(self._nfft)
        nk, nf = st.nk, self._nfft
        half = (nf - nk) // 2
        b = self._buf
        b[:nk] = a
        b[nk:nk + half] = a[-1]
        b[nk + half:] = a[0]
        return np.fft.irfft(np.fft.rfft(b) * self._w, nf)[:nk]

    def __call__(self, st, gap, gapdot, t):
        if self.t_last is None:
            self.t_last = t
        dt = t - self.t_last
        self.t_last = t
        ref_rate = 0.0
        if self.ref == 'follow' and dt > 0:
            ref_rate = (st.yk - st.yref) / self.ti
            st.yref += dt * ref_rate
        elif self.ref == 'gap' and dt > 0:
            # the reference moves slowly so as to bring the gap itself to its design value
            ref_rate = -gap / self.ti
            st.yref = st.yref + dt * ref_rate
        elif self.ref == 'known' and self.ref_fn is not None:
            new = self.ref_fn(st, t)
            if dt > 0:
                ref_rate = (new - st.yref) / dt
                self._ref_rate = ref_rate
            else:
                ref_rate = getattr(self, '_ref_rate', 0.0)
            st.yref = new
        yk = st.yk - st.yref
        vk = st.vyk - ref_rate                         # rates are counted from the moving reference too
        yc = yk - gap                                  # the cable's shape, counted from the reference
        vc = st.vyk - gapdot - ref_rate
        if self.plan is not None:
            # a planned movement of the casing is taken out of what the law holds the casing to
            yk = yk - self.plan[0]
            vk = vk - self.plan[1]
        dydx = np.gradient(yk, st.dk)
        # e = S[y_cable - ref] - gam (y_casing - ref) - tau S[v_casing + u d/dx (y_casing - ref)]
        # f = ff + k e + c d/dt(S[y_cable] - gam y_casing), with one smoothing for all the S[] parts
        s_in = self.k * (yc - self.tau * (vk + self.u * dydx)) + self.c * vc
        fb = self._smooth(st, s_in) - self.gam * (self.k * yk + self.c * vk)
        self.f_feedback = fb
        return st.ff + fb + st.extra
