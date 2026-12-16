#!/usr/bin/env python3
"""
Measured critical currents of superconducting tapes, for every tool that sizes a winding.
Book: Orbital Ring Engineering, Volume III (a study; nothing here is a default of the model, the book is not edited).
Use:  import tapes_measured as tm            (reads one small json; the tables are read when first asked for)
Run:  python tools/tapes_measured.py build   read the datasets under runs/round50_logs/tapes/ and write the cache
      python tools/tapes_measured.py check   the checks, to runs/round50_logs/partTAPE_checks.txt
      python tools/tapes_measured.py best    the table of the best tape at each point, to runs/round50_logs/partTAPE_best.txt
Brief: Vol_III/Claude_Code_instructions_round50_ladder_margin_2026-12-16.md.  Report: docs/round50_ladder_margin_2026-12.md.
Lookups: runs/round50_logs/lookup_tapes.md.

WHAT IS IN IT
  The Robinson Research Institute's HTS wire critical current database (Victoria University of Wellington; S. C. Wimbush
  and N. M. Strickland, IEEE Trans. Appl. Supercond. 27 (2017) 8000105; https://htsdb.wimbush.eu/; the datasets are on
  figshare, collection DOI 10.6084/m9.figshare.c.2861821, licence CC BY 4.0).  Every dataset of the database is held: one
  sample of each tape, with its critical current against temperature, field and field angle, up to 8 T (7 T for some).
  Beyond the database's field three published sources are used, each for the tapes it measured:
    Senatore, Bonura and Bagni 2024 (Supercond. Sci. Technol. 37 115013): Theva SE-003 and SuperOx 337-R at 20 K to 19 T;
    Babouche and others 2026 (Supercond. Sci. Technol. 39 085021): its model for a SuperPower HM tape, a Shanghai
      Superconductor tape and a Faraday Factory tape;
    the maker's slides (THEVA, GSI workshop, October 2023, slide 5): the plotted 20 K curve of its tape with artificial
      pinning, to 30 T.
  The figures taken from those sources are written out below as constants, each with where it was read.

ANGLES.  Every angle in this module is in the DATABASE's convention, which its Description.txt gives as "the angle of the
sample normal with respect to the applied field direction": 0 degrees is the field ACROSS the tape (along the tape's
normal, perpendicular to its wide face) and 90 degrees is the field ALONG the tape's face.  The two papers use the other
convention (their 0 is the field along the face).  The current always flows across the field.  The Theva tapes are grown
with the crystal's c axis tilted 30 degrees from the tape's normal, so their curves are not the same on the two sides of 0.

WHAT IS MEASURED AND WHAT IS NOT.  source='measured' gives database values only: interpolated between the measured
temperatures, fields and angles of that one sample, and nan outside them.  The other sources go beyond the database's
largest field, and only near 20 K, where the published high-field measurements are.  See ic_cm().
"""
import json
import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, 'data', 'tapes_measured')                 # the cache, tracked by git
LOGS = os.path.join(ROOT, 'runs', 'round50_logs')
RAW = os.path.join(LOGS, 'tapes')                                   # the datasets as downloaded (not in git)
CACHE = os.path.join(RAW, 'cache')
NAN = float('nan')
DB_CITE = ('S. C. Wimbush and N. M. Strickland, "A public database of high-temperature superconductor critical current data", IEEE Trans. Appl. Supercond. 27 (2017) '
           '8000105, DOI 10.1109/TASC.2016.2628700; The Robinson Research Institute HTS Wire Critical Current Database, https://htsdb.wimbush.eu/ ; figshare '
           'collection DOI 10.6084/m9.figshare.c.2861821')
DB_LICENSE = 'CC BY 4.0 (Creative Commons Attribution 4.0 International, as the database\'s site states for its datasets)'

# ----------------------------------------------------------------------------------------------------------------------
# The datasets: key, figshare id, maker, product, kind.  The rest of each entry of TAPES is read from the dataset itself.
# kind '2G': a coated conductor (a tape).  '1G': a wire of BSCCO filaments in silver, several times as thick.  'film': a
# film on a sapphire wafer, not a wire.  best() ranks the '2G' ones unless asked otherwise.
# ----------------------------------------------------------------------------------------------------------------------
DATASETS = (
    ('theva_ap', 25893079, 'THEVA', 'Pro-Line Advanced Pinning 2G HTS (TPL4622-AP)', '2G'),
    ('superpower_hm', 30184966, 'SuperPower', 'HM 2G HTS (SCS4050-HM)', '2G'),
    ('faraday_ybco', 23536374, 'Faraday Factory Japan', 'YBCO 2G HTS', '2G'),
    ('eastsuper_mf', 30338536, 'Eastsuper', 'MF 2G HTS', '2G'),
    ('scst_w12', 5309947, 'Shanghai Creative Superconductor Technologies', 'SCST-W12 2G HTS', '2G'),
    ('shanghai_hflt', 5331145, 'Shanghai Superconductor', 'High Field Low Temperature 2G HTS', '2G'),
    ('shanghai_lfht', 19185092, 'Shanghai Superconductor', 'Low Field High Temperature 2G HTS', '2G'),
    ('fujikura_fesc', 15095703, 'Fujikura', 'FESC 2G HTS', '2G'),
    ('fujikura_fysc', 3759321, 'Fujikura', 'FYSC 2G HTS', '2G'),
    ('superpower_ap', 4256624, 'SuperPower', 'Advanced Pinning 2G HTS (SCS12050-AP)', '2G'),
    ('superox_ybco', 13708690, 'SuperOx', 'YBCO 2G HTS', '2G'),
    ('superox_gdbco', 3759315, 'SuperOx', 'GdBCO 2G HTS', '2G'),
    ('samri', 8051966, 'Samri', '2G HTS', '2G'),
    ('theva_proline_2019', 3759327, 'THEVA', 'Pro-Line 2G HTS (TPL4420c, no artificial pinning)', '2G'),
    ('amsc_8502', 8341037, 'AMSC', 'Amperium Type 8502-350 coil formulation 2G HTS', '2G'),
    ('amsc_8700', 5425930, 'AMSC', 'Amperium Type 8700 cable formulation 2G HTS', '2G'),
    ('amsc_8702', 5425936, 'AMSC', 'Amperium Type 8702 non-magnetic cable formulation 2G HTS', '2G'),
    ('sunam_san', 5182354, 'SuNAM', 'SAN04200 2G HTS', '2G'),
    ('sunam_han', 3759312, 'SuNAM', 'HAN04200 2G HTS', '2G'),
    ('sti_conductus', 3759330, 'STI', 'Conductus 2G HTS', '2G'),
    ('sumitomo_dibscco', 1112565, 'Sumitomo', 'Type H DI-BSCCO', '1G'),
    ('innost_1g', 10025303, 'InnoST', '1G HTS', '1G'),
    ('nexans_bi2212', 3759240, 'Nexans', 'Bi-2212 tape', '1G'),
    ('ceraco_film', 23904504, 'Ceraco', 'M-Type YBCO film on sapphire', 'film'),
)

# ----------------------------------------------------------------------------------------------------------------------
# FIGURES FROM THE PAPERS AND THE SLIDES (each read in round 50; how is in runs/round50_logs/lookup_tapes.md and the
# reading scripts are kept in runs/round50_logs/figure_reading/)
# ----------------------------------------------------------------------------------------------------------------------
# Senatore, Bonura and Bagni 2024, Figure 3(d): Theva SE-003 (GdBCO 3 um with Gd2O3 and BHO particles, 40 um Hastelloy,
# 2 x 10 um copper, 340 A/cm at 77 K in self field, received Q4/2021), 20 K, A/cm, full width tape, 1 uV/cm.
# Read from the figure's image by fitting each triangle marker (pixels; one pixel is 0.5 % in current).  The 5 T value is
# from Figure 9(b), 1,632 A/mm2 without the copper, times the 0.0500 mm that the two figures share at 6, 7 and 8 T.
SE003_20K_ACROSS = {5.0: 815.0, 6.0: 743.0, 7.0: 682.2, 8.0: 635.8, 9.0: 597.5, 10.0: 556.9, 11.0: 523.4, 12.0: 491.8, 13.0: 463.0, 14.0: 436.9, 15.0: 410.6, 16.0: 392.0,
                    17.0: 370.2, 18.0: 351.7, 19.0: 349.5}        # the field across the tape, measured
SE003_20K_LOWEST = {9.0: 437.9, 10.0: 427.2, 12.0: 398.0, 14.0: 361.9, 16.0: 333.6, 18.0: 304.0}   # the field along c, from the paper's fit of its angles; its text has 300 at 18 T
SE003_4K_ACROSS = {6.0: 1579.0, 7.0: 1489.1, 8.0: 1401.8, 9.0: 1333.4, 10.0: 1271.9, 11.0: 1218.1, 12.0: 1164.6, 13.0: 1123.3, 14.0: 1073.1, 15.0: 1043.0, 16.0: 1000.0,
                   17.0: 971.7, 18.0: 940.9, 19.0: 950.0}
SE003_4K_LOWEST = {9.0: 1181.1, 10.0: 1134.6, 12.0: 1082.3, 14.0: 1020.3, 16.0: 949.8, 18.0: 894.5}    # the text has 880 at 18 T
SE003_TEXT = dict(lowest_18T_20K=300.0, lowest_18T_4K=880.0, ratio_20K={10.0: 3.2, 14.0: 3.6, 18.0: 4.2}, sharpness_12T_20K=1.74, sharpness_12T_4K=1.85, c_tilt_deg=30.0)
SE003_FIG5B_12T_20K = dict(highest=1331.0, lowest=398.0)          # the fitted curve at 12 T, read from Figure 5(b) (pixels; one pixel is 5.6 A/cm)
# the same paper, Figure 9(b): SuperOx 337-R (YBCO 2.7 um, Y2O3 particles, 40 um Hastelloy, 2 x 5 um copper, 490 A/cm at
# 77 K, received Q2/2019), 20 K, field across the tape, A/mm2 without the copper (pixels; one pixel is 1 %).  The text has
# 590 A/cm at 19 T, which is 1,247 A/mm2 on 47.3 um.
SUPEROX337_20K_NONCU = {5.0: 3166.0, 6.0: 2903.0, 7.0: 2677.0, 8.0: 2484.0, 9.0: 2313.0, 10.0: 2174.0, 11.0: 2031.0, 12.0: 1900.0, 13.0: 1779.0, 14.0: 1673.0, 15.0: 1575.0,
                        16.0: 1483.0, 17.0: 1396.0, 18.0: 1315.0, 19.0: 1247.0}
# The maker's slide: A. Smara, C. Hintze, W. Prusseit, "REBCO Wire Production at THEVA: State of the Art and Prospects",
# GSI workshop, 18 to 20 October 2023, slide 5, the series "20K-AP": engineering current density, A/mm2, of a tape 70 um
# thick in all, "B || c".  Read from the slide's image (pixels; one pixel is 2 % in current).  Circles to 8 T, triangles
# 5 to 19 T, diamonds at 20, 25 and 30 T.  The slide's text has "800 - 900 A/mm2" at 20 K and 20 T, below its own point.
THEVA_GSI_20K = {0.5: 5355.0, 1.0: 4395.0, 1.5: 3827.0, 2.0: 3399.0, 3.0: 2902.0, 4.0: 2577.0, 5.0: 2335.0, 6.0: 2136.0, 7.0: 1954.0, 8.0: 1806.0, 9.0: 1719.0, 10.0: 1620.0,
                 11.0: 1557.0, 12.0: 1424.0, 13.0: 1356.0, 14.0: 1303.0, 15.0: 1253.0, 16.0: 1204.0, 17.0: 1157.0, 18.0: 1113.0, 19.0: 1070.0, 20.0: 969.0, 25.0: 780.0, 30.0: 627.0}
THEVA_GSI_4K = {10.0: 2960.0, 12.0: 2762.0, 14.0: 2603.0, 16.0: 2429.0, 18.0: 2312.0, 20.0: 2053.0, 25.0: 1806.0, 30.0: 1557.0}     # the slide's text: 3000, 2000, 1550 at 10, 20, 30 T
THEVA_GSI_30K = {0.5: 3827.0, 1.0: 3019.0, 1.5: 2577.0, 2.0: 2335.0, 3.0: 1993.0, 4.0: 1736.0, 5.0: 1572.0, 6.0: 1424.0, 7.0: 1290.0, 8.0: 1192.0}
THEVA_GSI_45K = {0.5: 2136.0, 1.0: 1652.0, 1.5: 1424.0, 2.0: 1265.0, 3.0: 1049.0, 4.0: 913.0, 5.0: 795.0, 6.0: 706.0, 7.0: 627.0, 8.0: 557.0}
THEVA_SLIDE_UM = 70.0                                            # um, the tape of the slide: 50 um of substrate and 10 um of copper around it
# the same slide's inset, from the page's vector paths: critical current against angle at 20 K and 8 T, A/cm
THEVA_GSI_INSET_8T = dict(ap_at_0=1107.0, ap_lowest=957.0, ap_lowest_angle=47.0, ap_highest=1959.0, ap_highest_angle=122.0, standard_at_0=529.0, standard_lowest=488.0,
                          standard_highest=2184.0, standard_highest_angle=116.0)
# The maker's earlier slide (W. Prusseit, C. Hintze, A. Smara, CERN HiTAT workshop, 9 March 2023, slide 7), the series
# "ReBCO-20K", read the same way (one pixel is 1.3 %): the same points as the October slide, within the reading.
THEVA_CERN_20K = {9.0: 1711.0, 10.0: 1610.0, 11.0: 1547.0, 12.0: 1456.0, 13.0: 1376.0, 14.0: 1317.0, 15.0: 1255.0, 16.0: 1221.0, 17.0: 1175.0, 18.0: 1118.0, 19.0: 1070.0,
                  20.0: 984.0, 25.0: 784.0, 30.0: 636.0}
# Babouche, Zurmuehle, Okada, Tsuchiya, Awaji and Senatore 2026: Table 1 (the tapes), and the parameters of its model
# (its equations 1 and 2; Table 3 at 20 K and 7.5 T and at 5 K and 14 T; Table 2 at 20 K and 19 T and at 55 K and 10 T).
# Each component: (amplitude over the tape's current at 77 K in self field, sharpness, center in the PAPER's angle, where
# 0 is the field along the tape's face and 90 across it).  L: Lorentzian, G: Gaussian.
BABOUCHE = {
    'sst': dict(name='Shanghai Superconductor Technology YP-506 (EuBCO, BHO columns, received Q2/2023)', Ic77=171.0, Ic_19T_20K=136.0, width_mm=4.0, par={
        (20.0, 7.5): (('L', 1.40, 0.08, 0.0), ('L', 6.13, 0.84, 0.0), ('G', 0.11, 0.25, 90.0)),
        (20.0, 19.0): (('L', 0.826, 0.043, 0.0), ('L', 3.325, 0.750, 0.0), ('G', 0.055, 0.250, 93.0)),
        (5.0, 14.0): (('L', 3.50, 0.13, 0.0), ('L', 6.78, 0.84, 0.0), ('G', 0.21, 0.29, 90.0)),
        (55.0, 10.0): (('L', 0.182, 0.017, 0.0), ('L', 0.894, 0.844, 0.0), ('G', 0.005, 0.100, 92.0), ('G', 0.055, 2.500, 90.0), ('G', 0.072, 1.493, 90.0))}),
    'superpower': dict(name='SuperPower M3-1477-8 0508, the HM grade (YBCO, BZO columns, received Q1/2023)', Ic77=59.0, Ic_19T_20K=268.0, width_mm=4.0, par={
        (20.0, 7.5): (('L', 6.90, 0.18, 0.0), ('L', 37.19, 0.79, 0.0), ('G', 1.61, 0.18, 90.0)),
        (20.0, 19.0): (('L', 2.778, 0.068, -1.0), ('L', 16.537, 0.420, -1.0), ('G', 1.889, 0.250, 90.0)),
        (5.0, 14.0): (('L', 17.02, 0.34, 0.0), ('L', 37.75, 0.73, 0.0), ('G', 1.74, 0.21, 90.0)),
        (55.0, 10.0): (('L', 0.094, 0.090, 0.0), ('L', 2.278, 0.930, 0.0), ('G', 0.500, 0.400, 90.0), ('G', 0.289, 0.140, 90.0))}),
    'ffj': dict(name='Faraday Factory Japan/SuperOx #3155 (YBCO, Y2O3 particles, received Q2/2023)', Ic77=169.0, Ic_19T_20K=120.0, width_mm=4.0, par={
        (20.0, 7.5): (('L', 2.93, 0.14, 0.0), ('L', 4.61, 0.79, 0.0), ('G', 0.44, 0.39, 90.0))}),
}
BABOUCHE_ALIAS = {'superpower_hm': 'superpower', 'shanghai_hflt': 'sst', 'faraday_ybco': 'ffj', 'babouche_superpower': 'superpower', 'babouche_sst': 'sst', 'babouche_ffj': 'ffj'}
T_HIGH_FIELD = 20.0          # K: the temperature of the published measurements beyond the database's field
T_HIGH_BAND = 2.5            # K: they are used within this much of it [ASSUMED: the fall with field changes little over 2.5 K]


# ----------------------------------------------------------------------------------------------------------------------
# The index of the tapes (small; read at import)
# ----------------------------------------------------------------------------------------------------------------------
def _where(name):
    for d in (DATA, CACHE):
        p = os.path.join(d, name)
        if os.path.exists(p):
            return p
    return os.path.join(DATA, name)


def _read_index():
    p = _where('index.json')
    if not os.path.exists(p):
        return {}
    with open(p, encoding='utf-8') as f:
        return json.load(f)


TAPES = _read_index()
_GRIDS = {}


class _Grid:
    """One sample's measurements: for each measured temperature and field, the critical current against the angle."""

    def __init__(self, T, B, A, I):
        self.nodes = {}
        order = np.lexsort((A, B, T))
        T, B, A, I = T[order], B[order], A[order], I[order]
        cut = np.flatnonzero((np.diff(T) != 0) | (np.diff(B) != 0)) + 1
        for a, b in zip(np.concatenate([[0], cut]), np.concatenate([cut, [len(T)]])):
            ang = A[a:b].astype(float); cur = I[a:b].astype(float)
            full = len(ang) >= 20 and (ang.max() - ang.min()) >= 170.0
            m = (ang >= -1e-9) & (ang <= 180.0 + 1e-9)
            self.nodes[(float(T[a]), float(B[a]))] = (ang, cur, ang[m], cur[m], full)
        self.Ts = sorted(set(k[0] for k in self.nodes))
        self.Bs = {t: sorted(k[1] for k in self.nodes if k[0] == t) for t in self.Ts}

    def node(self, t, b, angle):
        ang, cur, pa, pc, full = self.nodes[(t, b)]
        if angle is None:
            return float(cur.min()) if full else NAN
        a = float(angle) % 180.0
        if len(pa) < 2 or a < pa[0] - 1e-9 or a > pa[-1] + 1e-9:
            return NAN
        return float(np.interp(a, pa, pc))

    def at_T(self, t, B, angle):
        bs = self.Bs[t]
        if B < bs[0] - 1e-12 or B > bs[-1] * (1 + 1e-9) + 1e-12:
            return NAN
        j = int(np.searchsorted(bs, B))
        if j < len(bs) and abs(bs[j] - B) <= 1e-9 * max(1.0, B):
            return self.node(t, bs[j], angle)
        if j == 0 or j >= len(bs):
            return self.node(t, bs[min(j, len(bs) - 1)], angle) if abs(bs[min(j, len(bs) - 1)] - B) < 1e-9 else NAN
        b1, b2 = bs[j - 1], bs[j]
        v1, v2 = self.node(t, b1, angle), self.node(t, b2, angle)
        if not (v1 == v1 and v2 == v2):
            return NAN
        if b1 <= 0.0 or v1 <= 0.0 or v2 <= 0.0:
            return v1 + (v2 - v1) * (B - b1) / (b2 - b1)
        w = math.log(B / b1) / math.log(b2 / b1)
        return math.exp((1 - w) * math.log(v1) + w * math.log(v2))

    def at(self, T, B, angle):
        ts = self.Ts
        if T < ts[0] - 1e-9 or T > ts[-1] + 1e-9:
            return NAN
        j = int(np.searchsorted(ts, T))
        if j < len(ts) and abs(ts[j] - T) < 1e-6:
            return self.at_T(ts[j], B, angle)
        if j == 0 or j >= len(ts):
            return NAN
        t1, t2 = ts[j - 1], ts[j]
        if t2 - t1 > 10.0 + 1e-9:                # no measurement within 10 K on one side: not carried across the gap
            return NAN
        v1, v2 = self.at_T(t1, B, angle), self.at_T(t2, B, angle)
        if not (v1 == v1 and v2 == v2):
            return NAN
        w = (T - t1) / (t2 - t1)
        if v1 <= 0.0 or v2 <= 0.0:
            return v1 + (v2 - v1) * w
        return math.exp((1 - w) * math.log(v1) + w * math.log(v2))

    def b_top(self, T, angle):
        """The largest field at which this sample has a value at the temperature T (and angle)."""
        ts = self.Ts
        if T < ts[0] - 1e-9 or T > ts[-1] + 1e-9:
            return NAN
        cand = sorted(set(b for t in ts if abs(t - T) <= 10.0 for b in self.Bs[t]), reverse=True)
        for b in cand:
            v = self.at(T, b, angle)
            if v == v:
                return b
        return NAN


def _grid(tape):
    if tape not in _GRIDS:
        if tape not in TAPES:
            raise KeyError('no tape %r; tapes: %s' % (tape, ' '.join(TAPES)))
        z = np.load(_where(tape + '.npz'))
        _GRIDS[tape] = _Grid(np.round(z['T'].astype(float), 3), np.round(z['B'].astype(float), 5), np.round(z['A'].astype(float), 2), z['I'].astype(float))
    return _GRIDS[tape]


# ----------------------------------------------------------------------------------------------------------------------
# The published curves beyond the database
# ----------------------------------------------------------------------------------------------------------------------
def _loglog(tab, B):
    """A table {field: value} read between its points on a log-log plot; nan outside it."""
    bs = sorted(tab)
    if B < bs[0] * (1 - 1e-9) or B > bs[-1] * (1 + 1e-9):
        return NAN
    return float(math.exp(np.interp(math.log(B), np.log(bs), np.log([tab[b] for b in bs]))))


_SMOOTH = {}


def theva_slide_20k(B):
    """The maker's 20 K curve of October 2023 (A/mm2 of a tape 70 um thick, field along c as the slide says), smoothed:
    a parabola in log-log through the points read at 5 to 19 T (the triangles), and from 19 T on the points read at 20,
    25 and 30 T (the diamonds) joined to it.  nan below 5 T and above 30 T.  The points themselves are THEVA_GSI_20K."""
    if 'gsi' not in _SMOOTH:
        bs = np.array([b for b in sorted(THEVA_GSI_20K) if 5.0 <= b <= 19.0])
        c = np.polyfit(np.log(bs), np.log([THEVA_GSI_20K[b] for b in bs]), 2)
        tab = {float(b): float(math.exp(np.polyval(c, math.log(b)))) for b in np.arange(5.0, 19.01, 0.5)}
        for b in (20.0, 25.0, 30.0):
            tab[b] = THEVA_GSI_20K[b]
        _SMOOTH['gsi'] = tab
    return _loglog(_SMOOTH['gsi'], B)


def se003(T, B, which='across'):
    """The independent measurement itself: Theva SE-003 (a tape received at the end of 2021) at 4.2 K or 20 K, A/cm,
    Senatore and others 2024, Figure 3(d).  which='across': the field across the tape, measured on the full width.
    which='lowest': the field along the crystal's c axis, the lowest over the angles, from the paper's fit of four to
    seven measured angles (9 to 18 T).  Read from the figure; nan outside the plotted fields."""
    tab = {(20.0, 'across'): SE003_20K_ACROSS, (20.0, 'lowest'): SE003_20K_LOWEST, (4.2, 'across'): SE003_4K_ACROSS, (4.2, 'lowest'): SE003_4K_LOWEST}.get((float(T), which))
    return NAN if tab is None else _loglog(tab, B)


def _mem(par, theta):
    """The paper's equations 1 and 2 for one set of components, at the paper's angle theta (degrees): the current over
    the tape's current at 77 K in self field."""
    tot = 0.0
    for kind, amp, sharp, center in par:
        d = math.radians(theta - center)
        c2, s2 = math.cos(d) ** 2, math.sin(d) ** 2
        if kind == 'L':
            tot += amp / (math.pi * sharp) / (c2 + s2 / sharp ** 2)
        else:
            if c2 < 1e-12:
                continue
            tot += amp / (math.sqrt(2 * math.pi) * sharp) / c2 * math.exp(-(s2 / c2) / (2 * sharp ** 2))
    return tot


def babouche(tape, T, B, angle, absolute=True):
    """The scaling model of Babouche and others 2026 for one of its three tapes: A for each centimeter of width (or, with
    absolute=False, the current over the tape's current at 77 K in self field, which is what the model is fitted to).
    tape: 'superpower' (also 'superpower_hm'), 'sst', 'ffj'.  angle: in the DATABASE's convention, 0 = field across the
    tape (the paper's 90).

    What it is.  The paper's equations 1 and 2: two Lorentzian components centered on the field along the tape and one
    Gaussian centered on the field across it, each with an amplitude and a sharpness.  The paper tabulates the
    parameters at 20 K for 7.5 T (Table 3) and 19 T (Table 2, not for the Faraday Factory tape), at 5 K for 14 T and at
    55 K for 10 T.  Between 7.5 T and 19 T at 20 K each parameter is taken on a straight line in the field, which is how
    the paper joins its own points; the paper's points at 10, 12 and 16 T (its Figures 8 and 9) were not read.
    Returns nan anywhere else: other temperatures, fields outside 7.5 to 19 T, and the Faraday Factory tape away from
    7.5 T.  Not a measurement of the database's sample: the paper's tapes are other pieces (the SuperPower one is from
    the same batch number, M3-1477-8)."""
    key = BABOUCHE_ALIAS.get(tape, tape)
    if key not in BABOUCHE:
        raise KeyError('the paper has no tape %r' % tape)
    rec = BABOUCHE[key]
    par = None
    for (t, b), p in rec['par'].items():
        if abs(t - T) < 1e-6 and abs(b - B) < 1e-6:
            par = p
    if par is None and abs(T - 20.0) < 1e-6 and (20.0, 7.5) in rec['par'] and (20.0, 19.0) in rec['par'] and 7.5 <= B <= 19.0:
        p1, p2 = rec['par'][(20.0, 7.5)], rec['par'][(20.0, 19.0)]
        w = (B - 7.5) / 11.5
        par = tuple((a[0], a[1] + w * (b[1] - a[1]), a[2] + w * (b[2] - a[2]), a[3] + w * (b[3] - a[3])) for a, b in zip(p1, p2))
    if par is None or angle is None:
        return NAN
    v = _mem(par, 90.0 - float(angle))
    return v * rec['Ic77'] / (rec['width_mm'] / 10.0) if absolute else v


def _fall(tape, source, B):
    """The published 20 K curve that carries this tape beyond its measured field (any units: only ratios are used)."""
    if source == 'design':
        if tape == 'theva_ap':
            return theva_slide_20k(B)
        if tape in ('faraday_ybco', 'superox_ybco'):
            return _loglog(SUPEROX337_20K_NONCU, B)
    if source == 'lower':
        if tape == 'theva_ap':
            return _loglog(SE003_20K_ACROSS, B)
        if tape == 'faraday_ybco':
            # Babouche's Faraday Factory tape #3155: its model at 7.5 T and its measured 120 A at 19 T, joined by a power law
            v75 = babouche('ffj', 20.0, 7.5, 0.0)
            v19 = BABOUCHE['ffj']['Ic_19T_20K'] / 0.4
            return v75 * (B / 7.5) ** (math.log(v19 / v75) / math.log(19.0 / 7.5)) if 7.5 <= B <= 19.0 else NAN
    return NAN


FALL_NOTE = {
    ('theva_ap', 'design'): 'the maker\'s plotted 20 K curve of October 2023 (GSI slide 5), read from the figure',
    ('theva_ap', 'lower'): 'the fall measured on Theva SE-003 with the field across the tape (Senatore and others 2024, Figure 3(d)), read from the figure',
    ('superpower_hm', 'design'): 'the model of Babouche and others 2026 for a SuperPower HM tape of the same batch number',
    ('superpower_hm', 'lower'): 'the model of Babouche and others 2026 for a SuperPower HM tape of the same batch number',
    ('faraday_ybco', 'design'): 'the fall measured on SuperOx 337-R with the field across the tape (Senatore and others 2024, Figure 9(b)), read from the figure',
    ('faraday_ybco', 'lower'): 'the fall of the Faraday Factory tape #3155 of Babouche and others 2026 (its model at 7.5 T, its measured 19 T)',
    ('superox_ybco', 'design'): 'the fall measured on SuperOx 337-R with the field across the tape (Senatore and others 2024, Figure 9(b)), read from the figure',
}
_PROFILE = {}


def _beyond(tape, T, B, angle, source):
    g = _grid(tape)
    if source == 'slope':
        # the tools' old rule [ASSUMED]: beyond the last measured field, the slope between the last two on a log-log plot
        bt = g.b_top(T, angle)
        if not (bt == bt) or B <= bt:
            return NAN
        lower = sorted(set(b for t in g.Ts if abs(t - T) <= 10.0 for b in g.Bs[t] if 0.0 < b < bt), reverse=True)
        for b1 in lower:
            v1, v2 = g.at(T, b1, angle), g.at(T, bt, angle)
            if v1 == v1 and v2 == v2 and v1 > 0 and v2 > 0:
                return v2 * (B / bt) ** (math.log(v2 / v1) / math.log(bt / b1))
        return NAN
    if (tape, source) not in FALL_NOTE or abs(T - T_HIGH_FIELD) > T_HIGH_BAND + 1e-9:
        return NAN
    bt = g.b_top(T, angle)
    if not (bt == bt) or B <= bt:
        return NAN
    if tape == 'superpower_hm':
        if not (7.5 <= bt <= 19.0 and B <= 19.0):
            return NAN
        if angle is not None:
            base = g.at(T, bt, angle)
            return base * babouche('superpower', 20.0, B, angle, False) / babouche('superpower', 20.0, bt, angle, False)
        key = (tape, round(T, 4), bt)
        if key not in _PROFILE:
            _PROFILE[key] = [(a, g.at(T, bt, float(a))) for a in range(0, 180, 2)]
        vals = [v * babouche('superpower', 20.0, B, a, False) / babouche('superpower', 20.0, bt, a, False) for a, v in _PROFILE[key] if v == v]
        return min(vals) if vals else NAN
    f1, f2 = _fall(tape, source, bt), _fall(tape, source, B)
    base = g.at(T, bt, angle)
    return base * f2 / f1 if (f1 == f1 and f2 == f2 and base == base) else NAN


# ----------------------------------------------------------------------------------------------------------------------
# THE INTERFACE
# ----------------------------------------------------------------------------------------------------------------------
def ic_cm(tape, T, B, angle=None, source='measured'):
    """The critical current of a tape, in amperes for each centimeter of its width, at the temperature T (K) and the
    field B (T).  The criterion is 1 uV/cm in every source.

    angle: the field's direction in degrees, in the database's own convention: 0 is the field across the tape (along
    the normal of its wide face), 90 is the field along its face (and across the current).  angle=None gives the lowest
    value over all the measured angles, which is the safe figure for a winding.

    source='measured'   The database's measurement of that one sample and nothing else: read between the measured
                        temperatures (on a line in log current against temperature), fields (log-log) and angles
                        (straight lines), and nan outside what was measured.  Nothing is carried on.
    source='lower'      As 'measured' inside the data.  Beyond the sample's largest measured field, near 20 K only:
                        the sample's own values at that field, at each angle, times the fall with field that an
                        INDEPENDENT LABORATORY measured on ANOTHER sample.  Theva AP: Theva SE-003, a tape of 2021
                        that carries half as much as this sample, field across the tape, 5 to 19 T (Senatore and
                        others 2024); the same fall is taken at every angle [ASSUMED; the paper's lowest value over
                        the angles falls more slowly than this].  SuperPower HM: the model of Babouche and others 2026
                        for a tape of the same batch number, angle by angle, to 19 T.  Faraday Factory: the fall of
                        the Faraday Factory tape #3155 of the same paper, to 19 T.
    source='design'     As 'measured' inside the data.  Beyond it, near 20 K only, the best published figure.  Theva
                        AP: the maker's plotted 20 K curve of October 2023, to 30 T (Paul's ruling of 16 December
                        2026); the curve is for the field along c, and the fall with angle is taken as it was measured
                        at the sample's largest field [ASSUMED].  SuperPower HM: the Babouche model, as for 'lower'.
                        Faraday Factory and SuperOx: the fall measured on SuperOx 337-R (Senatore and others 2024).
    source='slope'      As 'measured' inside the data.  Beyond it, at any temperature, the slope between the sample's
                        last two measured fields on a log-log plot [ASSUMED; no measurement].  The rule of the earlier
                        rounds' tools, kept for windings at temperatures where nobody has published a high-field curve.

    So for every source: what is inside the sample's own data is measured on the sample.  What is beyond is the
    sample's last measured value SCALED with a fall measured on another sample (or read from the maker's curve), and
    is nan where no such curve exists (other temperatures than 17.5 to 22.5 K, fields beyond the curve's end)."""
    v = _grid(tape).at(float(T), float(B), angle)
    if v == v or source == 'measured':
        return v
    if source not in ('lower', 'design', 'slope'):
        raise ValueError('source is measured, lower, design or slope')
    return _beyond(tape, float(T), float(B), angle, source)


def inside(tape, T, B):
    """True if the temperature and the field are inside what was measured on that sample over a full turn of angles."""
    v = _grid(tape).at(float(T), float(B), None)
    return bool(v == v)


def extremes(tape, T, B):
    """At a measured temperature and field of the sample (a node of its data, not between nodes): the lowest and the
    highest current over the measured angles and the angles they are at, the value with the field across the tape (0)
    and along it (90).  A dict, or None if that temperature and field were not measured over a full turn."""
    g = _grid(tape)
    for (t, b), (ang, cur, pa, pc, full) in g.nodes.items():
        if abs(t - T) < 1e-6 and abs(b - B) < 1e-9 and full:
            return dict(lowest=float(cur.min()), lowest_angle=float(ang[int(cur.argmin())]), highest=float(cur.max()), highest_angle=float(ang[int(cur.argmax())]),
                        across=g.node(t, b, 0.0), along=g.node(t, b, 90.0), angles=int(len(ang)))
    return None


def mark(tape, T, B, angle=None, source='measured'):
    """In words, what a figure from ic_cm() rests on at that point."""
    v0 = _grid(tape).at(float(T), float(B), angle)
    if v0 == v0:
        return 'measured on the sample'
    v = ic_cm(tape, T, B, angle, source) if source != 'measured' else NAN
    if not (v == v):
        return 'outside the data'
    if source == 'slope':
        return 'beyond the data: the slope of the sample\'s last two measured fields [ASSUMED]'
    return 'beyond the data: the sample\'s value at %g T times %s' % (_grid(tape).b_top(float(T), angle), FALL_NOTE[(tape, source)])


class Tape12:
    """A tape as the sizing tools take it: a callable, field in tesla -> amperes for 12 mm of width (round 42's
    design() and fin_design() call it with the largest field in the winding).  While a sizing iterates it may ask for
    a field beyond every source; so that the iteration can go on, the value there is carried on with the slope of the
    source's last two points, and status(B) says so.  Check status() at the field the sizing ends on."""

    def __init__(self, tape, T, angle=None, source='design', label=None):
        self.tape, self.T, self.angle, self.source = tape, float(T), angle, source
        self.label = label or '%s at %g K (%s%s)' % (tape, T, source, '' if angle is None else ', field at %g degrees' % angle)
        self._edge = None

    def _f(self, b):
        return ic_cm(self.tape, self.T, b, self.angle, self.source)

    def _top(self):
        """The largest field the source reaches, the value there, and the slope over the last quarter of the range."""
        if self._edge is None:
            last, b = None, 0.0
            while b <= 45.0:
                v = self._f(b)
                if v == v:
                    last = b
                elif last is not None:
                    break
                b += 0.25
            if last is None:
                raise ValueError('%s has no data at %g K' % (self.tape, self.T))
            lo, hi = last, last + 0.25
            for _ in range(16):
                mid = 0.5 * (lo + hi)
                if self._f(mid) == self._f(mid):
                    lo = mid
                else:
                    hi = mid
            bt = lo
            v2, v1 = self._f(bt), self._f(0.75 * bt)
            self._edge = (bt, v2, math.log(v1 / v2) / math.log(1 / 0.75))
        return self._edge

    def top(self):
        """The largest field this tape's source reaches at this temperature (T)."""
        return self._top()[0]

    def __call__(self, B):
        B = max(float(B), 0.0)
        v = ic_cm(self.tape, self.T, B, self.angle, self.source)
        if not (v == v):
            bt, vt, n = self._top()
            if B <= bt:
                return NAN
            v = vt * (B / bt) ** (-n)
        return 1.2 * v

    def status(self, B):
        v = ic_cm(self.tape, self.T, float(B), self.angle, self.source)
        if not (v == v):
            return 'BEYOND EVERY SOURCE: carried on with the last slope [ASSUMED]'
        return mark(self.tape, self.T, B, self.angle, self.source)

    def name(self):
        return self.label


def tape12(tape, T, angle=None, source='design'):
    """A callable, field in tesla -> amperes for 12 mm of width, the form r42.design takes.  See Tape12 and ic_cm."""
    return Tape12(tape, T, angle, source)


def best(T, B, angle=None, source='measured', kinds=('2G',)):
    """Every tape the module holds that has a value at that point, best first: a list of (tape key, A/cm).  kinds: which
    kinds of conductor to rank ('2G' coated conductors by default; '1G' and 'film' are held as well, and a width of a
    1G wire or of a film is not a width of tape)."""
    out = []
    for key, rec in TAPES.items():
        if kinds is not None and rec.get('kind') not in kinds:
            continue
        v = ic_cm(key, T, B, angle, source)
        if v == v:
            out.append((key, v))
    out.sort(key=lambda q: -q[1])
    return out


# ----------------------------------------------------------------------------------------------------------------------
# BUILD: read the datasets as downloaded and write the cache (not run on import)
# ----------------------------------------------------------------------------------------------------------------------
STD_T = np.arange(10.0, 120.01, 2.5)
STD_B = np.array([0, 0.01, 0.015, 0.02, 0.03, 0.05, 0.07, 0.1, 0.15, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 4, 5, 6, 7, 8], float)
NOTES = {
    'theva_ap': 'The c axis is tilted about 30 degrees from the tape\'s normal: the highest current is near 120 degrees, the lowest near 30, and 0 degrees is not the lowest.',
    'theva_proline_2019': 'The c axis is tilted about 30 degrees from the tape\'s normal. Measured on the full 4 mm width. Fields to 7 T.',
    'eastsuper_mf': 'The dataset\'s Interpolations.txt lists angle sweeps that its authors made by interpolation (all of 25 K and 82.5 K, and ten of the fields from 20 to 55 K); those are left out here.',
    'samri': 'A 2 mm wide insert in a laminate 5 mm wide: the current is for each centimeter of the insert.',
    'amsc_8700': 'A 4 mm wide insert in a laminate 4.4 mm wide: the current is for each centimeter of the insert.',
    'amsc_8702': 'A 4 mm wide insert in a laminate 4.4 mm wide: the current is for each centimeter of the insert.',
    'sunam_han': 'An early dataset with no setpoint columns: temperatures and fields are rounded to the set values here; the points its Corrections.txt calls bad are left out.',
    'sti_conductus': 'An early dataset with no setpoint columns: temperatures and fields are rounded to the set values here.',
    'nexans_bi2212': 'Not a coated conductor. An early dataset with no setpoint columns: rounded here; the point its Corrections.txt calls bad is left out.',
    'sumitomo_dibscco': 'Not a coated conductor: a wire of BSCCO filaments in silver, about 0.23 mm thick by the maker; a centimeter of its width is not a centimeter of tape.',
    'innost_1g': 'Not a coated conductor: a wire of BSCCO filaments in silver.',
    'ceraco_film': 'Not a wire: a 330 nm film on a sapphire wafer.',
}


def _read_xlsx(path):
    import openpyxl
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb.worksheets[0]
    it = ws.iter_rows(values_only=True)
    head = [str(h) if h is not None else '' for h in next(it)]
    n = len(head)
    rows = [[NAN if (v is None or isinstance(v, str)) else float(v) for v in (list(r) + [None] * n)[:n]] for r in it]
    return head, np.array(rows, float)


def _col(head, arr, name):
    for i, h in enumerate(head):
        if h.lower().startswith(name):
            return arr[:, i]
    return None


def _snap(x, grid, tol_abs, tol_rel):
    j = np.abs(grid[None, :] - x[:, None]).argmin(axis=1)
    g = grid[j]
    ok = np.abs(g - x) <= np.maximum(tol_abs, tol_rel * np.abs(g))
    return g, ok


def _bad_rows(path):
    """The rows a dataset's Corrections.txt lists under 'Bad data points': (temperature, field, angle, current)."""
    out = []
    if not os.path.exists(path):
        return out
    bad = False
    for line in open(path, encoding='utf-8', errors='replace').read().splitlines():
        low = line.lower()
        if low.startswith('bad data points'):
            bad = True; continue
        if low.startswith('miscellaneous'):
            bad = False; continue
        p = line.split()
        if bad and len(p) >= 4:
            try:
                out.append(tuple(float(q) for q in p[:4]))
            except ValueError:
                pass
    return out


def _interpolated(path):
    """The (temperature, field) sweeps that a dataset's Interpolations.txt lists as made by interpolation."""
    out = set()
    if not os.path.exists(path):
        return out
    import re
    for line in open(path, encoding='utf-8', errors='replace').read().splitlines():
        m = re.match(r'\s*([0-9.]+)K\s+([0-9.]+)T\s+angle dependence', line)
        if m:
            out.add((float(m.group(1)), float(m.group(2))))
    return out


def _describe(path):
    """Sample, designations, dates and bridge from a dataset's Description.txt."""
    import re
    txt = open(path, encoding='utf-8', errors='replace').read()
    d = dict(sample='', made='', measured='', bridge_mm=None, width_mm=None, description='')
    m = re.search(r'Sample description:\s*(.+)', txt)
    if m:
        d['description'] = m.group(1).strip().replace(chr(0xFFFD), chr(32)).strip()
        w = re.search(r'([0-9.]+)\s*mm width', d['description'])
        d['width_mm'] = float(w.group(1)) if w else None
        b = re.search(r'([0-9.]+)\s*mm x 5 mm bridge', d['description'])
        d['bridge_mm'] = float(b.group(1)) if b else None
    m = re.search(r'Internal sample designation:\s*([A-Za-z0-9]+)', txt)
    m2 = re.search(r'Manufacturer sample designation:\s*(.+)', txt)
    if m:
        d['sample'] = m.group(1).strip()
        if m2:
            d['sample'] += ' (the maker\'s designation: %s)' % m2.group(1).strip().rstrip('.').replace(chr(0xFFFD), chr(32)).strip()
    m = re.search(r'Data collection dates?:\s*([^\n]+?)(?:\s+Sample manufacture date:|\n|$)', txt)
    if m:
        d['measured'] = m.group(1).strip().rstrip('.')
    m = re.search(r'Sample manufacture date:\s*(.+)', txt)
    if m:
        d['made'] = m.group(1).strip().rstrip('.')
    return d


def build(log=print):
    """Read every dataset under runs/round50_logs/tapes/<key>/ (Description.txt, All data.xlsx, and Corrections.txt or
    Interpolations.txt where the dataset has one) and write <key>.npz and index.json to the cache and to data/."""
    os.makedirs(CACHE, exist_ok=True); os.makedirs(DATA, exist_ok=True)
    site = os.path.join(RAW, '_site')
    arts = {a['id']: a for a in json.load(open(os.path.join(site, 'all_articles.json'), encoding='utf-8'))}
    index = {}
    for key, fid, maker, product, kind in DATASETS:
        folder = os.path.join(RAW, key)
        head, arr = _read_xlsx(os.path.join(folder, 'All data.xlsx'))
        T, B, A, I, Ic = (_col(head, arr, n) for n in ('temperature', 'field', 'angle', 'ic/w', 'ic (a)'))
        sT, sB, sA = (_col(head, arr, n) for n in ('set temperature', 'set field', 'set angle'))
        n0 = len(I)
        ok = np.isfinite(I) & (I > 0)
        why = []
        if sT is None:
            sT, okT = _snap(np.nan_to_num(T, nan=-99.0), STD_T, 0.3, 0.0)
            sB, okB = _snap(np.nan_to_num(B, nan=-99.0), STD_B, 0.006, 0.03)
            sA = A.copy()
            why.append('%d points not at a set temperature or field' % int((ok & ~(okT & okB)).sum()))
            ok &= okT & okB
        else:
            far = ok & (np.abs(T - sT) > 0.3)
            if far.any():
                why.append('%d points more than 0.3 K from their set temperature' % int(far.sum()))
            ok &= ~(np.abs(T - sT) > 0.3) & np.isfinite(sT) & np.isfinite(sB) & np.isfinite(sA)
        bad = _bad_rows(os.path.join(folder, 'Corrections.txt'))
        nb = 0
        for t, b, a, i in bad:
            hit = ok & (np.abs(T - t) < 0.02) & (np.abs(B - b) < 0.002) & (np.abs(A - a) < 0.6)      # by place; some of the listed currents were changed in the file since
            nb += int(hit.sum()); ok &= ~hit
        if bad:
            why.append('%d of the %d points that Corrections.txt calls bad' % (nb, len(bad)))
        itp = _interpolated(os.path.join(folder, 'Interpolations.txt'))
        if itp:
            hit = np.zeros(len(I), bool)
            for t, b in itp:
                hit |= (np.abs(sT - t) < 1e-6) & (np.abs(sB - b) < 1e-9)
            why.append('%d points of the %d sweeps that Interpolations.txt lists as interpolated' % (int((ok & hit).sum()), len(itp)))
            ok &= ~hit
        t_, b_, a_, i_ = sT[ok], sB[ok], sA[ok], I[ok]
        # one value for each (temperature, field, angle): the mean of repeats
        keys = np.round(t_ * 1000).astype(np.int64) * 10 ** 10 + np.round(b_ * 10000).astype(np.int64) * 10 ** 5 + np.round((a_ + 400) * 10).astype(np.int64)
        u, inv = np.unique(keys, return_inverse=True)
        cnt = np.bincount(inv)
        t2 = np.bincount(inv, t_) / cnt; b2 = np.bincount(inv, b_) / cnt; a2 = np.bincount(inv, a_) / cnt; i2 = np.bincount(inv, i_) / cnt
        if len(u) < len(keys):
            why.append('%d repeats averaged' % (len(keys) - len(u)))
        for d in (CACHE, DATA):
            np.savez_compressed(os.path.join(d, key + '.npz'), T=t2.astype(np.float32), B=b2.astype(np.float32), A=a2.astype(np.float32), I=i2.astype(np.float32))
        g = _Grid(np.round(t2, 3), np.round(b2, 5), np.round(a2, 2), i2)
        full = [k for k, v in g.nodes.items() if v[4]]
        width = float(np.median((10.0 * Ic / I)[np.isfinite(I) & np.isfinite(Ic) & (Ic > 1)])) if Ic is not None else NAN
        desc = _describe(os.path.join(folder, 'Description.txt'))
        art = arts[fid]
        angs = np.unique(a2)
        index[key] = dict(
            maker=maker, product=product, kind=kind, sample=desc['sample'], made=desc['made'] or 'not given in the dataset', measured=desc['measured'],
            citation=art['citation'], doi=art['doi'], license=DB_LICENSE, published=art['published'][:10], figshare_id=fid, database=DB_CITE,
            T_range_K=[float(min(k[0] for k in full)), float(max(k[0] for k in full))], B_range_T=[0.0, float(max(k[1] for k in full))],
            angles=[float(angs.min()), float(angs.max()), int(len(angs))], bridge_mm=round(width, 3), tape_width_mm=desc['width_mm'], description=desc['description'],
            quantity='critical current for each centimeter of width (the column Ic/w of All data.xlsx); the n-value is in the dataset and is not held here',
            points=int(len(i2)), points_in_file=int(n0), left_out='; '.join(why) if why else 'only rows with no current', note=NOTES.get(key, ''))
        log('%-20s %6d of %6d points kept | T %g to %g K | B to %g T | angles %g to %g (%d) | measured width %.3f mm | %s' % (
            key, len(i2), n0, index[key]['T_range_K'][0], index[key]['T_range_K'][1], index[key]['B_range_T'][1], angs.min(), angs.max(), len(angs), width, index[key]['left_out']))
    for d in (CACHE, DATA):
        json.dump(index, open(os.path.join(d, 'index.json'), 'w', encoding='utf-8'), indent=1)
    TAPES.clear(); TAPES.update(index); _GRIDS.clear()
    return index


# ----------------------------------------------------------------------------------------------------------------------
# THE CHECKS AND THE TABLE (run from the command line only)
# ----------------------------------------------------------------------------------------------------------------------
OWNER_FOLDER = os.path.join(os.path.dirname(os.path.dirname(ROOT)), 'Superconductors')      # where the owner's own copies of the datasets lie, if they are there


class _Log:
    def __init__(self, name):
        import time
        os.makedirs(LOGS, exist_ok=True)
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/tapes_measured.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))

    def __call__(self, s=''):
        print(s, flush=True)
        self.f.write(s + '\n'); self.f.flush()

    def close(self):
        self.f.close()


def _sheets(path):
    import openpyxl
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    out = {}
    for ws in wb.worksheets:
        ws.reset_dimensions()                              # these files record a wrong sheet size
        rows = [r for r in ws.iter_rows(values_only=True)]
        out[ws.title] = [[float(v) if isinstance(v, (int, float)) else NAN for v in r] for r in rows[1:]]
    return out


def _csv_rows(path):
    out = []
    for line in open(path, encoding='utf-8', errors='replace').read().splitlines()[1:]:
        p = line.split(',')
        try:
            out.append([float(q) for q in p])
        except ValueError:
            pass
    return out


def _md5(path):
    import hashlib
    return hashlib.md5(open(path, 'rb').read()).hexdigest()


def part_checks():
    log = _Log('partTAPE_checks.txt')
    fails, differs = [], []

    def same(name, mine, brief, tol=0.6, note=''):
        ok = abs(mine - brief) <= tol
        if not ok:
            differs.append(name)
        log('   %-66s brief %9.1f | from the files %9.1f | %s%s' % (name, brief, mine, 'agrees' if ok else 'DIFFERS', (' : ' + note) if (note and not ok) else ''))
        return ok

    def must(name, cond, detail=''):
        if not cond:
            fails.append(name)
        log('   %-66s %s %s' % (name, 'PASS' if cond else 'FAIL', detail))

    log('Part TAPE, the checks.  Every figure below is worked again from the dataset files (through the module\'s cache, which is the column Ic/w of each')
    log('dataset\'s All data.xlsx).  "brief": the figure the brief quotes from the book session.  Angles: 0 degrees is the field across the tape.')
    log()
    # ------------------------------------------------------------------ 0. the database
    log('0. THE DATABASE.  %d datasets are held.  The site\'s own list (its api/datasets, read on 16 December 2026) has 24; each dataset\'s Description.txt and' % len(TAPES))
    log('   All data.xlsx were downloaded as single files from figshare and their MD5 sums compared with the sums figshare gives.')
    must('24 datasets in the module', len(TAPES) == 24, '(%d)' % len(TAPES))
    site = os.path.join(RAW, '_site')
    if os.path.isdir(site):
        n_ok = n_all = 0
        for key, fid, maker, product, kind in DATASETS:
            art = json.load(open(os.path.join(site, 'article_%d.json' % fid), encoding='utf-8'))
            sums = {f['name']: f.get('computed_md5') for f in art['files']}
            for fn in ('Description.txt', 'All data.xlsx'):
                p = os.path.join(RAW, key, fn)
                if os.path.exists(p):
                    n_all += 1; n_ok += int(_md5(p) == sums.get(fn))
        must('downloaded files equal to figshare\'s by MD5', n_ok == n_all and n_all == 48, '(%d of %d)' % (n_ok, n_all))
    else:
        log('   (the downloaded files are not on this machine; the MD5 check was not made)')
    log('   %-20s %-10s %-34s %-22s %-10s %-9s %-12s %s' % ('key', 'published', 'sample', 'made', 'T, K', 'B to, T', 'bridge, mm', 'kind'))
    for key, r in TAPES.items():
        log('   %-20s %-10s %-34s %-22s %4g-%-5g %-9g %-12g %s' % (key, r['published'], r['sample'][:34], r['made'][:22], r['T_range_K'][0], r['T_range_K'][1], r['B_range_T'][1], r['bridge_mm'], r['kind']))
    log()
    # ------------------------------------------------------------------ 1. is the owner's Theva data the database's dataset
    log('1. IS THE THEVA DATA IN THE OWNER\'S FOLDER THE DATABASE\'S DATASET.')
    own = os.path.join(OWNER_FOLDER, 'Theva_data')
    if os.path.isdir(own) and os.path.isdir(site):
        art = json.load(open(os.path.join(site, 'article_25893079.json'), encoding='utf-8'))
        sums = {f['name']: f.get('computed_md5') for f in art['files']}
        n_ok = n_all = 0
        for fn in sorted(os.listdir(own)):
            if fn in sums and (fn.endswith('.xlsx') or fn.endswith('.txt')):
                n_all += 1; n_ok += int(_md5(os.path.join(own, fn)) == sums[fn])
        must('the owner\'s Theva files equal figshare dataset 25893079 by MD5', n_ok == n_all and n_all > 50, '(%d of %d xlsx and txt files; All data.xlsx among them)' % (n_ok, n_all))
        log('   So the owner\'s folder is the database\'s dataset "%s",' % art['title'])
        log('   DOI %s, published %s (version %s): sample %s, %s.' % (art['doi'], art['published_date'][:10], art['version'], TAPES['theva_ap']['sample'], TAPES['theva_ap']['description']))
        log('   Made %s, measured %s.' % (TAPES['theva_ap']['made'], TAPES['theva_ap']['measured']))
    else:
        log('   (the owner\'s folder or the site\'s records are not on this machine; not checked)')
    log()
    # ------------------------------------------------------------------ 2. Theva AP at 20 K
    log('2. THEVA AP AT 20 K (A/cm).')
    for B, v in ((0.0, 4307.0), (5.0, 1540.0), (7.0, 1248.0), (8.0, 1142.0)):
        same('lowest over the angles at %g T' % B, ic_cm('theva_ap', 20, B), v)
    for B, v in ((5.0, 1714.0), (8.0, 1300.0)):
        same('field across the tape (0 degrees) at %g T' % B, ic_cm('theva_ap', 20, B, 0.0), v)
    e = extremes('theva_ap', 20.0, 8.0)
    log('   At 20 K and 8 T the lowest value is at %g degrees and the highest, %.0f A/cm, at %g degrees: the c axis is tilted, as Senatore and others describe for' % (e['lowest_angle'], e['highest'], e['highest_angle']))
    log('   Theva tapes, so the field across the tape (0 degrees) is not the worst direction.  Lowest at each field: ' +
        ', '.join('%g T at %g deg' % (B, extremes('theva_ap', 20.0, B)['lowest_angle']) for B in (1.0, 3.0, 5.0, 8.0)) + '.')
    rawt = os.path.join(RAW, 'theva_ap', 'Minimum Ic field dependences.xlsx')
    if os.path.exists(rawt):
        sh = _sheets(rawt)
        worst = 0.0; n = 0
        for title, rows in sh.items():
            for r in rows:
                if len(r) > 11 and r[3] == r[3]:
                    v = ic_cm('theva_ap', r[10], r[11])
                    if v == v:
                        worst = max(worst, abs(v - r[3]) / max(r[3], 1.0)); n += 1
        must('the module\'s lowest value equals the dataset\'s own Minimum file within 1 %', worst < 1e-2, '(%d points, largest difference %.2f %%)' % (n, 100 * worst))
        sh = _sheets(os.path.join(RAW, 'theva_ap', '0' + chr(176) + ' field dependences.xlsx'))
        worst = 0.0; n = 0
        for title, rows in sh.items():
            for r in rows:
                if len(r) > 11 and r[3] == r[3]:
                    v = ic_cm('theva_ap', r[10], r[11], 0.0)
                    if v == v:
                        worst = max(worst, abs(v - r[3]) / max(r[3], 1.0)); n += 1
        must('the module\'s 0 degree value equals the dataset\'s own 0 degree file within 1 %', worst < 1e-2, '(%d points, largest difference %.2f %%)' % (n, 100 * worst))
        log('   (The dataset measures some points more than once: in a sweep of the field at 0 degrees, in a sweep of the angle, and in a sweep of the temperature.  The')
        log('   module holds the mean of the repeats, and the dataset\'s own files hold one of them.  They differ by a few parts in a thousand.)')
    log()
    # ------------------------------------------------------------------ 3. zero field
    log('3. WITH NO FIELD (A/cm; the 0 degree row of each dataset, which is what the site\'s "0 T temperature dependence" file holds).')
    table = (('faraday_ybco', (585, 1207, 1688, 3423, 6802, 9106)), ('eastsuper_mf', (502, 954, 1275, 2373, 4712, 6498)), ('scst_w12', (540, 1033, 1359, 2428, 4343, 5474)),
             ('superpower_hm', (176, 415, 602, 1364, 3682, 5230)), ('theva_ap', (381, 749, 1013, 1869, 3391, 4313)))
    temps = (77.5, 70.0, 65.0, 50.0, 30.0, 20.0)
    log('   The brief\'s figures are from the site\'s "0 T temperature dependence" file, which is each dataset\'s sweep of the temperature.  The same point is measured')
    log('   again in the sweep of the field and in the sweep of the angle, on another day.  Compared here: the brief\'s figure with the dataset\'s own row of the')
    log('   temperature sweep (the measurement at 0 T and 0 degrees whose current is nearest), and beside it the mean of the repeats, which the module holds.')
    raws = {}
    for key, vals in table:
        pth = os.path.join(RAW, key, 'All data.xlsx')
        if os.path.exists(pth):
            head, arr = _read_xlsx(pth)
            raws[key] = (_col(head, arr, 'set temperature'), _col(head, arr, 'set field'), _col(head, arr, 'set angle'), _col(head, arr, 'ic/w'))
    for key, vals in table:
        for T, v in zip(temps, vals):
            mine = ic_cm(key, T, 0.0, 0.0)
            if key in raws:
                sT, sB, sA, I = raws[key]
                rep_ = I[(np.abs(sT - T) < 1e-6) & (sB == 0) & (sA == 0) & np.isfinite(I)]
                near = float(rep_[np.abs(rep_ - v).argmin()])
                ok = abs(near - v) <= 0.6
                if not ok:
                    differs.append('%s at %g K with no field' % (key, T))
                log('   %-28s brief %7.0f | the dataset\'s row %8.1f | %-7s | %d measurements of the point, %.0f to %.0f; the module holds %.1f (%+.1f %% from the brief)' % (
                    '%s at %g K' % (key, T), v, near, 'agrees' if ok else 'DIFFERS', len(rep_), rep_.min(), rep_.max(), mine, 100 * (mine / v - 1)))
            else:
                same('%s at %g K' % (key, T), mine, float(v), 0.02 * v)
    names = {'faraday_ybco': 'Faraday Factory Japan YBCO 2G HTS', 'eastsuper_mf': 'Eastsuper MF 2G HTS', 'scst_w12': 'Shanghai Creative Superconductor Technologies SCST-W12 2G HTS',
             'superpower_hm': 'SuperPower HM 2G HTS', 'theva_ap': 'THEVA Pro-Line Advanced Pinning 2G HTS'}
    if os.path.isdir(own):
        log('   The files the owner downloaded from the site ("<tape> 0 T Temperature Dependence.csv"), nearest row to each temperature:')
        for key, vals in table:
            p = os.path.join(own, names[key] + ' 0 T Temperature Dependence.csv')
            if not os.path.exists(p):
                continue
            rows = _csv_rows(p)
            got = [min(rows, key=lambda r: abs(r[0] - T))[3] for T in temps]
            log('      %-16s %s   (brief: %s)' % (key, ' '.join('%7.0f' % g for g in got), ' '.join('%d' % v for v in vals)))
    log()
    # ------------------------------------------------------------------ 4. SuperPower HM beside Theva AP
    log('4. THE SUPERPOWER HM TAPE BESIDE THE THEVA AP TAPE (A/cm).')
    must('the SuperPower HM bridge is 0.5 mm wide', abs(TAPES['superpower_hm']['bridge_mm'] - 0.5) < 1e-3,
         '(Description.txt: "%s"; and Ic/w over Ic is 20.000 for each centimeter in every row)' % TAPES['superpower_hm']['description'])
    for B, lo, hi in ((1.0, (4144, 2964), (4933, 3843)), (3.0, (2858, 2001), (4550, 3200)), (5.0, (2060, 1540), (4408, 2916)), (8.0, (1217, 1142), (4293, 2643))):
        es, et = extremes('superpower_hm', 20.0, B), extremes('theva_ap', 20.0, B)
        same('20 K, %g T, lowest, SuperPower HM' % B, es['lowest'], lo[0]); same('20 K, %g T, lowest, Theva AP' % B, et['lowest'], lo[1])
        same('20 K, %g T, highest, SuperPower HM' % B, es['highest'], hi[0]); same('20 K, %g T, highest, Theva AP' % B, et['highest'], hi[1])
    for T, B, a, b in ((30.0, 1.0, 2502, 2061), (30.0, 5.0, 971, 1042), (30.0, 8.0, 579, 762), (70.0, 1.0, 100, 246), (70.0, 5.0, 37, 76), (77.5, 1.0, 32, 88)):
        same('%g K, %g T, lowest, SuperPower HM' % (T, B), ic_cm('superpower_hm', T, B), a); same('%g K, %g T, lowest, Theva AP' % (T, B), ic_cm('theva_ap', T, B), b)
    for B, a, b in ((1.0, 4368, 3056), (5.0, 2332, 1714), (8.0, 1555, 1300)):
        same('20 K, %g T, field across the tape, SuperPower HM' % B, ic_cm('superpower_hm', 20, B, 0.0), a); same('20 K, %g T, field across the tape, Theva AP' % B, ic_cm('theva_ap', 20, B, 0.0), b)
    log('   Field across the tape, SuperPower HM over Theva AP (the brief\'s ratios in brackets):')
    for T, pairs in ((20.0, ((1.0, 1.43), (5.0, 1.36), (8.0, 1.20))), (30.0, ((1.0, 1.31), (8.0, 1.15))), (50.0, ((1.0, 1.0), (5.0, 1.2), (8.0, 1.2))), (70.0, ((1.0, 0.78), (3.0, 1.0), (5.0, 1.10))),
                     (77.5, ((1.0, 0.5), (3.0, 0.5)))):
        log('      %5.1f K: ' % T + '; '.join('%g T %.2f (%.2f)' % (B, ic_cm('superpower_hm', T, B, 0.0) / ic_cm('theva_ap', T, B, 0.0), r) for B, r in pairs))
    log('   Lowest over the angles, SuperPower HM over Theva AP:')
    for T in (20.0, 30.0, 40.0, 50.0, 65.0, 70.0, 77.5):
        log('      %5.1f K: ' % T + '; '.join('%g T %.2f' % (B, ic_cm('superpower_hm', T, B) / ic_cm('theva_ap', T, B)) for B in (0.5, 1.0, 3.0, 5.0, 8.0) if ic_cm('superpower_hm', T, B) == ic_cm('superpower_hm', T, B)))
    log()
    # ------------------------------------------------------------------ 5. the maker's curve against the sample
    log('5. THE MAKER\'S 20 K CURVE AGAINST THE SAMPLE.  The slide gives A/mm2 of a tape %g um thick in all; the sample\'s own thickness is not in its dataset, so' % THEVA_SLIDE_UM)
    log('   %g um is ASSUMED for it here, as the brief does.  A/cm over %.2f is A/mm2.' % (THEVA_SLIDE_UM, THEVA_SLIDE_UM / 100.0))
    k = THEVA_SLIDE_UM / 100.0
    log('   %6s | %12s %12s | %14s %14s | %s' % ('field', 'sample, 0 deg', 'sample, lowest', 'slide, as read', 'slide, smooth', 'slide over sample (0 deg; lowest)'))
    for B in (1.0, 2.0, 3.0, 5.0, 7.0, 8.0):
        a, m = ic_cm('theva_ap', 20, B, 0.0) / k, ic_cm('theva_ap', 20, B) / k
        s_ = THEVA_GSI_20K[B]; sm = theva_slide_20k(B)
        log('   %4g T | %12.0f %12.0f | %14.0f %14s | %.2f ; %.2f' % (B, a, m, s_, ('%.0f' % sm) if sm == sm else '', s_ / a, s_ / m))
    same('5 T, field across the tape, A/mm2 on 70 um', ic_cm('theva_ap', 20, 5.0, 0.0) / k, 2450.0, 5.0)
    same('8 T, field across the tape, A/mm2 on 70 um', ic_cm('theva_ap', 20, 8.0, 0.0) / k, 1860.0, 5.0)
    log('   The brief read the slide\'s curve by eye as about 2,300 and 1,800 at 5 and 8 T; read from the figure it is %.0f and %.0f (one pixel is 2 %%).  So the' % (THEVA_GSI_20K[5.0], THEVA_GSI_20K[8.0]))
    log('   slide\'s curve lies %.0f %% and %.0f %% under the sample with the field across the tape, and %.0f %% and %.0f %% over the sample\'s lowest value.' % (
        100 * (1 - THEVA_GSI_20K[5.0] / (ic_cm('theva_ap', 20, 5.0, 0.0) / k)), 100 * (1 - THEVA_GSI_20K[8.0] / (ic_cm('theva_ap', 20, 8.0, 0.0) / k)),
        100 * (THEVA_GSI_20K[5.0] / (ic_cm('theva_ap', 20, 5.0) / k) - 1), 100 * (THEVA_GSI_20K[8.0] / (ic_cm('theva_ap', 20, 8.0) / k) - 1)))
    log('   The slide labels the curve "B || c", which for a Theva tape is the lowest direction, not the field across the tape.')
    log('   Beyond 8 T, the slide\'s curve as read and smoothed (A/mm2), and its fall from 8 T: ' + '; '.join('%g T %.0f (%.3f)' % (B, theva_slide_20k(B), theva_slide_20k(B) / theva_slide_20k(8.0)) for B in (10.0, 12.0, 14.0, 16.0, 18.0, 19.0, 20.0, 25.0, 30.0)))
    log('   The slide\'s text has "800 - 900 A/mm2" at 20 K and 20 T; its plotted point there reads %.0f.  The earlier slide (CERN, March 2023) plots the same 20 K points' % THEVA_GSI_20K[20.0])
    log('   within the reading: ' + '; '.join('%g T %.0f against %.0f' % (B, THEVA_CERN_20K[B], THEVA_GSI_20K[B]) for B in (10.0, 12.0, 14.0, 16.0, 18.0, 20.0, 25.0, 30.0)) + '.')
    must('the two slides\' 20 K points agree within 4 %', max(abs(THEVA_CERN_20K[B] / THEVA_GSI_20K[B] - 1) for B in THEVA_CERN_20K) < 0.04)
    log('   Checks of the reading on values the slide states for 4.2 K: 10 T %.0f (text 3000), 20 T %.0f (text 2000), 30 T %.0f (text 1550).' % (THEVA_GSI_4K[10.0], THEVA_GSI_4K[20.0], THEVA_GSI_4K[30.0]))
    must('the reading of the slide is within 4 % of its three stated values', max(abs(THEVA_GSI_4K[10.0] / 3000 - 1), abs(THEVA_GSI_4K[20.0] / 2000 - 1), abs(THEVA_GSI_4K[30.0] / 1550 - 1)) < 0.04)
    i8 = THEVA_GSI_INSET_8T
    e8 = extremes('theva_ap', 20.0, 8.0)
    log('   The same slide\'s inset (angles at 20 K and 8 T, read from the page\'s vector paths): tape with artificial pinning %.0f A/cm at 0 degrees, lowest %.0f near' % (i8['ap_at_0'], i8['ap_lowest']))
    log('   %g degrees, highest %.0f near %g; standard tape lowest %.0f, highest %.0f at %g.  The sample: %.0f at 0 degrees, lowest %.0f at %g, highest %.0f at %g.' % (
        i8['ap_lowest_angle'], i8['ap_highest'], i8['ap_highest_angle'], i8['standard_lowest'], i8['standard_highest'], i8['standard_highest_angle'], e8['across'], e8['lowest'],
        e8['lowest_angle'], e8['highest'], e8['highest_angle']))
    log('   So the inset\'s tape is an earlier one: the sample carries %.2f times as much at 0 degrees and %.2f times at its lowest.  The inset\'s "x 2" is %.2f.' % (
        e8['across'] / i8['ap_at_0'], e8['lowest'] / i8['ap_lowest'], i8['ap_lowest'] / i8['standard_lowest']))
    log()
    # ------------------------------------------------------------------ 6. the sample against SE-003
    log('6. THE SAMPLE AGAINST THEVA SE-003 (Senatore and others 2024), 20 K, field across the tape, where both exist (A/cm):')
    for B in (5.0, 7.0, 8.0):
        a, b = ic_cm('theva_ap', 20, B, 0.0), se003(20.0, B)
        log('      %g T: sample %.0f, SE-003 %.0f, ratio %.2f' % (B, a, b, a / b))
    log('   The sample (made November 2023) carries twice what SE-003 (received at the end of 2021) carries.  The FALL from 5 T to 8 T is nearly the same:')
    log('   %.3f for the sample, %.3f for SE-003, %.3f for the maker\'s curve.' % (ic_cm('theva_ap', 20, 8.0, 0.0) / ic_cm('theva_ap', 20, 5.0, 0.0), se003(20.0, 8.0) / se003(20.0, 5.0),
                                                                             THEVA_GSI_20K[8.0] / THEVA_GSI_20K[5.0]))
    log('   Beyond 8 T, the fall from 8 T: SE-003 across the tape ' + ', '.join('%g T %.3f' % (B, se003(20.0, B) / se003(20.0, 8.0)) for B in (10.0, 12.0, 14.0, 16.0, 18.0, 19.0)) + ';')
    log('   the maker\'s curve ' + ', '.join('%g T %.3f' % (B, theva_slide_20k(B) / theva_slide_20k(8.0)) for B in (10.0, 12.0, 14.0, 16.0, 18.0, 19.0)) + '.')
    log('   SE-003\'s lowest value over the angles (the paper\'s fit) over its value across the tape: ' + ', '.join('%g T %.2f' % (B, se003(20.0, B, 'lowest') / se003(20.0, B)) for B in (9.0, 10.0, 12.0, 14.0, 16.0, 18.0))
        + '; the sample at 8 T: %.2f.' % (ic_cm('theva_ap', 20, 8.0) / ic_cm('theva_ap', 20, 8.0, 0.0)))
    log('   Checks of the reading of Figure 3(d) on values the paper\'s text states: lowest at 18 T %.1f at 20 K (text 300) and %.1f at 4.2 K (text 880).' % (SE003_20K_LOWEST[18.0], SE003_4K_LOWEST[18.0]))
    must('the reading of Figure 3(d) is within 2 % of the two stated values', abs(SE003_20K_LOWEST[18.0] / 300.0 - 1) < 0.02 and abs(SE003_4K_LOWEST[18.0] / 880.0 - 1) < 0.02)
    f5 = SE003_FIG5B_12T_20K
    log('   Figure 5(b) at 12 T and 20 K: the fitted curve\'s highest %.0f and lowest %.0f A/cm, ratio %.2f (the text: 3.2 at 10 T, 3.6 at 14 T); Figure 3(d) has the lowest at 12 T' % (f5['highest'], f5['lowest'], f5['highest'] / f5['lowest']))
    log('   as %.0f.  With the paper\'s equation 1 and its sharpness of 1.74 that curve gives, at the angle to the ab-plane: ' % SE003_20K_LOWEST[12.0] + ', '.join(
        '%g deg %.0f' % (th, f5['lowest'] + (f5['highest'] - f5['lowest']) * (1.74 / math.sqrt(1.74 ** 2 * math.sin(math.radians(th)) ** 2 + math.cos(math.radians(th)) ** 2) - 1) / 0.74) for th in (0, 15, 30, 45, 60, 90, 120)) + '.')
    v120 = f5['lowest'] + (f5['highest'] - f5['lowest']) * (1.74 / math.sqrt(1.74 ** 2 * math.sin(math.radians(120)) ** 2 + math.cos(math.radians(120)) ** 2) - 1) / 0.74
    must('equation 1 at 120 degrees (the field across the tape) gives Figure 3(d)\'s 12 T point within 6 %', abs(v120 / SE003_20K_ACROSS[12.0] - 1) < 0.06, '(%.0f against %.0f)' % (v120, SE003_20K_ACROSS[12.0]))
    log()
    # ------------------------------------------------------------------ 7. the repository's own Theva files
    log('7. THE REPOSITORY\'S OWN THEVA FILES IN data/.')
    raw_all = os.path.join(RAW, 'theva_ap', 'All data.xlsx')
    if os.path.exists(raw_all):
        head, arr = _read_xlsx(raw_all)
        for fn in ('THEVA_Pro-Line_Advanced_Pinning_2G_HTS_70K_Field_Dependence.csv', 'THEVA_Pro-Line_Advanced_Pinning_2G_HTS_77.5K_Field_Dependence.csv'):
            rows = _csv_rows(os.path.join(ROOT, 'data', fn))
            hit = 0
            for r in rows:
                m = (np.abs(arr[:, 0] - r[0]) < 1e-6) & (np.abs(arr[:, 1] - r[1]) < 1e-9) & (np.abs(arr[:, 2] - r[2]) < 1e-9) & (np.abs(arr[:, 3] - r[3]) < 1e-6)
                hit += int(m.any())
            must('%s: every row is a row of the database dataset' % fn[:52], hit == len(rows), '(%d of %d rows, to the last digit)' % (hit, len(rows)))
        rows = _csv_rows(os.path.join(ROOT, 'data', 'THEVA_Robinson_70K_angle_dependence.csv'))
        hit = 0
        g = _grid('theva_ap')
        for r in rows:
            nd = g.nodes.get((70.0, round(r[0], 5)))
            if nd is not None:
                j = np.flatnonzero(np.abs(nd[0] - r[1]) < 1e-6)
                hit += int(len(j) > 0 and abs(nd[1][j[0]] - r[2]) < 2e-3 * max(r[2], 1.0))
        must('THEVA_Robinson_70K_angle_dependence.csv: its rows are the dataset\'s', hit >= 0.995 * len(rows), '(%d of %d rows to 0.2 %%; the rest are points the dataset has twice)' % (hit, len(rows)))
        log('   So the two "Field Dependence" files and the angle file in data/ ARE this sample (THV202, TPL4622-AP, made November 2023): they are rows of the')
        log('   Robinson database\'s dataset.  data/README.md gives THEVA as their source "with permission"; the measurement is the Robinson Research Institute\'s,')
        log('   published under CC BY 4.0 (DOI %s).' % TAPES['theva_ap']['doi'])
    rows = _csv_rows(os.path.join(ROOT, 'data', 'THEVA_ProLine_TPL4420c_Robinson_2019_30K_50K_60K_70K.csv'))
    g = _grid('theva_proline_2019')
    hit = 0
    for r in rows:
        nd = g.nodes.get((round(r[0], 3), round(r[1], 5)))
        if nd is not None:
            j = np.flatnonzero(np.abs(nd[0] - r[2]) < 1e-6)
            hit += int(len(j) > 0 and abs(nd[1][j[0]] - r[3]) < 2e-3 * max(r[3], 1.0))
    must('THEVA_ProLine_TPL4420c_Robinson_2019 file: its rows are the 2019 dataset', hit >= 0.99 * len(rows), '(%d of %d rows)' % (hit, len(rows)))
    log('   That fourth file is ANOTHER sample: the 2019 Pro-Line tape with no artificial pinning (key theva_proline_2019), as data/README.md says.')
    log()
    # ------------------------------------------------------------------ 8. Babouche
    log('8. THE MODEL OF BABOUCHE AND OTHERS 2026 against the paper\'s own Table 1 (20 K, 19 T, field across the tape, A on the 4 mm tape):')
    for key, t1 in (('sst', 136.0), ('superpower', 268.0)):
        v = babouche(key, 20.0, 19.0, 0.0) * 0.4
        log('      %-11s model with Table 2\'s parameters %.0f A, Table 1 %.0f A: the model is %.0f %% above' % (key, v, t1, 100 * (v / t1 - 1)))
    v75 = babouche('ffj', 20.0, 7.5, 0.0) * 0.4
    log('      %-11s the paper tabulates its parameters at 7.5 T only: %.0f A there; Table 1 has 120 A at 19 T.  No check at 19 T is possible from the tables.' % ('ffj', v75))
    log('   The model is fitted to the Tohoku microbridge data as a share of each piece\'s own current at 77 K; Table 1 is the Geneva full-width measurement.  The')
    log('   paper says the two differ by 7 %, 12 % and 2 % on average at 20 K for the three tapes.  So the model times the 77 K current overstates Table 1 by')
    log('   12 to 16 %.  The module therefore uses the model for the FALL with field and angle beyond 8 T, anchored on the database\'s own sample at 8 T.')
    must('the model is within 20 % of Table 1 for the two tapes that can be checked', all(abs(babouche(k_, 20.0, 19.0, 0.0) * 0.4 / t - 1) < 0.20 for k_, t in (('sst', 136.0), ('superpower', 268.0))))
    log('   The model at 20 K and 7.5 T against the database\'s SuperPower HM sample (same batch number, another piece), A/cm; the sample between its 7 and 8 T:')
    for a in (0.0, 15.0, 30.0, 45.0, 60.0, 75.0, 85.0, 90.0):
        m_, d_ = babouche('superpower', 20.0, 7.5, a), ic_cm('superpower_hm', 20.0, 7.5, a)
        log('      %4g deg: model %6.0f, sample %6.0f, ratio %.2f' % (a, m_, d_, m_ / d_))
    log('   Carried to 19 T from the sample\'s 8 T with the model\'s fall: field across the tape %.0f A/cm, lowest over the angles %.0f A/cm; the paper measured 670 A/cm' % (
        ic_cm('superpower_hm', 20, 19.0, 0.0, 'design'), ic_cm('superpower_hm', 20, 19.0, None, 'design')))
    log('   across the tape on its piece.')
    log()
    # ------------------------------------------------------------------ 9. the module itself
    log('9. THE MODULE ITSELF.')
    must('nan above the measured field with source=measured', not (ic_cm('theva_ap', 20, 9.0) == ic_cm('theva_ap', 20, 9.0)))
    must('nan below the measured temperatures', not (ic_cm('superpower_hm', 5.0, 1.0) == ic_cm('superpower_hm', 5.0, 1.0)))
    must('inside() true at 20 K, 8 T and false at 20 K, 8.5 T', inside('theva_ap', 20, 8.0) and not inside('theva_ap', 20, 8.5))
    must('no high-field curve is used away from 20 K', not (ic_cm('theva_ap', 30, 10.0, None, 'design') == ic_cm('theva_ap', 30, 10.0, None, 'design')))
    must('the lowest over the angles is not above any angle', all(ic_cm('theva_ap', 20, 5.0) <= ic_cm('theva_ap', 20, 5.0, a) + 1e-6 for a in range(0, 180, 5)))
    a1, a2 = ic_cm('theva_ap', 20, 8.0, None, 'design'), ic_cm('theva_ap', 20, 8.001, None, 'design')
    must('the design curve joins the data at 8 T without a step', abs(a2 / a1 - 1) < 1e-3, '(%.1f and %.1f A/cm)' % (a1, a2))
    a1, a2 = ic_cm('superpower_hm', 20, 8.0, None, 'design'), ic_cm('superpower_hm', 20, 8.001, None, 'design')
    must('the SuperPower HM curve joins its data at 8 T without a step', abs(a2 / a1 - 1) < 5e-3, '(%.1f and %.1f A/cm)' % (a1, a2))
    t12 = tape12('theva_ap', 20.0)
    must('tape12 gives 1.2 times ic_cm', abs(t12(6.0) - 1.2 * ic_cm('theva_ap', 20, 6.0)) < 1e-9 and abs(t12(12.0) - 1.2 * ic_cm('theva_ap', 20, 12.0, None, 'design')) < 1e-9)
    must('tape12 goes on beyond every source, and says so', t12(35.0) > 0 and 'BEYOND' in t12.status(35.0) and 'measured' in t12.status(6.0))
    b = best(20.0, 5.0)
    must('best() is sorted', all(b[i][1] >= b[i + 1][1] for i in range(len(b) - 1)), '(%d tapes at 20 K and 5 T)' % len(b))
    v5, v8 = ic_cm('shanghai_hflt', 20, 5.0, 0.0), ic_cm('shanghai_hflt', 20, 8.0, 0.0)
    f5_, f8_ = ic_cm('faraday_ybco', 20, 5.0), ic_cm('faraday_ybco', 20, 8.0)
    log('   Round 42\'s two tapes took their points to 8 T from this database by hand: tape A 1,366.0 and 1,012.6 A/cm at 5 and 8 T (Shanghai Superconductor, field across')
    log('   the tape); tape B 3,001.6 and 2,277.3 (Faraday Factory, lowest over the angles).  The module: %.1f and %.1f; %.1f and %.1f.' % (v5, v8, f5_, f8_))
    must('round 42\'s four database points are reproduced', abs(v5 - 1366.0) < 0.5 and abs(v8 - 1012.6) < 0.5 and abs(f5_ - 3001.6) < 0.5 and abs(f8_ - 2277.3) < 0.5)
    log()
    log('SUMMARY.  %d of the module\'s own checks failed%s.  %d of the brief\'s figures differ from the files%s.' % (
        len(fails), (': ' + '; '.join(fails)) if fails else '', len(differs), (': ' + '; '.join(differs)) if differs else ''))
    json.dump(dict(fails=fails, differs=differs, tapes=list(TAPES)), open(os.path.join(LOGS, 'partTAPE_checks.json'), 'w'), indent=1)
    log.close()
    return not fails


POINTS = ((20.0, (1.0, 3.0, 5.0, 8.0, 10.0, 12.0, 15.0)), (30.0, (1.0, 3.0, 5.0, 8.0)), (40.0, (1.0, 3.0, 5.0)), (50.0, (1.0, 3.0, 5.0)), (65.0, (0.1, 0.3, 0.5, 1.0, 2.0, 3.0)),
          (70.0, (0.1, 0.3, 0.5, 1.0, 2.0, 3.0)), (77.5, (0.1, 0.3, 0.5, 1.0, 2.0, 3.0)))


def part_best():
    log = _Log('partTAPE_best.txt')
    log('Part TAPE, the best measured tape at each point, with the Theva AP tape beside it.  A/cm.  Coated conductors only (the %d tapes of kind 2G).' % sum(1 for r in TAPES.values() if r['kind'] == '2G'))
    log('"lowest": the lowest value over all measured angles.  "across": the field across the tape (0 degrees).  "along": the field along the tape\'s face (90 degrees).')
    log('Inside the database (to 8 T) every figure is MEASURED on the one sample of each tape.  Beyond it, at 20 K only, the figure is the sample\'s 8 T value times a')
    log('published fall (see the module): "design" and "lower" are given, for the three tapes that have such a source.  A tape with no source is not ranked there.')
    log()
    out = {}
    for T, Bs in POINTS:
        log('%g K' % T)
        log('   %6s | %-9s | %-44s | %-38s | %s' % ('field', 'direction', 'best tape', 'Theva AP', 'the next ones'))
        for B in Bs:
            for label, ang in (('lowest', None), ('across', 0.0), ('along', 90.0)):
                meas = best(T, B, ang, 'measured')
                rows = []
                if meas:
                    th = ic_cm('theva_ap', T, B, ang)
                    rank = [k for k, _ in meas].index('theva_ap') + 1 if th == th else None
                    rows.append(('measured', meas, th, rank))
                else:
                    for src in ('design', 'lower'):
                        bb = best(T, B, ang, src)
                        th = ic_cm('theva_ap', T, B, ang, src)
                        rank = [k for k, _ in bb].index('theva_ap') + 1 if (th == th and bb) else None
                        rows.append((src, bb, th, rank))
                for src, bb, th, rank in rows:
                    if not bb:
                        log('   %4g T | %-9s | %-44s |' % (B, label, 'no tape has a source here (%s)' % src)); continue
                    how = 'MEASURED' if src == 'measured' else 'BEYOND THE DATA, %s' % src
                    log('   %4g T | %-9s | %-22s %7.0f  %-13s | %7s  %-29s | %s' % (
                        B, label, bb[0][0], bb[0][1], how[:13] if src == 'measured' else src.upper() + ' (beyond)', ('%.0f' % th) if th == th else 'none',
                        ('number %d of %d, %.2f of the best' % (rank, len(bb), th / bb[0][1])) if rank else '', ', '.join('%s %.0f' % (k, v) for k, v in bb[1:4])))
                    out['%g|%g|%s|%s' % (T, B, label, src)] = dict(best=bb[0][0], value=bb[0][1], theva_ap=th, rank=rank, n=len(bb), order=bb[:6])
        log()
    log('What "beyond the data" rests on, for each tape that has a source:')
    for (tape, src), note in FALL_NOTE.items():
        log('   %-14s %-7s %s' % (tape, src, note))
    json.dump(out, open(os.path.join(LOGS, 'partTAPE_best.json'), 'w'), indent=1)
    log.close()
    return out


if __name__ == '__main__':
    todo = [a.lower() for a in sys.argv[1:]] or ['check', 'best']
    for name in todo:
        if name == 'build':
            build()
        elif name == 'check':
            part_checks()
        elif name == 'best':
            part_best()
        else:
            raise SystemExit('parts: build check best')
