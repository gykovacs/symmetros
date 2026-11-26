"""THE LINE SETS (multiples and fractions of the unit).

    core     (declared) the simple multiples and fractions that recur in documented weight systems, neighbours at least
             12 % apart, fixed before any reading: 1 1.5 2 3 4 5 6 8 10 12 16 20 24 30 40 50 60 100 300 and 1/2 1/3 2/3 1/4 3/4 1/5
             1/6 1/8 1/10 1/12 (5/6 left out: it would bring the closest two lines to 1.11).  Declared, not derived by a rule: the
             test is exact for any fixed set (the null does not use the lines); Table S1 documents where each line occurs and by what
             kind of evidence; robustness by the alternative sets below and the placebo sets.  Closest spacing 2/3 - 3/4 (1.125): the
             widest tolerance of every reading is about 6 % (profile.limits).
    marked   a stricter set: core without 8 16 40 50 100 300 1/10, the lines whose attestation leans most on ladder steps (L) and on
             statements reported at second hand (20 and 24, which lean on them in part, are kept)
    core56   core and 5/6;  core56i  core56 and the Indus doubling steps 32, 64
    full     core and the rarer 15, 25, 48, 80, 1/16
    placebo:<k>  as many lines as core over the same range at random gaps (placebo(k)): a control without simple ratios
    round    1 2 3 4 5 6 8 x 10^j and 1/8 1/6 1/4 1/3 3/8 1/2 2/3 3/4 3/2 (round numbers, not sourced: a sensitivity check, 06_sensitivity)"""
import numpy as np


def _decades(base, top=6):
    return sorted(set(round(b*10**j, 6) for j in range(top) for b in base if b*10**j >= 1 and (j == 0 or b >= 10)))


_CORE_M = [1, 1.5, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24, 30, 40, 50, 60, 100, 300]
_CORE_F = [1/2, 1/3, 2/3, 1/4, 3/4, 1/5, 1/6, 1/8, 1/10, 1/12]
_CORE = sorted(set(_CORE_M + _CORE_F))
SETS = {
    'core': _CORE,
    'marked': [v for v in _CORE if v not in (8, 16, 40, 50, 100, 300, 1/10)],
    'core56': sorted(set(_CORE + [5/6])),
    'core56i': sorted(set(_CORE + [5/6, 32, 64])),
    'full': sorted(set(_CORE + [15, 25, 48, 80, 1/16])),
    'round': sorted(set([d*10**j for j in range(7) for d in (1, 2, 3, 4, 5, 6, 8)] + [1/8, 1/6, 1/4, 1/3, 3/8, 1/2, 2/3, 3/4, 3/2])),
    # the region-specific sets (docs/region_lines.md), relative to each system's own unit
    'meso': [1/10, 1/8, 1/4, 1/3, 1/2, 2/3, 1, 1.5, 2, 3, 4, 5, 10, 20, 30, 40, 60, 120, 180, 300, 600],      # Hafford 2012; Powell 1989
    'indus': [1/16, 1/8, 1/4, 1/2, 1, 2, 4, 10, 20, 30, 40, 100],                                              # Miller 2013 (unit 13.6 g)
    'aegean': [1/18, 1/12, 1/6, 1/3, 1, 3, 4, 6, 8, 12, 16, 24, 48, 288, 480],                                # Alberti 2003 Tav. I col. vi (multiples of the Minoan unit x)
    'europe': [1/6, 1/3, 1/2, 2/3, 1, 1.5, 2, 3, 4, 5, 6, 8, 10],                                             # Ialongo 2025 p. 56 Fig. 4.7; Ialongo 2019 pp. 112, 118 (1/6 1/3 1/2 converted); unit 9.4-10.2 g (Ialongo et al. 2021 p. 4)
    'judah': [1/2, 2/3, 5/6, 1, 2, 4, 8, 12, 16, 24, 40],                                                      # Kletter 1998
    'foot': [1/16, 1/4, 1/2, 1, 1.5, 2, 2.25, 3, 4, 5, 6, 8, 13],                                              # Pakkanen 2007
    'viking': [1, 2, 3, 4, 5, 6, 7, 8, 10, 48],                                                               # relative to the þveiti (½ ertog, Kilger 2008 p. 316, a hypothesis): marks of Pedersen 2008 Tab. 6.13 p. 154 and the Norelund set (Kilger Tab. 8.8 p. 306); mark = 8 øre = 24 ertogs (Kilger pp. 280, 307)
    'viking_ore': [v/6 for v in (1, 2, 3, 4, 5, 6, 7, 8, 10, 48)],                                           # the same series relative to the øre (6 þveiti), for a record whose documented unit is the øre (the inset weights, Hadley et al. 2026 sec. 6)
    'yard': [1/2] + list(range(1, 201)),                                                                       # Thom 1967 (whole yards; the record reaches ~130)
    'roman': [1/24, 1/12, 1/6, 1/4, 1/3, 5/12, 1/2, 7/12, 2/3, 3/4, 5/6, 11/12, 1, 2, 3, 5, 7, 10],             # the libra and its twelfths (the Roman names of the fractions: Crawford 1974 vol. I p. 6; the table of fractions in the RIB II 2412 introduction; 1/24 = the semuncia); multiples with the unit stated: 7 (p(ondo) vii, RIB 2412.117) and the cast denominations of Rome, dupondius 2, tressis 3, quincussis 5, decussis 10 (Crawford 1974)
    'attic': [1/16, 1/12, 1/8, 1/6, 1/4, 1/3, 1/2, 1, 2],                                                      # the stater and its fractions: Lang & Crosby 1964 p. 4 and the legends
}


def placebo(k, like='core'):
    """placebo line set k: as many lines as the set `like` over the same range, the log gaps drawn at random between its smallest and
    largest gap (no simple ratios), rescaled to the range"""
    T = np.log(np.array(SETS[like], float)); G = np.diff(T); rng = np.random.default_rng([20261115, int(k)])
    L = np.r_[0.0, np.cumsum(rng.uniform(G.min(), G.max(), len(G)))]; return T[0] + L*(T[-1] - T[0])/L[-1]


def log_lines(name):
    """the log lines of a set: a name in SETS, or 'placebo:<k>' (placebo(k))"""
    if name.startswith('placebo:'): return placebo(int(name[8:]))
    return np.log(np.array(SETS[name], float))
