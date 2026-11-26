"""THE LEVEL SETS OF A COUNT PROFILE AND THE NAMING OF A UNIT.

    runs(c)                       the level sets of a count profile
    name_unit(y, unit, width)     the unit named among the units of the same lattice: the largest excess on the half, the unit, the
                                  double and the triple (the lattice and the p-value are unchanged, only the name)"""
import numpy as np
from .lines import log_lines
from .config import DEFAULT


def runs(c):
    """the level sets of a count profile: [(h, start, end)] with end exclusive, every maximal stretch of bins with count >= h"""
    out = []
    for h in range(1, int(c.max()) + 1):
        on = np.r_[False, c >= h, False]; d = np.diff(on.astype(int)); st = np.flatnonzero(d == 1); en = np.flatnonzero(d == -1)
        out += [(h, int(s), int(e)) for s, e in zip(st, en)]
    return out


BASIC = np.log(np.array([.5, 1., 2., 3.]))                                   # the denominations attested in every system: half, one, two, three


def basic_score(y, q, w, cfg=DEFAULT):
    """the excess at log unit q on the basic denominations only: objects within +-w of the lines minus their expectation"""
    bw = cfg.bandwidth*np.log(2.0); c = q + BASIC; c = c[(c > y.min() - w) & (c < y.max() + w)]
    if not len(c): return -np.inf
    N = sum(((y >= v - w) & (y <= v + w)).sum() for v in c)
    E = sum(2*w*np.exp(-.5*((v - y)/bw)**2).sum()/(bw*np.sqrt(2*np.pi)) for v in c); return N - E          # raw excess: comparable across aliases


def name_unit(y, unit, width, cfg=DEFAULT):
    """the unit named among the aliases of the unit found (u x L, u / L for every line L, and u): the one with the highest basic score;
    the lattice and the p are unchanged, only the naming"""
    y = np.sort(np.asarray(y, float)); LV = log_lines(cfg.lineset); q = np.log(unit)
    cand = np.unique(np.r_[q, q + LV, q - LV]); lo = y.min() + np.log(cfg.unit_from); cand = cand[(cand >= lo) & (cand <= y.max())]
    sc = np.array([basic_score(y, v, width, cfg) for v in cand]); return float(np.exp(cand[np.argmax(sc)])), sc.max()
