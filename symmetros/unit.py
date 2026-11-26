"""THE UNIT WITH ITS UNCERTAINTY.  The test reports the unit at which its profile is largest, on a grid of 0.5 %.  This module refines
a unit that has been read and gives it an interval.

    estimate(x, unit)            the unit about which the objects near its lines are centred: the objects within the tolerance (3 %)
                                 of a line of the unit are taken, the unit is multiplied by exp(the median of their log offsets from
                                 their lines), and this is repeated until it no longer moves.  Objects of the background inside the
                                 windows lie evenly about the lines on average: they add noise, not bias.
    interval(x, unit)            (estimate, low, high): the percentile interval of the estimate over resamples of the record's objects
                                 with replacement, each started from the record's own estimate, WIDENED by the factor WIDEN about the
                                 estimate (in log).  The plain resampling interval is too narrow: on simulated records with a planted
                                 unit it covers that unit in 79-93 % of records for a nominal 95 %; widened by 1.6 it covers in
                                 91-97 % (reproduce/32_unit_coverage.py, results/unit_coverage.json).
    difference(x1, u1, x2, u2)   (the difference of two records' units in per cent, z, two-sided p), each unit's standard error taken
                                 from its widened interval
    alias(unit, reference)       the unit of the same lattice nearest a reference value

The estimate is a statement about a record that has been read; it is not a test, and it does not say whether a difference between
two records' units comes from their standards or from wear, material or the way the objects were weighed."""
import numpy as np
from math import erf, sqrt
from .config import DEFAULT
from .lines import log_lines

TOLERANCE = 0.03       # the objects within this (relative) of a line enter the estimate
RESAMPLES = 2000
WIDEN = 1.6            # the factor by which the resampling interval is widened (calibrated on simulated records)
FEW = 5                # with fewer objects near the lines there is no estimate


def _refine(y, q, LV, w, iters=60):
    for _ in range(iters):
        L = q + LV; i = np.clip(np.searchsorted(L, y), 1, len(L) - 1); d = np.where(y - L[i - 1] <= L[i] - y, y - L[i - 1], y - L[i]); k = np.abs(d) <= w
        if k.sum() < FEW: return float('nan')
        s = float(np.median(d[k])); q += s
        if abs(s) < 1e-7: break
    return q


def alias(unit, reference, cfg=DEFAULT):
    LV = log_lines(cfg.lineset); c = np.log(unit) + np.r_[LV, -LV, 0.0]; return float(np.exp(c[np.argmin(np.abs(c - np.log(reference)))]))


def estimate(x, unit, cfg=DEFAULT, tolerance=TOLERANCE):
    y = np.log(np.asarray(x, float)); return float(np.exp(_refine(y, float(np.log(unit)), np.sort(log_lines(cfg.lineset)), tolerance)))


def interval(x, unit, cfg=DEFAULT, resamples=RESAMPLES, seed=0, level=.95, tolerance=TOLERANCE, widen=WIDEN):
    y = np.log(np.asarray(x, float)); LV = np.sort(log_lines(cfg.lineset)); q = _refine(y, float(np.log(unit)), LV, tolerance)
    if q != q: return float('nan'), float('nan'), float('nan')
    rng = np.random.default_rng([int(seed), 17]); n = len(y); b = np.array([_refine(y[rng.integers(0, n, n)], q, LV, tolerance) for _ in range(resamples)]); b = b[b == b]
    lo, hi = np.percentile(b, [50*(1 - level), 50*(1 + level)]); return float(np.exp(q)), float(np.exp(q - widen*(q - lo))), float(np.exp(q + widen*(hi - q)))


def difference(x1, u1, x2, u2, cfg=DEFAULT, **kw):
    e1, a1, b1 = interval(x1, u1, cfg, **kw); e2, a2, b2 = interval(x2, alias(u2, e1, cfg), cfg, **kw)
    sd = sqrt((np.log(b1/a1)/3.92)**2 + (np.log(b2/a2)/3.92)**2); d = float(np.log(e2/e1)); z = d/sd if sd > 0 else float('nan')
    return 100*d, z, float(2*(1 - .5*(1 + erf(abs(z)/sqrt(2)))))
