"""THE PRECISION: each value's written step and the preimage it was recorded from.

A value's step is its written precision (ten to the minus its decimals), promoted to half-units (a value ending in 5) or to tens (a whole
number ending in 0) in a decimal class whose last digits show that rounding.  The NEIGHBOUR TESTS: the count ending in 5 against those
ending in 4 and 6 (and 0 against 9 and 1), binomial at 1/3 — a smooth density makes neighbouring last digits about equally frequent,
rounding piles values onto 5 or 0 alone.  A class with p <= clear is rounded; p > ambiguous is not; in between the record is read both
ways (readings()).  The recording map (allowed values of a class, nearest allowed value) serves the latent draw (precision='neighbour'); the declared form
reads the values as written (tests/test_precision.py)."""
import numpy as np, numba as nb
from scipy.stats import binom

MAX_DECIMALS = 9
CAP_STEP = 10.0**(-MAX_DECIMALS)


def decimals(v, kmax=MAX_DECIMALS):
    """the decimals a value was written to (kmax: finer than that, e.g. unit-converted: the capped class)"""
    for k in range(kmax + 1):
        u = v*10.0**k
        if abs(u - round(u)) < 1e-14*abs(u): return k
    return kmax


@nb.njit(cache=True)
def _class_of(d):
    if d <= CAP_STEP: return -1, 0
    k = 0
    while k < MAX_DECIMALS:
        u = d*10.0**k
        if abs(u - 1.0) < 1e-9: return k, 1
        if abs(u - 5.0) < 1e-9: return k, 5
        if k == 0 and abs(u - 10.0) < 1e-9: return 0, 10
        k += 1
    return -1, 0


@nb.njit(cache=True)
def _allowed(m, k, c, prom):
    if c == 5: return m % 2 == 1
    if c == 10: return True
    d = m % 10
    return not (k > 0 and d == 0) and not ((prom & 1) == 1 and d == 5) and not ((prom & 2) == 2 and d == 0)


@nb.njit(cache=True)
def _preimages(x, D, promote, out):
    """the interval [a, b] of masses recorded as x[i] with step D[i]: between the midpoints to the nearest allowed values below and above"""
    for i in range(x.shape[0]):
        v = x[i]; d = D[i]
        if d <= CAP_STEP: out[i, 0] = v; out[i, 1] = v; continue
        k, c = _class_of(d); prom = promote[k] if k >= 0 else 0; m = int(np.floor(v/d + 0.5))
        lo = m - 1
        while lo >= 1 and not _allowed(lo, k, c, prom): lo -= 1
        hi = m + 1
        while not _allowed(hi, k, c, prom): hi += 1
        out[i, 0] = (m + lo)/2.0*d if lo >= 1 else m*d/2.0; out[i, 1] = (m + hi)/2.0*d


def preimages(x, D, promote):
    x = np.ascontiguousarray(x, float); out = np.empty((len(x), 2)); _preimages(x, np.ascontiguousarray(D, float), np.asarray(promote, np.int64), out); return out


def steps(x, promote):
    """the written step of every value under the class bits promote[k] (1: half-units; 2 on class 0: tens)"""
    x = np.asarray(x, float); out = np.empty(len(x))
    for i, v in enumerate(x):
        k = decimals(v); s = 10.0**(-k)
        if k < MAX_DECIMALS and (promote[k] & 1) == 1 and int(round(v*10.0**k)) % 10 == 5: s *= 5.0
        if k == 0 and (promote[0] & 2) == 2 and int(round(v)) % 10 == 0: s = 10.0
        out[i] = s
    return out


def tests(x):
    """the neighbour digit tests: [(k, bit, p)] for every decimal class k with a candidate"""
    x = np.asarray(x, float); dec = np.array([decimals(v) for v in x]); out = []
    for k in range(MAX_DECIMALS):
        sel = dec == k
        if not sel.any(): continue
        c = np.bincount(np.round(x[sel]*10.0**k).astype(np.int64) % 10, minlength=10)
        if c[5] > 0: out.append((k, 1, float(binom.sf(c[5] - 1, c[4] + c[5] + c[6], 1/3))))
        if k == 0 and c[0] > 0: out.append((0, 2, float(binom.sf(c[0] - 1, c[9] + c[0] + c[1], 1/3))))
    return out


FINE = 200           # 'as written': the written values snapped to a log grid of this many steps a bin (the null moves by whole bins, so every copy lies on it)


def readings(x, cfg):
    """the precision readings of a record: [(promote, steps)] for every combination of the ambiguous classes; and the ambiguous classes"""
    if cfg.precision == 'as written': return [('as written', cfg.tau/FINE)], []          # no latent draw: one reading
    base = np.zeros(MAX_DECIMALS, np.int64); amb = []
    if cfg.precision == 'neighbour':
        for k, bit, p in tests(x):
            if p <= cfg.clear: base[k] |= bit
            elif p <= cfg.ambiguous: amb.append((k, bit))
    out = []
    for m in range(2**len(amb)):
        pr = base.copy()
        for i, (k, bit) in enumerate(amb):
            if m >> i & 1: pr[k] |= bit
        out.append((pr, steps(x, pr)))
    return out, amb


def latent(x, D, promote, rng, clip=True):
    """each object's log weight uniformly on the preimage of its written value; clip: within [log min x, log max x]"""
    if isinstance(promote, str):                                        # 'as written': D the fine step; the values at half steps above the smallest,
        q = np.log(np.asarray(x, float)); lo = q.min(); k = np.floor((q - lo)/D)   # so that none lies on a bin edge of the null (bins anchored at the smallest)
        return np.where(q > lo, lo + (k + 0.5)*D, lo)
    x = np.asarray(x, float); P = np.log(np.maximum(preimages(x, D, promote), 1e-300))
    if clip: P[:, 0] = np.maximum(P[:, 0], np.log(x.min())); P[:, 1] = np.minimum(P[:, 1], np.log(x.max()))
    w = P[:, 1] > P[:, 0]; y = np.log(x).copy()                         # a value with no width (capped, or clipped to a point) stays at its value
    y[w] = P[w, 0] + rng.random(int(w.sum()))*(P[w, 1] - P[w, 0]); return y   # random numbers consumed in object order, only for objects with width
