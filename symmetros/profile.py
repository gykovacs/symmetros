"""THE STATISTIC (declared): THE ALIGNMENT PROFILE, INTEGRATED OVER THE TOLERANCE, THE UNITS MIXED.

BLIND BELOW THE BIN (cfg.blind, declared): before anything is counted, the objects of every row are spread evenly inside their bin of
the null's grid (even), so the score is a function of the bin counts alone: the statistic sees what the null holds and nothing finer.
(Without it a pile cut by a bin edge is blunter in the copies than in the record, and records with sharp piles are over-read.)

For a configuration (log weights), a unit u (a log grid from cfg.unit_from of the smallest value, step cfg.unit_step but not finer
than the smallest tolerance and never finer than 0.1 %) and a tolerance w:

  N(u, w)   the objects within w of a line of u (the line set cfg.lineset);
  E(u, w)   what the configuration's own density gives there: for every line, the objects within half a null cell of it
            (cfg.grid_cell octaves: the stretch over which the null spreads a piece) per unit of log weight, times 2w;
  z(u, w) = (N - E) / sqrt(E + 1), averaged over the units within +-w of u.

Alignment is a curve in the tolerance, so it is integrated: Z(u) = the mean of z(u, w) over ten tolerances equally spaced on the log
scale from half the null's bin (closer than that means nothing at the null's resolution) to half the closest spacing of two lines
(wider than that no longer separates neighbouring lines).  A true system lights up a family of units (the unit, its half, its
double), so the units are mixed, not maximised: the score of a configuration is the log of the mean over the units of the Bayes
factor of a positive shift of a standard normal score under a half-normal prior, BF(z) = sqrt(2) exp(z^2/4) Phi(z / sqrt 2).
The p-value is the rank of the record's score among its copies'.  The unit reported: the largest Z of the record.

    score(Y, cfg) -> (p, the score of every row, the record's unit)        row 0 the record; rows in any object order
"""
import numpy as np
from numba import njit
from scipy.ndimage import uniform_filter1d
from scipy.special import log_ndtr
from .lines import log_lines

TOLERANCES = 10     # the quadrature of the integral over the tolerance
CHUNK = 64          # rows scored at a time (memory only)


def log_bf(z): return .5*np.log(2) + z*z/4 + log_ndtr(z/np.sqrt(2))


def limits(cfg):
    """the tolerances integrated over: from cfg.floor_bins bins of the null to half the closest log spacing of two lines of the declared
    general set (about 6 %), the same for every reading; a denser set in use (a regional series) narrows it to half its own closest
    spacing, so that the windows of neighbouring lines never overlap"""
    top = min(np.diff(np.sort(log_lines('core'))).min(), np.diff(np.sort(log_lines(cfg.lineset))).min())/2; floor = float(np.log1p(cfg.floor_bins*np.expm1(cfg.tau)))
    if not top > floor: raise ValueError('line set %r: its closest lines are too close for the tolerances (half their spacing %.4f is not above the floor %.4f)' % (cfg.lineset, top, floor))
    return floor, float(top)


def unit_grid(Y, cfg):
    a, _ = limits(cfg); st = min(cfg.unit_step, max(a, 0.001)); lo = float(np.min(Y)); q0 = lo + np.log(cfg.unit_from)
    qs = q0 + np.arange(int(np.ceil((np.max(Y) - q0)/st)) + 1)*st
    if cfg.units is not None and np.ndim(cfg.units) == 2:                   # several ranges (e.g. a documented lattice: the unit times each line): their union
        m = np.zeros(len(qs), bool)
        for lo_, hi_ in cfg.units: m |= (qs >= np.log(lo_) - 1e-12) & (qs <= np.log(hi_) + 1e-12)
        if m.any(): qs = qs[m]
        else: qs = np.unique(np.concatenate([np.log(lo_) + np.arange(int(np.floor((np.log(hi_) - np.log(lo_))/st)) + 1)*st for lo_, hi_ in cfg.units]))      # no range inside the record's own search range: every range on the step
    elif cfg.units is not None:
        a0, a1 = np.log(cfg.units[0]), np.log(cfg.units[1]); keep = qs[(qs >= a0 - 1e-12) & (qs <= a1 + 1e-12)]
        qs = keep if len(keep) else a0 + np.arange(int(np.floor((a1 - a0)/st)) + 1)*st      # a given unit outside the record's own search range
    return qs, st


@njit(cache=True)
def _difference(y, LV, w, q0, st, nq, d):
    """d[k] += 1 at the first unit and -= 1 after the last unit whose line LV[l] has the object y[j] within w (the arithmetic of the
    array form kept term by term)"""
    for j in range(len(y)):
        for l in range(len(LV)):
            lo = int(np.ceil(((y[j] - LV[l] - w) - q0)/st - 1e-9)); hi = int(np.floor(((y[j] - LV[l] + w) - q0)/st + 1e-9))
            lo = 0 if lo < 0 else (nq if lo > nq else lo); hi = -1 if hi < -1 else (nq - 1 if hi > nq - 1 else hi)
            if hi >= lo: d[lo] += 1.0; d[hi + 1] -= 1.0


def counts(Y, qs, LV, w):
    """N[row, unit]: the objects within w of a line of the unit (qs an even grid)"""
    st = qs[1] - qs[0] if len(qs) > 1 else 1.0; q0 = qs[0]; nq = len(qs); N = np.zeros((len(Y), nq))
    for i, y in enumerate(Y):
        d = np.zeros(nq + 1); _difference(y, LV, w, q0, st, nq, d); N[i] = np.cumsum(d)[:nq]
    return N


@njit(cache=True)
def _within(y, qs, LV, G):
    """C[unit, line]: the objects of the sorted row y in [P - G/2, P + G/2] for P = qs[unit] + LV[line] (searchsorted right - left)"""
    n = len(y); C = np.empty((len(qs), len(LV)), np.int64)
    for u in range(len(qs)):
        for l in range(len(LV)):
            P = qs[u] + LV[l]; v = P + G/2; a = 0; b = n
            while a < b:
                m = (a + b) >> 1
                if y[m] <= v: a = m + 1
                else: b = m
            hi = a; v = P - G/2; a = 0; b = n
            while a < b:
                m = (a + b) >> 1
                if y[m] < v: a = m + 1
                else: b = m
            C[u, l] = hi - a
    return C


def cell_density(Y, qs, LV, G):
    """D[row, unit]: summed over the unit's lines inside the configuration's range, the objects within half a cell of the line per unit
    of log weight (rows sorted); the expected count within +-w of the lines is 2 w D"""
    D = np.zeros((len(Y), len(qs))); P = qs[:, None] + LV[None, :]
    for i, y in enumerate(Y):
        inside = (P > y[0] - G/2) & (P < y[-1] + G/2)
        D[i] = np.sum(np.where(inside, _within(np.ascontiguousarray(y), qs, LV, G)/G, 0.0), axis=1)
    return D


def _masked_profile(Y, cfg, mask):
    """the integrated profile with the stretches of mask [(a, b)] (log mass) no evidence either way: at every tolerance w, a line of a
    unit whose window [P - w, P + w] touches a stretch is left out of that unit's count N and expectation E (the further step's scoring,
    systems.score_free); otherwise as profile().  The mask depends on the lines alone, so it is computed once per tolerance"""
    a, b = limits(cfg); W = np.exp(np.linspace(np.log(a), np.log(b), TOLERANCES)); G = cfg.grid_cell*np.log(2.0)
    Y = np.sort(np.atleast_2d(Y), axis=1); qs, st = unit_grid(Y, cfg); LV = log_lines(cfg.lineset); P = qs[:, None] + LV[None, :]
    from .fastsel import between, masked_counts
    Ma = np.array([m[0] for m in mask]); Mb = np.array([m[1] for m in mask]); o = np.argsort(Ma); Ma, Mb = Ma[o], Mb[o]
    def touches(lo_, hi_):                                  # does [lo_, hi_] meet any stretch (the stretches disjoint and sorted)
        k = np.searchsorted(Ma, hi_, 'right') - 1; return (k >= 0) & (Mb[np.maximum(k, 0)] > lo_)
    keep = [~touches(P - w, P + w) for w in W]; Z = np.zeros((len(Y), len(qs)))
    for i, y in enumerate(Y):
        inside = (P > y[0] - G/2) & (P < y[-1] + G/2)
        cn = (lambda a_, b_: between(y, a_, b_)) if cfg.fast_further else (lambda a_, b_: np.searchsorted(y, b_, 'right') - np.searchsorted(y, a_, 'left'))
        Dl = np.where(inside, cn(P - G/2, P + G/2)/G, 0.0)
        for w, kp in zip(W, keep):
            N = masked_counts(y, P, w, kp) if cfg.fast_further else np.sum(np.where(kp, cn(P - w, P + w), 0), axis=1)
            E = 2*w*np.sum(np.where(kp, Dl, 0.0), axis=1); S = (N - E)/np.sqrt(E + 1.0); h = int(round(w/st)) if cfg.soft else 0
            Z[i] += uniform_filter1d(S, 2*h + 1, mode='nearest') if h else S
    return Z/TOLERANCES, qs


def profile(Y, cfg, parts=False, mask=None):
    """Z[row, unit], the integrated profile, and the unit grid (log); parts: also the profile at each tolerance (a list of arrays like
    Z) and the tolerances; mask: stretches of log mass that are no evidence either way (_masked_profile; the further step)"""
    if mask:
        assert not parts; return _masked_profile(Y, cfg, mask)
    a, b = limits(cfg); W = np.exp(np.linspace(np.log(a), np.log(b), TOLERANCES)); G = cfg.grid_cell*np.log(2.0)
    Y = np.sort(np.atleast_2d(Y), axis=1); qs, st = unit_grid(Y, cfg); LV = log_lines(cfg.lineset); Z = np.zeros((len(Y), len(qs))); P = []
    assert not parts or len(Y) <= CHUNK
    for r0 in range(0, len(Y), CHUNK):
        Yc = Y[r0:r0 + CHUNK]; D = cell_density(Yc, qs, LV, G); Zc = Z[r0:r0 + CHUNK]
        for w in W:
            N = counts(Yc, qs, LV, w); E = 2*w*D; S = (N - E)/np.sqrt(E + 1.0); h = int(round(w/st)) if cfg.soft else 0
            F = uniform_filter1d(S, 2*h + 1, axis=1, mode='nearest') if h else S; Zc += F
            if parts: P.append(F)
    return (Z/TOLERANCES, qs, P, W) if parts else (Z/TOLERANCES, qs)


def even(Y, tau, lo=None):
    """every row's objects spread evenly inside their bin of the null's grid (anchored at lo; default: row 0's smallest value): the
    k-th of the c objects of a bin at (k + 1/2)/c of it, so that what follows is a function of the bin counts alone"""
    Y = np.atleast_2d(Y); lo = Y[0].min() if lo is None else lo; out = np.empty_like(Y)
    for i, y in enumerate(Y):
        b = np.floor((y - lo)/tau + 1e-9).astype(np.int64); o = np.argsort(b, kind='stable'); bs = b[o]
        first = np.searchsorted(bs, bs, 'left'); c = np.searchsorted(bs, bs, 'right') - first; out[i, o] = lo + (bs + (np.arange(len(bs)) - first + .5)/c)*tau
    return out


def score(Y, cfg):
    if cfg.blind: Y = even(Y, cfg.tau, float(np.atleast_2d(Y)[0].min()) - float(cfg.anchor)*cfg.tau)     # the null's grid (cfg.anchor: its shift)
    Z, qs = profile(Y, cfg); L = log_bf(Z); mx = L.max(1, keepdims=True); s = mx[:, 0] + np.log(np.mean(np.exp(L - mx), axis=1))
    return float(np.mean(s >= s[0] - 1e-12)), s, float(np.exp(qs[int(np.argmax(Z[0]))]))
