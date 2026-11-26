"""THE BASELINES: the field's methods, for comparison.  Kendall's cosine quantogram phi(q) = sqrt(2/N) sum cos(2 pi x_i / q), maximised
over a grid of quanta q, read two ways:
    kendall(x, Q, iters)   Kendall (1974): the maximum of phi against the same maximum on samples from a smooth fit of the record
                           (a Gaussian kernel density of the log masses, Silverman's bandwidth: the record's density, no lattice)
    cqa(x, Q, iters)       the Monte Carlo of CQArchaeo (Lago, Cardarelli & Ialongo 2024; Ialongo, Hermann & Rahmstorf 2021): every
                           mass multiplied by 1 + U(-0.15, 0.15), the maximum of phi on the copies against the record's
    unround(x, rng)        Kendall's unrounding: every mass moved by a random fraction of its own recording step
    grid(lo, hi, step)     the grid of quanta (the field's practice: 2-24 g in 0.1 g steps, Lago, Cardarelli & Ialongo 2024, pp. 221,
                           224: quanta of 4-24, 4-16 and 2-14 g on 7-200 g; Ialongo 2019: 4-24 g; simulated records the same 2-24 units,
                           PRACTICE['sim'])
    analysed(x, unit_of)   the field's analysis range: only the masses within 7-200 g (Lago, Cardarelli & Ialongo 2024, sec. 2.2: "an
                           analysis-range of imin=7 and imax=200 provides consistent results throughout Western Eurasia"); weights in
                           grains converted; lengths kept whole (no stated practice)
Each returns dict(q, phi, p) with p = (1 + #{copies >= record}) / (iters + 1).
STANDARDISED (standardised=True; the blind readings): over a window wide enough for any unit, phi(q) is not alike in
distribution at every q: where the objects span few quanta (cos(2 pi x/q) near 1 for x << q) it drifts upwards, and its highest value
then lies at the window's top, whatever the record.  Each quantum's value is therefore judged against its own distribution under the
test's own null: z(q) = (phi(q) - mean)/sd, the mean and sd at q over the record and its copies together (so that record and copies are
treated alike), and the statistic is the highest z(q) over the window, on the record against the same on every copy.  The statistic
(phi) and each test's null are kept; only the scan over quanta is calibrated.  The quantum is that of the highest z(q); a maximum on the
window's first or last quantum is not a peak and locates no quantum (edge=True: the test may reject its null, but names no unit)."""
import numpy as np
from numba import njit, prange

GRAINS = 15.4324
ANALYSIS = {'g': (7.0, 200.0), 'grains': (7.0*GRAINS, 200.0*GRAINS)}
PRACTICE = {'g': (2.0, 24.0, 0.1), 'sim': (2.0, 24.0, 0.1), 'grains': (30.0, 370.0, 1.0), 'cm': (10.0, 100.0, 0.1), '0.1 ft': (10.0, 60.0, 0.1)}       # (lengths: steps of 0.1, fine enough for a quantum of 16 cm; 0.5 was not.  'sim': the practice for grams, 2-24 in steps of 0.1, on simulated records whose units are 6-40: quanta below 2 would read the step the values are written in, not a unit; 2-24, the ranges the sources print)


@njit(cache=True, parallel=True)
def _phi_max_rows(X, Q):
    """the highest quantogram value of every row of X over the quanta Q (compiled, rows in parallel)"""
    out = np.empty(X.shape[0]); c = np.sqrt(2.0/X.shape[1])
    for r in prange(X.shape[0]):
        best = -1e300
        for j in range(len(Q)):
            w = 2*np.pi/Q[j]; s = 0.0
            for i in range(X.shape[1]): s += np.cos(w*X[r, i])
            if s > best: best = s
        out[r] = c*best
    return out


@njit(cache=True, parallel=True)
def _phi(x, Q):
    out = np.empty(len(Q)); c = np.sqrt(2.0/len(x))
    for j in prange(len(Q)):
        w = 2*np.pi/Q[j]; s = 0.0
        for i in range(len(x)): s += np.cos(w*x[i])
        out[j] = c*s
    return out


@njit(cache=True, parallel=True)
def _phi_rows(X, Q):
    """the quantogram of every row of X at every quantum of Q (compiled, rows in parallel)"""
    out = np.empty((X.shape[0], len(Q))); c = np.sqrt(2.0/X.shape[1])
    for r in prange(X.shape[0]):
        for j in range(len(Q)):
            w = 2*np.pi/Q[j]; s = 0.0
            for i in range(X.shape[1]): s += np.cos(w*X[r, i])
            out[r, j] = c*s
    return out


def _read(x, Q, V, standardised):
    """the reading of the record x against its copies V over the quanta Q: dict(q, phi, p, edge)"""
    if not standardised:
        ph = phi(x, Q); j = int(np.argmax(ph)); Ts = phi_max(V, Q)
        return dict(q=float(Q[j]), phi=float(ph[j]), p=float((1 + np.sum(np.asarray(Ts) >= ph[j]))/(len(V) + 1.0)), edge=bool(j in (0, len(Q) - 1)))
    C = _phi_rows(np.ascontiguousarray(np.vstack([np.asarray(x, float)[None, :], np.asarray(V, float)])), np.asarray(Q, float))
    sd = C.std(0); Z = (C - C.mean(0))/np.where(sd > 0, sd, 1.0); T = Z.max(1); j = int(np.argmax(Z[0]))
    return dict(q=float(Q[j]), phi=float(C[0, j]), z=float(T[0]), p=float((1 + np.sum(T[1:] >= T[0] - 1e-12))/(len(V) + 1.0)), edge=bool(j in (0, len(Q) - 1)))


def phi(x, q): return _phi(np.asarray(x, float), np.asarray(q, float))
def phi_max(samples, Q): return _phi_max_rows(np.ascontiguousarray(np.asarray(samples, float)), np.asarray(Q, float))


def grid(lo, hi, step=0.1): return np.arange(lo, hi + step/2, step)


def _smooth_sample(x, rng):
    """a sample from the smooth fit: a Gaussian kernel density of the log masses (Silverman's bandwidth), reflected at the record's range
    so that the fit keeps the record's edges (an unreflected kernel blurs them, and the edges alone then make the quantogram peak)"""
    lx = np.log(x); lo, hi = lx.min(), lx.max(); h = 1.06*np.std(lx)*len(x)**(-0.2); v = rng.choice(lx, len(x)) + rng.normal(0, h, len(x))
    for _ in range(4): v = np.where(v < lo, 2*lo - v, v); v = np.where(v > hi, 2*hi - v, v)
    return np.exp(v)


def kendall(x, Q, iters=999, seed=0, standardised=False):
    rng = np.random.default_rng(seed); x = np.asarray(x, float)
    return _read(x, Q, [_smooth_sample(x, rng) for _ in range(iters)], standardised)


def cqa(x, Q, iters=999, seed=0, m=0.15, standardised=False):
    rng = np.random.default_rng(seed); x = np.asarray(x, float)
    return _read(x, Q, [x*(1 + rng.uniform(-m, m, len(x))) for _ in range(iters)], standardised)


def broadbent(x, Q, iters=999, seed=0, standardised=False):
    """UNIFORM SAMPLES, after Broadbent (1955, 1956): the quantogram's highest peak against samples uniform on the record's range, his
    'rectangular hypothesis'.  Not Broadbent's own test: his statistic is the lumped variance s^2/d^2 (of which the quantogram is
    Kendall's reworking), and for an unknown quantum he gives a sampling experiment, not a test"""
    rng = np.random.default_rng(seed); x = np.asarray(x, float); lo, hi = x.min(), x.max()
    return _read(x, Q, [rng.uniform(lo, hi, len(x)) for _ in range(iters)], standardised)


def pakkanen(x, Q, iters=999, seed=0, factors=(0.5, 1.0, 2.0), standardised=False):
    """KERNEL REPLICAS, after Pakkanen (2002, 2007, 2013): the highest peak against replicas drawn from kernel density estimates of the
    values at several bandwidths (Silverman's times 0.5, 1 and 2), the replicas of all bandwidths pooled; reflected at the record's range.
    Pakkanen uses bandwidths of about 0.8 to 1 times the standard value and no reflection; on the 21 dimensions of the Erechtheion this
    function gives his published peak (3.69 against 3.70 at 0.162 m; reproduce/08_baselines.py)"""
    rng = np.random.default_rng(seed); x = np.asarray(x, float); lo, hi = x.min(), x.max()
    h0 = 1.06*np.std(x)*len(x)**(-0.2); V = []
    for i in range(iters):
        v = rng.choice(x, len(x)) + rng.normal(0, h0*factors[i % len(factors)], len(x))
        for _ in range(4): v = np.where(v < lo, 2*lo - v, v); v = np.where(v > hi, 2*hi - v, v)
        V.append(v)
    return _read(x, Q, V, standardised)


def unround(x, rng):
    """every mass moved by a random fraction of its own recording step (the coarsest of 1, 0.1, 0.01, 0.001 that divides it)"""
    x = np.asarray(x, float); st = np.full(len(x), 0.001)
    for d in (0.01, 0.1, 1.0): st = np.where(np.abs(x/d - np.round(x/d)) <= 1e-6, d, st)
    return x + st*rng.uniform(-0.5, 0.5, len(x))


def blind_grid(x, step=0.005):
    """THE QUANTA OF A BLIND READING: practice's relation between masses and quanta (masses of 7-200 g with quanta of
    2-24 g, PRACTICE: quanta from a 3.5th of the lightest mass to an 8.33rd of the heaviest, so that the heaviest span several multiples)
    applied to the record itself, its 5th and 95th percentiles, on a relative step (0.5 %, the unit grid of this test).  The same rule for
    every record, real or simulated, with no expected unit; on Bronze Age weights in grams it gives about practice's 2-24 g.  Read STANDARDISED
    (module docstring): over so wide a window the raw quantogram drifts to the window's top"""
    x = np.asarray(x, float); lo = np.quantile(x, 0.05)/(7.0/2.0); hi = np.quantile(x, 0.95)/(200.0/24.0)
    if hi <= lo: hi = lo*1.5
    return np.exp(np.log(lo) + np.arange(int(np.ceil(np.log(hi/lo)/step)) + 1)*step)


def practice_grid(unit_of='g'):
    lo, hi, st = PRACTICE[unit_of]; return grid(lo, hi, st)


def analysed(x, unit_of='g'):
    x = np.asarray(x, float)
    if unit_of not in ANALYSIS: return x
    lo, hi = ANALYSIS[unit_of]; return x[(x >= lo) & (x <= hi)]
