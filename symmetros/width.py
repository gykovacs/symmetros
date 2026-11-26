"""THE BIN WIDTH OF THE NULL, FROM THE RECORD (width_rule='mismatch'; not the declared form, whose width is fixed at 2 %): the width at which the null's copies reproduce the record's clustering.

The bin width is a nuisance parameter of the null hypothesis.  It is estimated from a quantity no unit system can influence: K(r), the
number of pairs of objects closer than r, for r from the record's written precision to the widest candidate width (pairs closer than
two neighbouring lines of any system can be).  For a candidate width d: the latent draw and its copies under the null with bins d;
with the hub the record and the copies are exchangeable under the null hypothesis, so z(r) = (K_record - mean) / sd over all of them;
the mismatch D(d) = the mean of z^2 over r and over the draws.  Too coarse a bin lets the top of a pile slide off its base (copies
lose the pairs closer than the bin); too fine a bin breaks piles into bits that move apart (copies lose the pairs wider than the
bin).  The width chosen: the least mismatch (log D smoothed over the neighbouring candidates).

Candidates: cfg.width_top (8 %) divided by sqrt 2 repeatedly, down to the written precision (the median over the values of the written
step relative to the value; not below 0.1 %, and no candidate below 0.125 %).

    table(x, cfg, seed) -> [(d, D, p)]      d relative; p: the Monte Carlo p of the mismatch (the mean over the draws)
    choose(x, cfg, seed) -> (d, table)
"""
from dataclasses import replace
import numpy as np
from . import precision, null

RADII = 16


def written(x):
    """the record's written precision (log): the median over its values of the written step relative to the value, not below 0.1 %"""
    x = np.asarray(x, float); st = np.array([10.0**(-precision.decimals(v)) for v in x]); return max(float(np.median(np.log1p(st/x))), 0.001)


def candidates(prec, cfg): return [w for w in (cfg.width_top/2**(k/2) for k in range(20)) if np.log1p(w) >= max(prec, 0.00125)*0.999]


def pairs(Y, rad):
    """K[row, r]: the pairs closer than rad[r]"""
    Y = np.sort(Y, axis=1); i = np.arange(Y.shape[1]); K = np.zeros((len(Y), len(rad)))
    for a, y in enumerate(Y): K[a] = [(np.searchsorted(y, y + r, side='right') - i - 1).sum() for r in rad]
    return K


def table(x, cfg, seed=0):
    x = np.sort(np.asarray(x, float)); prec = written(x); rad = np.exp(np.linspace(np.log(prec), np.log1p(cfg.width_top), RADII)); out = []
    rs = precision.readings(x, cfg)[0]; pr, D0 = rs[0]
    for d in candidates(prec, cfg):
        c = replace(cfg, bin_width=float(np.log1p(d))); Ds, Ps = [], []
        for k in range(cfg.width_draws):
            rng = np.random.default_rng([int(seed), 7919, k]); y = precision.latent(x, D0, pr, rng, cfg.clip); C, _ = null.copies(y, c, cfg.width_copies, rng)
            K = pairs(np.vstack([y[None, :], C]), rad); Z = (K - K.mean(0))/(K.std(0) + 1e-9); D = (Z**2).mean(1); Ds.append(D[0]); Ps.append(float((D >= D[0]).mean()))
        out.append((float(d), float(np.mean(Ds)), float(np.mean(Ps))))
    return out


def choose(x, cfg, seed=0):
    T = table(x, cfg, seed); L = np.log(np.maximum([t[1] for t in T], 1e-12)); L = np.convolve(np.r_[L[0], L, L[-1]], [1/3]*3, 'valid')
    return T[int(np.argmin(L))][0], T
