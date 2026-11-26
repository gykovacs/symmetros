"""RECORD-SPECIFIC SURROGATES: copies of a real record that keep its own structure but carry no lattice, to calibrate its p and the
chance that its unit matches a documented one.  Both act on the latent configuration y (log weights).

    lattice_free(y, rng)   the record's tight piles (chains with gaps under 0.6 %, at least 8 objects) moved rigidly to random positions
                           in the range, every other object redrawn from the record's own density smoothed by a quarter octave
    humps(y, rng)          the record's own clusters (split at gaps over 1 %, then any cluster wider than 8 % at its largest gap) moved
                           rigidly to independent uniform positions in the range: every hump keeps its shape and size
    piles(y), clusters(y)  the index groups the two move"""
import numpy as np


def piles(y, gap=.006, kmin=8):
    o = np.argsort(y); ys = y[o]; br = np.flatnonzero(np.diff(ys) >= gap); st = np.r_[0, br + 1]; en = np.r_[br + 1, len(ys)]
    return [o[s:e] for s, e in zip(st, en) if e - s >= kmin]


def clusters(y, gap=.01, wmax=.08):
    o = np.argsort(y); ys = y[o]; br = np.flatnonzero(np.diff(ys) > gap); todo = [(s, e) for s, e in zip(np.r_[0, br + 1], np.r_[br + 1, len(ys)])]; out = []
    while todo:
        s, e = todo.pop()
        if ys[e - 1] - ys[s] <= wmax or e - s < 2: out.append(o[s:e]); continue
        m = s + 1 + int(np.argmax(np.diff(ys[s:e]))); todo += [(s, m), (m, e)]
    return out


def lattice_free(y, rng):
    z = np.array(y, float); lo, hi = z.min(), z.max(); inp = np.zeros(len(z), bool)
    for P in piles(y):
        c = y[P].mean(); half = .5*(y[P].max() - y[P].min()); z[P] = y[P] - c + rng.uniform(lo + half + 1e-6, hi - half - 1e-6); inp[P] = True
    rest = np.flatnonzero(~inp); src = y[rest]; v = src[rng.integers(0, len(src), len(rest))] + rng.normal(0, .25*np.log(2), len(rest))
    v = np.where(v < lo, 2*lo - v, v); v = np.where(v > hi, 2*hi - v, v); z[rest] = np.clip(v, lo, hi)
    return np.sort(z)


def humps(y, rng):
    z = np.array(y, float); lo, hi = z.min(), z.max()
    for P in clusters(y):
        c = .5*(y[P].max() + y[P].min()); half = .5*(y[P].max() - y[P].min()); z[P] = y[P] - c + rng.uniform(lo + half, hi - half)
    return np.sort(z)


KINDS = {'flat': lattice_free, 'humps': humps}
