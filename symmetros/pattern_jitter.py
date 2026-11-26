"""PATTERN JITTER (cfg.null = 'pattern_jitter'), as published, for log weights (after Harrison & Geman 2009 and Amarasingham et al.
2012): the one-level member of the family the level-set null (null.py) extends.
  runs: neighbouring values with gaps <= R (single linkage at R = cfg.bin_width) are held rigid;
  each run's start stays in its window [o + k d, o + (k + 1) d), d = cfg.grid_cell octaves, the windows anchored at the record's
  smallest value o (so the test is invariant under a change of unit);  the first and the last run are held (Harrison & Geman 2009,
  footnote 4), so o, the windows and the range are statistics of every copy;
  neighbouring runs stay strictly more than R apart (so no two runs merge);
  every run moves on its own grid of step GRID through its own start (so the record is in the support);  uniform among these
  placements by an exact forward count and backward draw.

    sampler(y, R, d, B, rng)    B copies of the sorted log values y
    copies(y, cfg, B, rng)      the interface of null.copies
"""
import numpy as np

GRID = 0.0005
EPS = 1e-9          # two values are in one run when their gap is at most R + EPS; runs of a copy stay more than R + EPS/2 apart (written
                    # values lie on a grid, so a gap can equal R to rounding error: one rule, one expression, in the count and in the draw)


def sampler(y, R, d, B, rng):
    y = np.sort(np.asarray(y, float)); o = y[0]; br = np.r_[0, np.flatnonzero(np.diff(y) > R + EPS) + 1, len(y)]
    runs = [y[br[i]:br[i + 1]] - y[br[i]] for i in range(len(br) - 1)]; K = len(runs)
    if K < 3: return np.repeat(y[None], B, 0)
    s0 = y[br[:-1]]; L = np.array([r[-1] for r in runs]); w = np.floor((s0 - o)/d + 1e-12)
    pos = []
    for k in range(K):
        if k == 0 or k == K - 1: pos.append(np.array([s0[k]])); continue
        lo, hi = o + w[k]*d, o + (w[k] + 1)*d
        j0 = int(np.ceil((lo - s0[k])/GRID - 1e-9)); j1 = int(np.floor((hi - s0[k])/GRID - 1e-9))
        p = s0[k] + np.arange(j0, j1 + 1)*GRID; pos.append(p[(p >= lo - 1e-12) & (p < hi - 1e-12)])
    F = [np.ones(len(pos[0]))]                     # F[k][t]: arrangements of runs 0..k with run k at pos[k][t]
    for k in range(1, K):
        c = np.r_[0.0, np.cumsum(F[-1])]
        n_ok = np.searchsorted(pos[k - 1], pos[k] - L[k - 1] - R - EPS/2, side='left')    # previous start s with pos - (s + L) > R + EPS/2
        f = c[n_ok]; F.append(f/max(f.max(), 1e-300))
    if F[-1].sum() <= 0: raise ValueError('the record is outside its own support')
    C = np.empty((B, len(y)))
    for b in range(B):
        t = np.empty(K); t[-1] = pos[-1][0]
        for k in range(K - 2, -1, -1):
            ok = pos[k] < t[k + 1] - L[k] - R - EPS/2; p = F[k]*ok; t[k] = rng.choice(pos[k], p=p/p.sum())
        C[b] = np.concatenate([t[k] + runs[k] for k in range(K)])
    return C


def copies(y, cfg, B, rng):
    return sampler(y, cfg.tau, cfg.grid_cell*np.log(2.0), B, rng), dict(log2cell=float('inf'), nbins=0)
