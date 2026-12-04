"""THE NULLS COMPARED: every null in use or proposed in neighbouring fields, with the declared statistic, on the same records (the
related-work table and the comparison of the simulations).

  level-set jitter the paper's null (declared)
  smoothed         Kendall (1974): a sample from a Gaussian kernel density of the log values (Silverman's bandwidth), reflected at the range
  kernel replicas  Pakkanen (2002): kernel density of the masses at 0.5, 1, 2 times Silverman's bandwidth, pooled
  uniform          Broadbent (1955, 1956): uniform on the record's range of masses
  jitter 15 %      Ialongo (2019), Lago et al. (2024): every mass times 1 + U(-0.15, 0.15)
  spacings         the gaps of the sorted record permuted (exact for flat records)
  blocks of 10     blocks of 10 consecutive gaps permuted
  random shift     a uniform shift of the log values on the record's range taken as a circle (Lotwick & Silverman 1982)
  interval jitter  every value redrawn uniformly in its fixed window of the log axis, windows of width d (Amarasingham et al. 2012)
  pattern jitter   runs of values with gaps <= R held rigid, each run's start redrawn uniformly in its fixed window of width d, runs kept
                   more than R apart; sampled exactly on a grid of 0.05 % (Harrison & Geman 2009); R 2 %: the package's form (end runs held)
  gap mirror       the single-linkage tree of the gaps at L 2^k, every node keeping or reversing its children (gaptree.py)

Level: flat, a lattice on a flat background, two lattices, tight piles, ragged clusters (300 objects) and the dense families (900).
Power: one system on a flat background (a fifth at 3 % scatter, a tenth at 1 %), on broad humps (a fifth at 2 %) and in a dense bulk.
200 records a cell, 99 copies; every null starts from the same reading of the same record.
    python compare_nulls.py [--processes N]     -> ../results/compare_nulls.json (partial results as they arrive)
"""
import os, sys, json, zlib, argparse, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); os.environ.setdefault('SYMMETROS_RESULTS', os.path.join(HERE, '..', 'results')); sys.path.insert(0, HERE)
from symmetros import null, inference, studies, simulate, baselines as bl, Config, pattern_jitter
import gaptree

HALF_OCT, GRID = 0.5*np.log(2.0), 0.0005


def pattern_sampler(y, R, d, B, rng):
    """uniform draws of the run starts given the runs (gaps <= R), each run's fixed window [k d, (k+1) d) and separation > R"""
    y = np.sort(y); br = np.r_[0, np.flatnonzero(np.diff(y) > R) + 1, len(y)]
    runs = [y[br[i]:br[i + 1]] - y[br[i]] for i in range(len(br) - 1)]; L = np.array([r[-1] for r in runs])
    w = np.floor(y[br[:-1]]/d)
    pos = [np.arange(np.ceil(w[k]*d/GRID), np.floor((w[k] + 1)*d/GRID - 1e-9) + 1)*GRID for k in range(len(runs))]
    F = [np.ones(len(pos[0]))]                                   # F[k][t]: arrangements of runs 0..k with run k at pos[k][t]
    for k in range(1, len(runs)):
        c = np.r_[0.0, np.cumsum(F[-1])]; lim = pos[k] - L[k - 1] - R + GRID   # run k - 1 starts before pos - L[k-1] - R (to the grid step)
        F.append(c[np.searchsorted(pos[k - 1], lim, side='left')]); F[-1] = F[-1]/max(F[-1].max(), 1e-300)
    C = np.empty((B, len(y)))
    for b in range(B):
        t = np.empty(len(runs)); k = len(runs) - 1; t[k] = rng.choice(pos[k], p=F[k]/F[k].sum())
        for k in range(len(runs) - 2, -1, -1):
            ok = pos[k] < t[k + 1] - L[k] - R + GRID; p = F[k]*ok; t[k] = rng.choice(pos[k], p=p/p.sum())
        C[b] = np.concatenate([t[k] + runs[k] for k in range(len(runs))])
    return C


def copies(name, y, rng, B=99):
    y = np.sort(y); x = np.exp(y); n = len(y)
    if name == 'level-set jitter': return null.copies(y, Config(), B, rng)[0]
    if name == 'gap mirror': return gaptree.copies_grid(y, B, rng, 'fixed', 'mirror')
    if name == 'smoothed': return np.log(np.array([bl._smooth_sample(x, rng) for _ in range(B)]))
    if name == 'kernel replicas':
        lo, hi = x.min(), x.max(); h0 = 1.06*np.std(x)*n**(-0.2); C = []
        for i in range(B):
            v = rng.choice(x, n) + rng.normal(0, h0*(0.5, 1.0, 2.0)[i % 3], n)
            for _ in range(4): v = np.where(v < lo, 2*lo - v, v); v = np.where(v > hi, 2*hi - v, v)
            C.append(np.log(v))
        return np.array(C)
    if name == 'uniform': return np.log(rng.uniform(x.min(), x.max(), (B, n)))
    if name == 'jitter 15 %': return y[None] + np.log1p(rng.uniform(-.15, .15, (B, n)))
    if name in ('spacings', 'blocks of 10'):
        blk = 1 if name == 'spacings' else 10; d = np.diff(y); C = []
        for _ in range(B):
            if blk == 1: dd = rng.permutation(d)
            else:
                off = int(rng.integers(blk)); parts = np.split(d, [c for c in range(off, len(d), blk) if 0 < c < len(d)])
                dd = np.concatenate([parts[k] for k in rng.permutation(len(parts))])
            C.append(np.r_[y[0], y[0] + np.cumsum(dd)])
        return np.array(C)
    if name == 'random shift':
        a, Lr = y[0], y[-1] - y[0] + 1e-9; return a + np.mod(y[None] - a + rng.uniform(0, Lr, (B, 1)), Lr)
    if name.startswith('interval jitter'):
        d = 0.02 if '2 %' in name else HALF_OCT; return (np.floor(y/d)[None] + rng.random((B, n)))*d
    if name.startswith('pattern jitter'):
        if '0.5 %' in name: return pattern_sampler(y, np.log(1.005), HALF_OCT, B, rng)
        return pattern_jitter.sampler(y, np.log(1.02), HALF_OCT, B, rng)
    raise KeyError(name)


NULLS = ['level-set jitter', 'smoothed', 'kernel replicas', 'uniform', 'jitter 15 %', 'spacings', 'blocks of 10', 'random shift',
         'interval jitter, 2 %', 'interval jitter, half octave', 'pattern jitter, R 0.5 %', 'pattern jitter, R 2 %', 'gap mirror']
LEVEL = ['flat_std@300', 'L1@300', 'a:L2@300', 'a:L6@300', 'a:RC@300', 'NL:smooth@900', 'NL:piles@900']
POWER = ['D:flat:0.2:0.03@300', 'D:flat:0.1:0.01@300', 'D:humps:0.2:0.02@300', 'S:NL:smooth:0.2:0.01@900']


def job(a):
    fam, rep = a; x = simulate.record(fam, rep)[0]; seed = zlib.crc32(('CMP/%s/%d' % (fam, rep)).encode()); cfg = Config()
    y = np.sort(inference.draw(np.sort(x), cfg, 1, seed)[0]); out = {}
    for k, nm in enumerate(NULLS):
        C = np.sort(copies(nm, y, np.random.default_rng([seed, k])), axis=1)
        out[nm] = float(inference.score(np.vstack([y[None], C]), cfg)[0])
    return dict(job=[fam, rep], p=out)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--processes', type=int, default=None); ap.add_argument('--records', type=int, default=200); A = ap.parse_args()
    rows = studies.run(job, [[f, 40000 + k] for f in LEVEL + POWER for k in range(A.records)], 'compare_nulls', A.processes, every=100)
    print('%-30s' % '', ' '.join('%9s' % f.split('@')[0][-9:] for f in LEVEL + POWER))
    for nm in NULLS:
        print('%-30s' % nm, ' '.join('%9.3f' % np.mean([r['p'][nm] <= .05 for r in rows if r['job'][0] == f]) for f in LEVEL + POWER))
