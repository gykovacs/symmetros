"""ADVERSARIAL FAMILIES (held out: built after the method was fixed, to break it where Proposition approx says the level can fail):
records without a unit system whose density changes sharply within a cell or whose values are written coarsely.

  flank    a narrow hump (log-sd 0.15) holding 70 % of the objects, and 3-6 tight piles (log-sd 0.4 %) holding 30 %, all on one flank of
           the hump, 1-2 standard deviations from its centre: piles on a steep slope
  narrow   one lognormal of log-sd 0.06: the bulk (four standard deviations) narrower than a half-octave cell
  cliff    a flat stretch of an octave holding 20 % of the objects, then a cliff: 80 % in an exponential of scale 0.08 above it
  coarse   a lognormal of log-sd 0.4 centred at 3-10 g, written to whole grams (a step of 10-33 % of the value, against bins of 2 %)

The centre is log-uniform in 5-50 g (coarse: 3-10 g); values are written to 0.01 g (coarse: 1 g) and kept above 0.5 g.  100-3000 objects,
400 records a cell, 199 copies; the forms: level-set jitter (declared), pattern jitter (2 %), pattern jitter scaled, the gap-tree dihedral.
    python adversarial.py [--processes N]     -> ../results/adversarial.json (partial results as they arrive)"""
import os, sys, zlib, argparse, numpy as np
import run                                                           # registers the variants, patches the copies, sets the paths
from _common import draw_row, FIRST
from symmetros import simulate, studies, config

FAMILIES = ['flank', 'narrow', 'cliff', 'coarse']; SIZES = [100, 300, 900, 3000]; RECORDS = 400; B = 199
FORMS = ['declared', 'pattern jitter', 'pattern jitter scaled', 'gap dihedral']


def record(fam, n, rep):
    rng = np.random.default_rng([zlib.crc32(b'NP/adversarial'), zlib.crc32(fam.encode()), n, rep])
    c = np.log(rng.uniform(3, 10)) if fam == 'coarse' else rng.uniform(np.log(5), np.log(50))
    if fam == 'flank':
        m = int(round(.3*n)); k = int(rng.integers(3, 7)); side = rng.choice([-1, 1])
        mus = c + side*rng.uniform(1, 2, k)*0.15; y = np.r_[rng.normal(c, .15, n - m), rng.normal(mus[rng.integers(0, k, m)], .004)]
    elif fam == 'narrow': y = rng.normal(c, .06, n)
    elif fam == 'cliff':
        m = int(round(.2*n)); y = np.r_[rng.uniform(c - np.log(2), c, m), c + rng.exponential(.08, n - m)]
    else: y = rng.normal(c, .4, n)
    x = np.exp(y); x = np.round(x, 0 if fam == 'coarse' else 2); x = x[x > .5]
    return np.sort(x)


def job(j):
    form, cell, rep = j; fam, n = cell.split('@'); x = record(fam, int(n), rep)
    seed = int(zlib.crc32(('NP/adversarial/%s/%d' % (cell, rep)).encode()))
    return dict(job=j, n=len(x), steps=draw_row(x, config.VARIANTS[form], B, seed, 0, max_systems=1))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--processes', type=int, default=None); A = ap.parse_args()
    jobs = [[f, '%s@%d' % (fam, n), FIRST + r] for n in SIZES for f in FORMS for fam in FAMILIES for r in range(RECORDS)]
    studies.run(job, jobs, 'adversarial', A.processes, every=500)
