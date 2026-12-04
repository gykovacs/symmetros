"""PATTERN JITTER WITH A LINKAGE THAT SHRINKS WITH THE SIZE (the referee's remedy for freezing): R = 2 % min(1, 300/n), so that n R,
and with it the probability of Theorem freeze that a dense stretch splits, stays fixed from 300 objects on.  Below 300 objects it is
pattern jitter at 2 % (Tables level/forms), so only 900 and 3000 are run: the level of the twelve families (the records and seeds of
03_level and 31_dense, 400 records a cell, the dense 200) and the power of every planted design (the records and seeds of
33_power_families, 100 records a cell, 50 at 3000), 199 copies.
    python pj_scaled.py [--processes N]     -> ../results/pj_scaled.json (partial results as they arrive)"""
import os, sys, argparse
import run                                                           # registers the variant, patches the copies, sets the paths
from _common import draw_row, FIRST
from symmetros import simulate, studies, config

CFG = config.VARIANTS['pattern jitter scaled']; B = 199
LEVEL = ['flat_std', 'flatwide', 'L1', 'a:L2', 'a:L6', 'a:H2r', 'a:hf', 'a:mixed', 'a:R', 'a:RC']
POWER_FAM = LEVEL + ['NL:smooth', 'NL:piles']; COMBOS = [('0.2', '0.01'), ('0.2', '0.03'), ('0.1', '0.01'), ('0.1', '0.03')]


def job(j):
    kind, cell, rep = j; x, tr = simulate.record(cell, rep)
    tag = {'level': 'D/level', 'dense': 'D/dense', 'power': 'D/power_families'}[kind]
    return dict(job=j, truth=float(tr.get('unit', 0.0)), steps=draw_row(x, CFG, B, simulate.seed(tag, cell, rep), 0, max_systems=1))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--processes', type=int, default=None); A = ap.parse_args()
    jobs = [['level', '%s@%d' % (f, n), FIRST + r] for n in (900, 3000) for f in LEVEL for r in range(400)]
    jobs += [['dense', '%s@%d' % (f, n), FIRST + r] for n in (900, 3000) for f in ('NL:smooth', 'NL:piles') for r in range(200)]
    jobs += [['power', 'S:%s:%s:%s@%d' % (f, w, s, n), FIRST + r] for n in (900, 3000) for f in POWER_FAM for w, s in COMBOS
             for r in range(100 if n < 3000 else 50)]
    studies.run(job, jobs, 'pj_scaled', A.processes, every=500)
