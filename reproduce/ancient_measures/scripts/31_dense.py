"""DENSE, NARROW RECORDS (copy-less), THE LEVEL: records whose bulk lies within about 1.6 octaves with tens of objects per 2 %, like the
ring and rib ingots (simulate 'NL:', without a system), smooth or with tight piles, a tail of heavier piles; 100-3000 objects, every
record as drawn; 200 records a cell, 199 copies; this test and, with --variant 'pattern jitter', pattern jitter on the same records.
Where a record is one run at pattern jitter's 2 % linkage, pattern jitter cannot move it.  Power on these families is measured by
33_power_families (simulate.with_system, the one power design of every family): POWER_CELLS is empty.
-> results/dense.json (dense_pattern_jitter.json)"""
from _common import *

SIZES_ = [100, 300, 900, 3000]; BG = ['smooth', 'piles']
LEVEL_CELLS = ['NL:%s@%d' % (b, n) for n in SIZES_ for b in BG]
POWER_CELLS = []                                                  # power on these families: 33_power_families (the one design for every family)


def job(j):
    cell, rep, k = j; x, tr = simulate.record(cell, rep)
    return dict(job=j, truth=float(tr.get('unit', 0.0)), steps=draw_row(x, A.cfg, A.B, simulate.seed('D/dense', cell, rep), k, max_systems=1))


if __name__ == '__main__':
    A = args(__doc__, B=199, reps=100, level_reps=200)
    jobs = [[c, FIRST + r, 0] for r in range(A.level_reps) for c in LEVEL_CELLS] + [[c, FIRST + r, 0] for r in range(A.reps) for c in POWER_CELLS]
    rows = studies.run(job, jobs, out_name('dense', A), A.processes, every=200)
    from symmetros import analysis
    T = {}
    for r in rows:
        s = r['steps'][0]; t = T.setdefault(r['job'][0], [0, 0]); t[1] += 1
        t[0] += bool(s['p'] <= .05 and (not r['truth'] or (s.get('unit') and analysis.same_family(r['truth'], s['unit'], .03, A.cfg))))
    for c in LEVEL_CELLS + POWER_CELLS:
        if c in T: print('%-26s %3d of %3d' % (c, *T[c]))
