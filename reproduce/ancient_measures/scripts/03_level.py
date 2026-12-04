"""LEVEL: records without a unit system (every component placed independently), ten families at 30 to 3000 objects, 400 records a cell
(every size), 199 copies each.  The free piles and humps are one-sided (simulate 'a:' families): generated piles that are
symmetric bells are the most symmetric members of their class and are over-read (--shape bell: those, the stress test, -> results/level_bell.json; --shape ragged: piles of several sub-piles;
--only 'L6@900;mixed@900': those cells only).
-> results/level.json   (--variant: another form, e.g. 'pattern jitter', on the same records and seeds)"""
from _common import *
FAMILIES = ['L1', 'L2', 'L6', 'hf', 'H2r', 'R', 'RC', 'flatwide', 'flat_std', 'mixed']; SIZES = [30, 100, 300, 900, 3000]
PILED = ['L2', 'L6', 'hf', 'H2r', 'R', 'RC', 'mixed']                    # the families with free piles or humps


def job(j): fam, rep, k = j; x, tr = simulate.record(fam, rep); return dict(job=j, steps=draw_row(x, A.cfg, A.B, simulate.seed('D/level', fam, rep), k, max_systems=1))


if __name__ == '__main__':
    A = args(__doc__, B=199, reps=400, shape='one-sided', only=''); one = A.shape != 'bell'; pre = {'one-sided': 'a:', 'ragged': 'r:', 'bell': ''}[A.shape]
    cells = ['%s%s@%d' % (pre if f in PILED else '', f, n) for n in SIZES for f in FAMILIES if not A.only or '%s@%d' % (f, n) in A.only.split(';')]
    if A.quick: cells = [c for c in cells if c.endswith(('L6@100', 'mixed@300'))]
    jobs = [[c, FIRST + r, k] for c in cells for r in range(A.reps) for k in range(A.draws)]
    rows = studies.run(job, jobs, out_name({'one-sided': 'level', 'bell': 'level_bell', 'ragged': 'level_ragged'}[A.shape], A), A.processes, every=200); T = {}
    for (c, rep), D in by_record(rows).items():
        if len(D) == A.draws: t = T.setdefault(c, [0, 0, 0]); t[0] += 1; t[1] += bool(reading(D, A.cfg, max_systems=1)['systems']); t[2] += D[0][0]['p'] <= .05
    for c in cells:
        if c in T: print('%-14s records %3d   read %3d (%.3f)   at a single draw %3d' % (c, T[c][0], T[c][1], T[c][1]/T[c][0], T[c][2]))
