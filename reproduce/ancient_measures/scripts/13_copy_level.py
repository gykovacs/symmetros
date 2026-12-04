"""LEVEL ON RECORDS THAT ARE COPIES (the check of exactness): every simulated record is first replaced by one of its own copies under
the null (one copy under the declared null) and then tested (199 copies).  A copy is a member of the null's class by
construction, so the test must reject 5 % of them, whatever the family: the families of 03_level (with symmetric piles: the copy
removes what the null does not hold) at 30 to 3000 objects, 400 records a cell at every size.  The copy is always drawn under the
declared null (_common.copied), so --variant 'pattern jitter' reads the same records.  -> results/copy_level.json"""
from _common import *
FAMILIES = ['L1', 'L2', 'L6', 'hf', 'H2r', 'R', 'RC', 'flatwide', 'flat_std', 'mixed']; SIZES = [30, 100, 300, 900, 3000]


def job(j):
    fam, rep, k = j; s = simulate.seed('D/copy_level', fam, rep); return dict(job=j, steps=draw_row(copied(fam, rep), A.cfg, A.B, s, k, max_systems=1))


if __name__ == '__main__':
    A = args(__doc__, B=199, reps=400); cells = ['%s@%d' % (f, n) for n in SIZES for f in FAMILIES]
    if A.quick: cells = ['L6@100', 'mixed@300']
    rows = studies.run(job, [[c, FIRST + r, k] for r in range(A.reps) for c in cells if r < A.reps for k in range(A.draws)], out_name('copy_level', A), A.processes, every=200); T = {}
    for r in rows: t = T.setdefault(r['job'][0], [0, 0]); t[0] += 1; t[1] += r['steps'][0]['p'] <= .05
    for c in cells:
        if c in T: print('%-14s records %3d   read %3d (%.3f)' % (c, T[c][0], T[c][1], T[c][1]/T[c][0]))
    print('all            records %d   read %d (%.3f)' % (sum(t[0] for t in T.values()), sum(t[1] for t in T.values()), sum(t[1] for t in T.values())/max(sum(t[0] for t in T.values()), 1)))
