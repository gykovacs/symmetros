"""THE CONDITION OF USE OF THE WRITTEN VALUES: the method works on the values as written.  Values that are small whole numbers of the
written step lie on the lattice of that step, and the test reads it.  Where does that begin?  Records without a system (a smooth
lognormal record of 300 objects, log-sd 0.6-1.2) scaled so that its median is M written steps and then written to whole steps, for
M = 3 ... 1000; and the recording families of simulate.gate (multiples of ten, whole units, one decimal, mixed precision, whole units
over a decade).  200 records each, 199 copies.  -> results/written.json"""
from _common import *
MEDIANS = [3, 5, 10, 20, 50, 100, 300, 1000]; GATE = ['round', 'g1', 'tz', 'mix', 'flat_ties@300']


def record(cell, rep):
    if cell in GATE: x = simulate.gate(cell, rep); return np.sort(x[0] if isinstance(x, tuple) else x)
    M = float(cell.split('=')[1]); rng = np.random.default_rng([1515, int(M), rep]); x = np.exp(rng.normal(0, rng.uniform(.6, 1.2), 300)); x = np.round(x/np.median(x)*M); return np.sort(x[x > .5])


def job(j): cell, rep, k = j; x = record(cell, rep); return dict(job=j, n=len(x), distinct=int(len(np.unique(x))), steps=draw_row(x, A.cfg, A.B, simulate.seed('D/written', cell, rep), k, max_systems=1))


if __name__ == '__main__':
    A = args(__doc__, B=199, reps=200); cells = ['median=%d' % m for m in MEDIANS] + GATE
    if A.quick: cells = ['median=10', 'tz']
    rows = studies.run(job, [[c, FIRST + r, k] for r in range(A.reps) for c in cells for k in range(A.draws)], out_name('written', A), A.processes, every=200); T = {}
    for r in rows: t = T.setdefault(r['job'][0], [0, 0, 0]); t[0] += 1; t[1] += r['steps'][0]['p'] <= .05; t[2] += r['distinct']/r['n']
    for c in cells:
        if c in T: print('%-16s records %3d   read %3d (%.3f)   distinct values per object %.2f' % (c, T[c][0], T[c][1], T[c][1]/T[c][0], T[c][2]/T[c][0]))
