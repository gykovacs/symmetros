"""RECORD SURROGATES: for every record of the declared set read in 01_read, 200 lattice-free and 200 hump surrogates of its values
(symmetros.surrogates: the record's own shape, no lattice), each tested at 199 copies; and, for Ur's hump surrogates, Kendall's test and
the jitter test on the field's analysis range (the numbers of the paper's opening figure).  -> results/surrogates.json"""
from _common import *
from symmetros import surrogates, null, inference, baselines as bl
import zlib


def surrogate(kind, name, k):
    y, C, info = inference.draw(data.load(name), A.cfg, 1, seed_of(name, 0)); rng = np.random.default_rng(zlib.crc32(('SURF/%s/%s/%d' % (kind, name, k)).encode())); return surrogates.KINDS[kind](y, rng), rng


def job(j):
    kind, name, k = j; z, rng = surrogate(kind, name, k); Cz, info = null.copies(z, A.cfg, A.B, rng); p, Z, U, kk = inference.score(np.vstack([z[None], Cz]), A.cfg); out = dict(job=j, p=float(p), unit=float(U[kk]))
    if name == 'ur' and kind == 'humps':
        x = bl.analysed(np.exp(z)); Q = bl.practice_grid('g'); s = simulate.seed('D/fig1', 'ur', k); out.update(kendall=float(bl.kendall(x, Q, A.B, s)['p']), cqa=float(bl.cqa(x, Q, A.B, s)['p']))
    return out


if __name__ == '__main__':
    A = args(__doc__, B=199, reps=200); R = by_record(studies.load(out_name('read', A)) or studies.load('read') or [])
    read = [n for (n,), D in R.items() if n in declared.DECLARED and reading(D, A.cfg)['systems']][:2 if A.quick else None]
    rows = studies.run(job, [[kd, n, k] for kd in ('flat', 'humps') for n in read for k in range(A.reps)], out_name('surrogates', A), A.processes, every=200)
    for n in read: print('%-18s' % n, '  '.join('%s: %d of %d rejected' % (kd, sum(r['p'] <= .05 for r in rows if r['job'][:2] == [kd, n]), sum(1 for r in rows if r['job'][:2] == [kd, n])) for kd in ('flat', 'humps')))
    U = [r for r in rows if 'kendall' in r]
    if U: print("Ur's hump surrogates (%d): rejected by Kendall's test %d, by the jitter test %d, by this test %d" % (len(U), sum(r['kendall'] <= .05 for r in U), sum(r['cqa'] <= .05 for r in U), sum(r['p'] <= .05 for r in U)))
