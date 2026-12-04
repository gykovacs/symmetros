"""THE QUANTOGRAM TESTS (symmetros.baselines) on the same records: all four blind on every mass, over each record's window of quanta
(baselines.blind_grid: practice's relation of quanta to masses, 2-24 g for 7-200 g, applied to the record's 5th and 95th percentiles),
each quantum's value standardised against the test's own copies at that quantum (baselines, STANDARDISED: the raw quantogram drifts to
the window's top; a highest value on the window's edge names no quantum, 'edge');
on the published records also Kendall's test and the jitter test in practice's own form (masses 7-200 g, quanta 2-24 g).  The 21
records (1999 iterations, every test blind), the level cells of 03_level at every size, the power cells of the paper's design (33_power_families) and the dense level cells (31_dense), every
record as drawn (199 iterations on every simulated record; 100 records a level or dense cell, 50 at 3000 objects, the power cells as
33_power_families).  Last, the kernel-replica test on the 21 dimensions of the Erechtheion against
Pakkanen's published result (2007).  -> results/baselines.json"""
from _common import *
from symmetros import baselines as bl
import importlib
_L = importlib.import_module('03_level'); LEVEL = ['%s%s@%d' % ('a:' if f in _L.PILED else '', f, n) for n in [300] + [m for m in _L.SIZES if m != 300] for f in _L.FAMILIES]     # every family at every size (300 first)
_D = importlib.import_module('31_dense'); DENSE = _D.LEVEL_CELLS + _D.POWER_CELLS
_F = importlib.import_module('33_power_families'); FAMPOWER = _F.CELLS      # THE POWER DESIGN (Fig. 5b, Fig. S4): every level family with a planted system, as drawn
_C = importlib.import_module('13_copy_level'); COPIED = ['k:%s@%d' % (f, n) for n in _C.SIZES for f in _C.FAMILIES]      # the level records replaced by a copy (13_copy_level)


def tests(x, uo, iters, s):
    Qb = bl.blind_grid(x); f = lambda r: dict(p=float(r['p']), q=float(r['q']), edge=bool(r['edge']))      # BLIND: every mass, the quanta of baselines.blind_grid, standardised
    ka, ca = f(bl.kendall(x, Qb, iters, s, standardised=True)), f(bl.cqa(x, Qb, iters, s, standardised=True))
    out = dict(kendall_all=ka, cqa_all=ca, broadbent=f(bl.broadbent(x, Qb, iters, s, standardised=True)), pakkanen=f(bl.pakkanen(x, Qb, iters, s, standardised=True)))
    if uo != 'sim':                                                      # practice's own form on the published records: masses 7-200 g, quanta 2-24 g
        Q = bl.practice_grid(uo); xa = bl.analysed(x, uo); out.update(kendall=f(bl.kendall(xa, Q, iters, s)), cqa=f(bl.cqa(xa, Q, iters, s)))
    return out


def job(j):
    if j[0] == 'real': x = data.load(j[1]); return dict(job=j, **tests(x, data.meta(j[1])['unit'], A.iters, 1))
    x, tr = record(j[1], j[2], A.cfg); return dict(job=j, truth=float(tr.get('unit', 0.0)), **tests(x, 'sim', A.iters_sim, simulate.seed('D/baselines', j[1], j[2])))


if __name__ == '__main__':
    A = args(__doc__, iters=1999, iters_sim=199, reps=100, copied_reps=400); cells = (LEVEL[:1] + FAMPOWER[:1]) if A.quick else LEVEL + DENSE + FAMPOWER      # (not the records replaced by a copy: the level and power studies are on the families as drawn; the copies are this test's exactness check only, 13_copy_level)
    A.iters, A.iters_sim = (19, 19) if A.quick else (A.iters, A.iters_sim)
    rows = studies.run(job, [['real', n, 0] for n in (STUDIED[:3] if A.quick else STUDIED)] + [['sim', c, FIRST + r] for c in cells for r in range(A.copied_reps if c in COPIED else _F.REPS(c, A.reps) if c in FAMPOWER else A.reps if c in DENSE else A.reps//2 if c.endswith('@3000') else A.reps)], out_name('baselines', A), A.processes, every=100)
    K = ['kendall', 'cqa', 'kendall_all', 'cqa_all', 'broadbent', 'pakkanen']; print('%-26s' % 'rejections at .05', *['%12s' % k for k in K])
    for c in ['real'] + cells:
        R = [r for r in rows if r['job'][0 if c == 'real' else 1] == c]; print('%-26s' % ('%s (%d)' % (c, len(R))), *['%12s' % (sum(r[k]['p'] <= .05 for r in R if k in r) if any(k in r for r in R) else '-') for k in K])
    if not A.quick:                                                    # the kernel-replica test against its author's published result
        x = data.load('erechtheion')/100.0; Q = bl.grid(0.05, 0.60, 0.001); ph = bl.phi(x, Q); pk = sorted(((float(ph[i]), float(Q[i])) for i in range(1, len(Q) - 1) if ph[i] > ph[i - 1] and ph[i] > ph[i + 1]), reverse=True)[:2]
        r = bl.pakkanen(x, bl.grid(0.10, 0.40, 0.001), A.iters, 1)
        studies.save(out_name('baselines_erechtheion', A), [dict(job=['erechtheion'], peak=pk[0][0], at=pk[0][1], second=pk[1][0], second_at=pk[1][1], p=r['p'], published=dict(peak=3.70, at=0.162, second_at=0.325, p=0.015))])
        print('Erechtheion, 21 dimensions (m): highest peak %.2f at %.3f m, second %.2f at %.3f m, p %.3f   (Pakkanen 2007: 3.70 at 0.162 m, second at 0.325 m, 1.5 %%)' % (pk[0][0], pk[0][1], pk[1][0], pk[1][1], r['p']))

