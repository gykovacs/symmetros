"""THE TESTS TOLD THE UNIT: the jitter test and Kendall's test as their authors use them, with an expected unit, beside this test given
the same unit.  The quantogram tests were designed to check an expected unit: the masses analysed and the quanta searched are chosen
around it (Lago, Cardarelli & Ialongo 2024: masses of 7-200 g, quanta of 2-24 g, for units of 8-10 g).  Here every test is told a unit
u and that practice is transposed to it: masses within 7/8.33 to 200/8.33 units (the 7-200 g of Ialongo et al. 2021 for units of
8-10 g) and, as Lago, Cardarelli & Ialongo (2024, sec. 2.3) recommend for a test of significance, quanta from 0.5 to 1.5 times u in steps
of 0.2 % of u; this test searches the units within 2 % of u only (as level 3 of 07_levels, with the general line set).
  records with one planted system (every family of the power design, 33_power_families, at 300 objects, a fifth at 1 % scatter and a
  tenth at 3 %; as drawn): u is the planted unit;
  records without a system (the twelve level families at 300 objects, as drawn): u is drawn at random, log-uniform in 6-40, as an expected unit
  that is not there.
100 records a cell, 199 copies or iterations.  -> results/told.json"""
from _common import *
from dataclasses import replace
from symmetros import baselines as bl
import importlib
_F = importlib.import_module('33_power_families'); LEVEL = ['%s@300' % f for f in _F.FAMILIES]
POWER = ['S:%s:%s@300' % (f, c) for f in _F.FAMILIES for c in ('0.2:0.01', '0.1:0.03')]; REF = 8.33      # the power design of the paper, as drawn


def job(j):
    cell, rep, _ = j; x, tr = record(cell, rep, A.cfg); s = simulate.seed('D/told', cell, rep); u = float(tr.get('unit', 0.0))
    if not u > 0: u = float(np.exp(np.random.default_rng(s).uniform(np.log(6.0), np.log(40.0))))        # no system: an expected unit that is not there
    k = u/REF; xa = x[(x >= 7.0*k) & (x <= 200.0*k)]; Q = bl.grid(0.5*u, 1.5*u, 0.002*u);      # Lago et al. 2024, sec. 2.3: for a significance test, quanta of 0.5-1.5 times the tested value (5-15 g for 10 g), step 0.02 g for 10 g
    out = dict(job=j, unit=u, n=len(x), n_analysed=len(xa))
    out['this test'] = float(symmetros.test(x, replace(A.cfg, units=(u/1.02, u*1.02)), B=A.B, seed=s).p)
    if len(xa) >= 10:
        for t, f in (('kendall', bl.kendall), ('cqa', bl.cqa)): r = f(xa, Q, A.B, s); out[t] = float(r['p']); out[t + '_q'] = float(r['q'])      # the quantum at the highest peak: power counts only readings on the planted lattice
    return out


if __name__ == '__main__':
    A = args(__doc__, B=199, reps=100); cells = (LEVEL[:1] + POWER[:1]) if A.quick else LEVEL + POWER
    rows = studies.run(job, [[c, FIRST + r, 0] for c in cells for r in range(4 if A.quick else A.reps)], out_name('told', A), A.processes, every=100)
    print('%-28s %7s %10s %10s %12s' % ('read at .05, told the unit', 'records', 'this test', 'Kendall', 'jitter test'))
    for c in cells:
        R = [r for r in rows if r['job'][0] == c]; q = lambda t: '%d/%d' % (sum(r[t] <= .05 for r in R if t in r), sum(t in r for r in R))
        print('%-28s %7d %10s %10s %12s' % (c, len(R), q('this test'), q('kendall'), q('cqa')))
