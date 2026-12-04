"""THE CALIBRATION OF THE UNIT INTERVALS (symmetros.unit.WIDEN): simulated records with one planted system, rescaled to a planted
unit of 8.3 and read by the declared test (199 copies); where a record is read at the planted lattice, its unit refined with the
interval (unit.interval): how often the 95 % resampling interval covers the planted unit, plain and widened by unit.WIDEN, and the
bias and spread of the estimate (6 cells, --reps records each).  The intervals of the records themselves: 27_unit_intervals.py.
-> results/unit_coverage.json"""
from _common import *
from symmetros import unit
CELLS = ['D:flat:0.2:0.01@300', 'D:flat:0.2:0.03@300', 'D:flat:0.4:0.02@300', 'D:flat:0.4:0.02@150', 'c:D:humps:0.2:0.02@300', 'D:flat:0.2:0.01@100']; REF = 8.3


def check(j):
    cell, rep, _ = j; x, tr = record(cell, rep, Config()); x = x*(REF/tr['unit']); r = symmetros.test(x, A.cfg, B=A.B_sim, seed=simulate.seed('D/units_check', cell, rep))
    out = dict(job=j, n=len(x), p=float(r.p), unit_read=float(r.unit))
    if r.p <= .05 and analysis.same_family(REF, r.unit, .03, A.cfg):
        u = unit.alias(r.unit, REF, A.cfg); e, lo, hi = unit.interval(x, u, A.cfg, seed=rep); _, lo1, hi1 = unit.interval(x, u, A.cfg, seed=rep, widen=1.0); out.update(unit=e, lo=lo, hi=hi, lo_plain=lo1, hi_plain=hi1)
    return out



if __name__ == '__main__':
    A = args(__doc__, B=999, B_sim=199, reps=120); cells = CELLS[:1] if A.quick else CELLS; reps = 6 if A.quick else A.reps
    rows = studies.run(check, [[c, FIRST + r, 0] for r in range(reps) for c in cells], out_name('unit_coverage', A), A.processes, every=100)
    print('%-26s %5s %5s %14s %14s %8s %8s' % ('cell', 'recs', 'read', 'covered, plain', 'covered, wide', 'bias %', 'sd %'))
    for c in cells:
        R = [r for r in rows if r['job'][0] == c]; E = [r for r in R if 'unit' in r]
        if E: e = np.array([np.log(r['unit']/REF) for r in E]); print('%-26s %5d %5d %14.3f %14.3f %8.2f %8.2f' % (c, len(R), len(E), np.mean([r['lo_plain'] <= REF <= r['hi_plain'] for r in E]),
                                                                                       np.mean([r['lo'] <= REF <= r['hi'] for r in E]), 100*e.mean(), 100*e.std()))
