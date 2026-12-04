"""THE POWER DESIGN OF THE PAPER (Fig. 5b, Supplementary Fig. S4: the full grid): every level family of Fig. 5a (the ten families, one-sided where
they have piles or humps, and the two dense families with their tails), as drawn, with one system planted (simulate.with_system,
'S:<family>:<share>:<scatter>'): a fifth or a tenth of the objects, 1 or 3 % scatter, on the Ur denominations with their frequencies,
the unit in the record's bulk; 30-3000 objects (the dense families from 100), 100 records a cell (50 at 3000), 199 copies; this test
and, with --variant 'pattern jitter', pattern jitter on the same records.  Nothing is replaced by a copy.  A detection counts at the
planted lattice.  -> results/power_families.json (power_families_pattern_jitter.json)"""
from _common import *

FAMILIES = ['flat_std', 'flatwide', 'L1', 'a:L2', 'a:L6', 'a:H2r', 'a:hf', 'a:mixed', 'a:R', 'a:RC', 'NL:smooth', 'NL:piles']
COMBOS = [('0.2', '0.01'), ('0.2', '0.03'), ('0.1', '0.01'), ('0.1', '0.03')]
SIZES_ = [30, 100, 300, 900, 3000]
CELLS = ['S:%s:%s:%s@%d' % (f, w, sg, n) for n in SIZES_ for f in FAMILIES for w, sg in COMBOS if not (f.startswith('NL:') and n < 100)]
REPS = lambda c, reps: reps//2 if c.endswith('@3000') else reps


def job(j):
    cell, rep, k = j; x, tr = simulate.record(cell, rep); u = float(tr.get('unit', 0.0))
    return dict(job=j, truth=u, steps=draw_row(x, A.cfg, A.B, simulate.seed('D/power_families', cell, rep), k, max_systems=1))


if __name__ == '__main__':
    A = args(__doc__, B=199, reps=100)
    jobs = [[c, FIRST + r, 0] for c in CELLS for r in range(REPS(c, A.reps))]
    jobs.sort(key=lambda j: int(j[0].split('@')[1]))                    # small records first: partial results cover every family early
    rows = studies.run(job, jobs, out_name('power_families', A), A.processes, every=500)
    from symmetros import analysis
    T = {}
    for r in rows:
        s = r['steps'][0]; t = T.setdefault(r['job'][0], [0, 0]); t[1] += 1
        t[0] += bool(s['p'] <= .05 and s.get('unit') and analysis.same_family(r['truth'], s['unit'], .03, A.cfg))
    for c in CELLS:
        if c in T: print('%-34s %3d of %3d' % (c, *T[c]))
