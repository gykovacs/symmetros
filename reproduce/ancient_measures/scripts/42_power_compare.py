"""THE POWER GRID OF EVERY TEST: per power cell (33_power_families: one system planted by simulate.with_system), the share of records
each test reads at the planted lattice (within 3 % of a line of the planted unit), counted on the records every test has read; a test's
cell is marked (level_over) when that test's level on the system-free family of the same size as drawn (Fig. 5a) is above the binomial
97.5 % bound, its level counted on ALL the level records that test has read in that cell (this test and pattern jitter: 400 a cell,
200 for the dense families; the quantogram tests: the records of results/baselines.json) and the bound taken at that number; every
record as drawn, nothing replaced by a copy.  The paper's power comparisons at 1 % and 3 % scatter (section 4.1, S3.3) and the
Conclusions.  Each power cell also carries its CHANCE of agreement: the share of quanta drawn log-uniform over a record's window
(baselines.blind_grid) that lie on the planted lattice within the same 3 % (20 records a cell, 200 quanta each), the power a test would
show by reading every record at a random quantum.  Reads results/level, power_families, dense (both
nulls), baselines (every test on every mass). -> results/power_compare.json"""
import json
from _common import *
from symmetros import analysis
CFG = Config()
GRID_TESTS = [('this', None), ('pj', None), ('Kendall', 'kendall_all'), ('jitter', 'cqa_all'), ('uniform', 'broadbent'), ('kernel', 'pakkanen')]
P = {t: {} for t, _ in GRID_TESTS}
def on_lattice(truth, unit):
    return not truth or truth <= 0 or (unit is not None and unit > 0 and analysis.same_family(truth, unit, .03, CFG))
def put(test, cell, rep, p, ok=True): P[test].setdefault(cell, {})[rep] = (p, ok)
rd = lambda f: studies.load(f)
for f, pre in (('level', ''), ('power_families', ''), ('dense', '')):
    for r in rd(f): put('this', pre + r['job'][0], r['job'][1], r['steps'][0]['p'], on_lattice(r.get('truth', 0), r['steps'][0].get('unit')))
    for r in rd(f + '_pattern_jitter'): put('pj', pre + r['job'][0], r['job'][1], r['steps'][0]['p'], on_lattice(r.get('truth', 0), r['steps'][0].get('unit')))
for r in rd('baselines'):
    if r['job'][0] == 'sim':
        for t, key in GRID_TESTS[2:]: put(t, r['job'][1], r['job'][2], r[key]['p'], on_lattice(r.get('truth', 0), None if r[key].get('edge') else r[key].get('q')))      # an edge maximum names no quantum
R = {t: {} for t, _ in GRID_TESTS}                                       # the power cells: every test on the records every test has read
for c in {c for t in P for c in P[t]}:
    have = [t for t in P if c in P[t]]
    if len(have) < len(P): continue
    reps = set.intersection(*[set(P[t][c]) for t in have])
    for t in have: R[t][c] = (sum(P[t][c][r][0] <= .05 and P[t][c][r][1] for r in reps), len(reps))
F = {t: {c: (sum(p <= .05 and ok for p, ok in P[t][c].values()), len(P[t][c])) for c in P[t]} for t in P}     # the level: every record a test has read in a cell
bound = lambda n: .05 + 1.96*np.sqrt(.05*.95/n); over = lambda t, c: c in F[t] and F[t][c][0]/F[t][c][1] > bound(F[t][c][1])
import importlib, zlib
from symmetros import baselines as bl
_F = importlib.import_module('33_power_families')
def chance(c, reps=20, k=200):
    """the share of random quanta in the records' windows that lie on the planted lattice (within 3 %)"""
    hit = []
    for r in range(reps):
        x, tr = record(c, FIRST + r, CFG); u = float(tr.get('unit', 0.0)); Q = bl.blind_grid(x)
        rng = np.random.default_rng(zlib.crc32(('chance/%s/%d' % (c, r)).encode())); v = np.exp(rng.uniform(np.log(Q[0]), np.log(Q[-1]), k))
        hit += [analysis.same_family(u, float(q), .03, CFG) for q in v]
    return round(float(np.mean(hit)), 4)
OUT = {}
for f in _F.FAMILIES:                                                    # the level cell that decides power: the same family as drawn (Fig. 5a)
    for w, sg in _F.COMBOS:
        for n in _F.SIZES_:
            c = 'S:%s:%s:%s@%d' % (f, w, sg, n)
            if c not in _F.CELLS: continue
            OUT[c] = {t: (None if c not in R[t] else dict(read=R[t][c][0], records=R[t][c][1], share=round(R[t][c][0]/R[t][c][1], 4), level_over=bool(over(t, '%s@%d' % (f, n))),
                                                                      level_read=F[t].get('%s@%d' % (f, n), (None, None))[0], level_records=F[t].get('%s@%d' % (f, n), (None, None))[1]))
                      for t, _ in GRID_TESTS}
            OUT[c]['chance'] = chance(c)
            print(c, 'chance %.2f' % OUT[c]['chance'], ' '.join('%s=%s' % (t, '-' if v is None else '%3.0f%s' % (100*v['share'], '*' if v['level_over'] else ' ')) for t, v in OUT[c].items() if t != 'chance'))
json.dump(OUT, open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'results', 'power_compare.json'), 'w'), indent=1)
