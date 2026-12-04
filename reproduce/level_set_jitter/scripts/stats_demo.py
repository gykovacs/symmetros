"""ANY STATISTIC (Theorem 1), demonstrated: one set of copies per record (the declared null, 199 copies), several statistics of the
count profile scored on it (every row's objects spread evenly in their bins first):
  declared     the declared statistic (profile.score: the alignment profile integrated over the tolerance, the units mixed)
  known        the windowed count at a known unit (+-2 %; Proposition "The windowed count"): the planted unit, or for records without a
               system a unit fixed by the record's smallest value (2.3 times it; the smallest value is held, so every copy shares it)
  searched     the largest windowed count (+-2 %) over the declared unit grid
  cosine       Kendall's cosine quantogram on the values, its largest value over the blind quantum window
Three kinds of record: 'copy' (the record replaced by one of its own copies: H0 holds exactly, every statistic at 5 %), 'level' (generated
records without a system, as drawn), 'power' (a planted system).  200 records a cell.
    python stats_demo.py [--processes N]      -> ../results/stats_demo.json (partial results as they arrive)"""
import os, sys, argparse
HERE = os.path.dirname(os.path.abspath(__file__)); os.environ.setdefault('SYMMETROS_RESULTS', os.path.join(HERE, '..', 'results'))
import numpy as np
from symmetros import Config, simulate, studies, inference, null, profile, baselines
from symmetros.lines import log_lines

CFG = Config(); B = 199; W = 0.02; LINES = np.sort(log_lines('core'))
LEVEL = ['a:L6@300', 'L1@300', 'D:humps:0:0.02@300', 'NL:smooth@900']
POWER = ['S:a:L6:0.2:0.01@300', 'S:NL:smooth:0.2:0.01@900']
RECORDS = 200


def counts(Y, logu):
    """the number of objects of every row within W of a line of the unit exp(logu)"""
    d = Y - logu; k = np.clip(np.searchsorted(LINES, d), 1, len(LINES) - 1)
    near = np.minimum(np.abs(d - LINES[k - 1]), np.abs(d - LINES[k])); return (near <= W).sum(1)


def stats(Y, known):
    lo = float(Y[0].min()); Ye = profile.even(Y, CFG.tau, lo - CFG.anchor*CFG.tau); out = {}
    out['declared'] = profile.score(Y, CFG)[1]
    out['known'] = counts(Ye, known).astype(float)
    qs, _ = profile.unit_grid(Ye, CFG); out['searched'] = np.max(np.stack([counts(Ye, q) for q in qs], 1), 1).astype(float)
    X = np.exp(Ye); Q = baselines.blind_grid(X[0]); out['cosine'] = baselines._phi_rows(np.ascontiguousarray(X), np.asarray(Q, float)).max(1)
    return {k: float((1 + np.sum(v[1:] >= v[0] - 1e-12))/len(v)) for k, v in out.items()}


def job(j):
    kind, cell, rep = j; x, truth = simulate.record(cell, rep); seed = simulate.seed('NP/stats', cell, rep); rng = np.random.default_rng(seed)
    y, C, _ = inference.draw(x, CFG, B, seed)
    if kind == 'copy': y = C[0]; C, _ = null.copies(y, CFG, B, rng)
    Y = np.vstack([y[None, :], C]); known = np.log(truth['unit']) if truth.get('unit') else float(y.min()) + np.log(2.3)
    return dict(job=j, p=stats(Y, known))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--processes', type=int, default=None); a = ap.parse_args()
    jobs = [[k, c, 40000 + r] for k, cells in (('copy', LEVEL), ('level', LEVEL), ('power', POWER)) for c in cells for r in range(RECORDS)]
    rows = studies.run(job, jobs, 'stats_demo', a.processes, every=100)
    for k, cells in (('copy', LEVEL), ('level', LEVEL), ('power', POWER)):
        for c in cells:
            P = [r['p'] for r in rows if r['job'][0] == k and r['job'][1] == c]
            print('%-6s %-26s ' % (k, c) + '  '.join('%s %.3f' % (s, np.mean([p[s] <= .05 for p in P])) for s in P[0]))
