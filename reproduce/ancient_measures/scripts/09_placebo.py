"""PLACEBO LINES: is a record special among its copies in ways that have nothing to do with a unit system?  The same test with 20
placebo line sets (symmetros.lines.placebo: as many lines as the true set over the same range, at random gaps, no simple ratios) on
each of the 21 records (999 copies) and on records without a system (60 a family, 199 copies, 5 placebo sets).  The copies are the
same for every line set.  The placebo sets rank a row much alike (they share the statistic's background term), so the count of
rejecting sets is one event, not several: the summary is p_mean, the share of the copies whose mean rank over the placebo sets is at
least the record's (the part of the record's standing that any line set would give it).  -> results/placebo.json"""
from _common import *
from dataclasses import replace
from symmetros import inference, profile
FAMS = ['a:RC@900', 'a:hf@900', 'a:mixed@3000', 'a:L6@300']


def job(j):
    real = j[0] == 'real'; x = data.load(j[1]) if real else simulate.record(j[1], j[2])[0]; s = seed_of(j[1], 0) if real else simulate.seed('D/placebo', j[1], j[2])
    y, C, info = inference.draw(x, A.cfg, A.B if real else A.B_sim, s); Y = np.vstack([y[None, :], C]); sc = lambda ls: profile.score(Y, replace(A.cfg, lineset=ls))
    P = [sc('placebo:%d' % k) for k in range(A.sets if real else A.sets_sim)]; R = np.mean([np.argsort(np.argsort(q[1])) for q in P], axis=0)
    return dict(job=j, p_true=float(sc(A.cfg.lineset)[0]), p_placebo=[float(q[0]) for q in P], p_mean=float(np.mean(R >= R[0] - 1e-9)))


if __name__ == '__main__':
    A = args(__doc__, B=1999, B_sim=199, reps=60, sets=20, sets_sim=5)
    if A.quick: A.sets, A.sets_sim = 3, 2
    jobs = [['real', n, 0] for n in sorted(STUDIED[:3] if A.quick else STUDIED, key=lambda n: len(data.load(n)))] + [['sim', f, FIRST + r] for f in (FAMS[-1:] if A.quick else FAMS) for r in range(A.reps)]
    rows = studies.run(job, jobs, out_name('placebo', A), A.processes, every=20)
    for r in rows:
        if r['job'][0] == 'real': print('%-18s true lines p %.3f   over the placebo sets p %.3f   (sets rejecting %d of %d)' % (r['job'][1], r['p_true'], r['p_mean'], sum(p <= .05 for p in r['p_placebo']), len(r['p_placebo'])))
    for f in FAMS:
        P = [p for r in rows if r['job'][1] == f for p in r['p_placebo']]
        M = [r['p_mean'] for r in rows if r['job'][1] == f]
        if P: print('%-18s over the placebo sets p <= .05 in %d of %d records   (placebo rejections %d of %d)' % (f, sum(m <= .05 for m in M), len(M), sum(p <= .05 for p in P), len(P)))
