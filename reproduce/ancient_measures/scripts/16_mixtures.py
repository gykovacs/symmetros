"""MIXTURES OF REAL RECORDS: the further-system step on real objects with a known composition.  A mixture is 150 objects of each of
two records, drawn at random (data.mixture).  Every pair of declared.MIXED (records of different standards: two systems; a pair whose
units alone are one lattice within 3 % is listed as commensurable) and the pairs of declared.MIXED_SAME (one standard: one system
expected, so a further reading there is false), --reps draws each.  The lattice of each parent is the unit the test reads on the parent
alone (results/read.json).  The first system by --B copies (default 1999), the further step by --B_further copies (default 1999) of --moves checked moves.
-> results/mixtures.json"""
from _common import *
from dataclasses import replace
from itertools import combinations
PAIRS = [p for p in combinations(declared.MIXED, 2) if p not in declared.MIXED_EXCLUDE] + list(declared.MIXED_SAME)


def job(j):
    a, b, rep, k = j; x = data.mixture(a, b, rep)
    return dict(job=j, n=len(x), steps=draw_row(x, replace(A.cfg, moves=A.moves), A.B, simulate.seed('D/mixtures', a + '+' + b, rep), k, B_further=A.B_further))


if __name__ == '__main__':
    A = args(__doc__, B=1999, B_further=1999, moves=200, reps=6); pairs = PAIRS[:1] + PAIRS[-1:] if A.quick else PAIRS
    if A.quick: A.moves = 3
    rows = studies.run(job, [[a, b, FIRST + r, k] for r in range(A.reps) for a, b in pairs for k in range(A.draws)], out_name('mixtures', A), A.processes, every=10, key=lambda r: r['job'])
    U = {r['job'][0]: r['steps'][0]['unit'] for r in (studies.load(out_name('read', A)) or studies.load('read') or []) if r['steps'][0]['p'] <= .05}     # each parent's unit, read alone
    LVA = np.r_[symmetros.lines.log_lines(A.cfg.lineset), -symmetros.lines.log_lines(A.cfg.lineset), 0.0]; dist = lambda u, v: float(np.min(np.abs(np.log(v/u) - LVA))) if u == u and v == v and u > 0 and v > 0 else 9.0
    fam = lambda u, v: u == u and v == v and u > 0 and v > 0 and analysis.same_family(u, v, .03, A.cfg); T = {}
    for r in rows:
        a, b = r['job'][:2]; st = r['steps']; ua, ub = U.get(a, float('nan')), U.get(b, float('nan')); same = (a, b) in declared.MIXED_SAME
        kind = 'one standard' if same else 'commensurable' if fam(ua, ub) else 'two standards'
        t = T.setdefault((kind, a, b), dict(mixtures=0, first=0, first_a=0, first_b=0, step_run=0, second=0, other=0, first_again=0, neither=0)); t['mixtures'] += 1
        if st[0]['p'] > .05: continue
        u = st[0]['unit']; t['first'] += 1; ia, ib = fam(ua, u), fam(ub, u); t['first_a'] += ia; t['first_b'] += ib and not ia
        if len(st) < 2: continue
        t['step_run'] += 1
        if st[1]['p'] > .05: continue
        t['second'] += 1; v = st[1]['unit']; o = ub if ia else ua if ib else float('nan')
        if not same and fam(o, v) and dist(o, v) <= dist(u, v): t['other'] += 1          # the other parent's lattice, and nearer to it than to the first reading's
        elif fam(u, v) or fam(ua, v) or fam(ub, v): t['first_again'] += 1
        else: t['neither'] += 1
    for kind in ('two standards', 'commensurable', 'one standard'):
        S = dict(mixtures=0, first=0, step_run=0, second=0, other=0, first_again=0, neither=0)
        for (kd, a, b), t in sorted(T.items()):
            if kd != kind: continue
            print('%-14s %-13s + %-13s' % (kind, a, b), t)
            for q in S: S[q] += t[q]
        if S['mixtures']: print('%-14s all' % kind, S)
