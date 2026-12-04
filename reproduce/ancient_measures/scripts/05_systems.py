"""A FURTHER SYSTEM: records with two planted systems (is the second found?) and with one (is a second falsely read?): one system on
humps, one sharp system on a smooth background, one among free tight piles (the hard case), one of 3 % scatter, one weak (10 %; its
first p is often near .05), and ONE standard kept at two places 2 % and 5 % apart (TS: the stated limit: two versions of a standard
further apart than the first reading's tolerance are two lattices, and the step reads them).  Every count is conditional on the
first test reading; a second reading is split into the other planted system, the first lattice again, neither.  The first system by 199 copies,
the further step by --B_further copies (default 199) of --moves checked moves (default 200; the step is exact for any number, more moves give more power).
-> results/systems.json"""
from _common import *
from dataclasses import replace
ONE = ['c:D:humps:0.2:0.02@300', 'D:flat:0.2:0.01@300', 'c:SP@300', 'D:flat:0.2:0.03@300', 'D:flat:0.1:0.01@300', 'TS2@300', 'TS5@300']   # ('c:': the system planted on a humped or piled background that was first replaced by a copy, _common.on_copy)    # (the first three run first)


def job(j):
    fam, rep, k = j; x, tr = record(fam, rep, A.cfg)
    return dict(job=j, truth=[float(tr.get('unit', 0.0)), float(tr.get('u2', 0.0))], steps=draw_row(x, replace(A.cfg, moves=A.moves), A.B, simulate.seed('D/systems', fam, rep), k, B_further=A.B_further))


if __name__ == '__main__':
    A = args(__doc__, B=199, B_further=199, moves=200, reps=60)
    if A.quick: A.moves = 3
    rows = studies.run(job, [[f, FIRST + r, k] for fs in (['two'] + ONE[:3], ONE[3:]) for r in range(A.reps) for f in fs for k in range(A.draws)], out_name('systems', A), A.processes, every=20)
    truth = {tuple(r['job'][:2]): r['truth'] for r in rows}; T = {}; LVA = np.r_[symmetros.lines.log_lines(A.cfg.lineset), -symmetros.lines.log_lines(A.cfg.lineset), 0.0]
    dist = lambda u, t: float(np.min(np.abs(np.log(u/t) - LVA))) if t > 0 and u == u and u > 0 else 9.0
    for (c, rep), D in by_record(rows).items():
        st = D[0]; t1, t2 = truth[(c, rep)]; t = T.setdefault(c, dict(records=0, first=0, first_in_family=0, step_run=0, moved=0.0, second=0, other=0, first_again=0, neither=0)); t['records'] += 1
        if st[0]['p'] > .05: continue
        t['first'] += 1; t['first_in_family'] += min(dist(st[0]['unit'], t1), dist(st[0]['unit'], t2)) < .03
        if len(st) < 2: continue
        t['step_run'] += 1; t['moved'] += st[0].get('further', {}).get('moved', 0.0)
        if st[1]['p'] > .05: continue
        t['second'] += 1; u = st[1]['unit']; o = (t2 if dist(st[0]['unit'], t1) <= dist(st[0]['unit'], t2) else t1) if t2 else 0.0
        if t2 and dist(u, o) < .03 and dist(u, o) <= dist(u, t1 + t2 - o): t['other'] += 1
        elif min(dist(u, t1), dist(u, t2)) < .03: t['first_again'] += 1
        else: t['neither'] += 1
    for c, t in T.items(): t['moved'] = round(t['moved']/max(t['step_run'], 1), 2); print('%-22s' % c, t)
    print('second units read on one-system records, as ratios to the planted unit:', sorted(round(D[0][1]['unit']/truth[(c, rep)][0], 3) for (c, rep), D in by_record(rows).items() if c != 'two' and len(D[0]) > 1 and D[0][0]['p'] <= .05 and D[0][1]['p'] <= .05))
