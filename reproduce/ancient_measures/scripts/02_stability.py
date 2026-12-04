"""STABILITY OF THE READINGS: the first system of each record with the null's bins at 1 % and 4 %, and at the record's own width (chosen
by the least mismatch), 999 copies.  -> results/stability.json"""
from _common import *
FORMS = ['bins 1 %', 'bins 4 %', 'own width']


def job(j): form, name, k = j; return dict(job=j, steps=draw_row(data.load(name), VARIANTS[form], A.B, seed_of(name, 0), k, max_systems=1))


if __name__ == '__main__':
    A = args(__doc__, B=1999); names = sorted(STUDIED[:2] if A.quick else STUDIED, key=lambda n: len(data.load(n)))
    rows = studies.run(job, [[f, n, k] for k in range(A.draws) for n in names for f in FORMS], out_name('stability', A), A.processes, every=20)
    for (form, name), D in sorted(by_record(rows).items()):
        r = reading(D, VARIANTS[form], max_systems=1); s = r['systems'][0] if r['systems'] else None
        print('%-10s %-18s' % (form, name), 'p %.3f (%d/%d) unit %.4g' % (s['p'], s['votes'], s['draws'], s['unit']) if s else 'not read, p %.3f' % r['stopped']['p'])
