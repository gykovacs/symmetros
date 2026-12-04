"""SENSITIVITY: one setting at a time changed from the declared form (the line set, the null's cells, the unit grid), the first system
of each record, 999 copies.  (The bin width: 02_stability.)  -> results/sensitivity.json"""
from _common import *
from dataclasses import replace
FORMS = {'lines marked only': dict(lineset='marked'), 'lines +5/6': dict(lineset='core56'), 'lines +5/6, 32, 64': dict(lineset='core56i'), 'lines full': dict(lineset='full'),
         'lines round': dict(lineset='round'), 'cells 1/4 octave': dict(grid_cell=.25), 'cells 1 octave': dict(grid_cell=1.0), 'no soft window': dict(soft=False),
         'unit grid 0.25 %': dict(unit_step=.0025), 'grid anchor 1/4 bin lower': dict(anchor=.25), 'grid anchor 1/2 bin lower': dict(anchor=.5),
         'grid anchor 3/4 bin lower': dict(anchor=.75)}


def job(j): form, name, k = j; return dict(job=j, steps=draw_row(data.load(name), replace(A.cfg, **FORMS[form]), A.B, seed_of(name, 0), k, max_systems=1))


if __name__ == '__main__':
    A = args(__doc__, B=1999); names = sorted(STUDIED[:2] if A.quick else STUDIED, key=lambda n: len(data.load(n)))
    rows = studies.run(job, [[f, n, k] for k in range(A.draws) for n in names for f in FORMS], out_name('sensitivity', A), A.processes, every=50)
    for (form, name), D in sorted(by_record(rows).items()):
        r = reading(D, replace(A.cfg, **FORMS[form]), max_systems=1); s = r['systems'][0] if r['systems'] else None
        print('%-20s %-18s' % (form, name), 'p %.3f (%d/%d) unit %.4g' % (s['p'], s['votes'], s['draws'], s['unit']) if s else 'not read, p %.3f' % r['stopped']['p'])
