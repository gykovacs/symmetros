"""THE RECORDS: the systems of every record reported (declared, beside, constructed), at its declared seed: the first by 1999 copies,
a further one with the first pinned by 1999 copies of 200 checked moves each.  --systems 1: the first system only (pattern jitter, which
has no further step).  -> results/read.json (read_pattern_jitter.json with --variant 'pattern jitter')"""
from _common import *


def job(j): name, k = j; return dict(job=j, n=len(data.load(name)), steps=draw_row(data.load(name), A.cfg, A.B, seed_of(name, 0), k, max_systems=A.systems, B_further=A.B_further))


if __name__ == '__main__':
    A = args(__doc__, B=1999, B_further=1999, systems=2); A.draws = 1; names = sorted(ALL[:3] if A.quick else ALL, key=lambda n: len(data.load(n)))
    rows = studies.run(job, [[n, k] for k in range(A.draws) for n in names], out_name('read', A), A.processes, every=10)
    for (name,), D in by_record(rows).items():
        r = reading(D, A.cfg); print('%-18s' % name, ';  '.join('p %.3f (%d/%d) unit %.4g named %.4g' % (s['p'], s['votes'], s['draws'], s['unit'], s['named']) for s in r['systems']) or 'not read',
                                     '' if r['stopped'] is None else '| next p %.3f (%d/%d)' % (r['stopped']['p'], r['stopped']['votes'], r['stopped']['draws']))
