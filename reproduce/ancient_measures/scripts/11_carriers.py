"""WHICH LINES CARRY EACH READING: for every record read in 01_read, at its first seed, the excess per line of the unit found (objects
within the reading's tolerance of the line minus what the record's own density gives there).  -> results/carriers.json"""
from _common import *
from symmetros import lines


def job(j):
    name = j[0]; cfg = A.cfg; x = data.load(name); r = symmetros.test(x, cfg, B=A.B, seed=seed_of(name, 0), keep=True); y = np.sort(r.latent); w, _ = systems.tolerance(y, r.unit, cfg)
    G = cfg.grid_cell*np.log(2.0); rows = []
    for l in lines.SETS[cfg.lineset]:
        c = np.log(r.unit) + np.log(l)
        if not (y[0] - w < c < y[-1] + w): continue
        N = int(((y >= c - w) & (y <= c + w)).sum()); E = 2*w*((y >= c - G/2) & (y <= c + G/2)).sum()/G; rows.append((float(l), N, float(E)))
    ex = np.array([N - E for l, N, E in rows]); pos = np.clip(ex, 0, None); o = np.argsort(-pos); cum = np.cumsum(pos[o])/max(pos.sum(), 1e-9)
    return dict(job=j, unit=float(r.unit), tolerance=float(w), lines_in_range=len(rows), lines_with_excess=int((ex > 0).sum()), lines_for_80pc=int(np.searchsorted(cum, .8) + 1),
                top=[(rows[i][0], rows[i][1], round(rows[i][2], 1)) for i in o[:6]], top_share=float(pos[o[0]]/max(pos.sum(), 1e-9)))


if __name__ == '__main__':
    A = args(__doc__, B=1999); R = by_record(studies.load(out_name('read', A)) or studies.load('read') or []); read = [n for (n,), D in R.items() if n not in declared.CONSTRUCTED and reading(D, A.cfg)['systems']]
    for r in studies.run(job, [[n] for n in read], out_name('carriers', A), A.processes, every=5):
        print('%-18s unit %.4g, %d of %d lines with excess, %d carry 80 %%; the top: %s' % (r['job'][0], r['unit'], r['lines_with_excess'], r['lines_in_range'], r['lines_for_80pc'], ', '.join('%g (%d vs %.1f)' % tuple(t) for t in r['top'][:3])))
