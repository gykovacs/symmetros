"""THE THREE LEVELS OF READING: level 1, blind with the general line set (01_read); level 2, blind with the region's own line set
(symmetros.lines, docs/region_lines.md); level 3, the region's line set with the documented unit given (widened by 2 %), no
search.  Every record with a region, 999 copies; and the level of levels 2 and 3 on records without a system
(200 a family, 199 copies; the unit given at level 3 drawn log-uniformly on 6-40 per record).  -> results/levels.json"""
from _common import *
from dataclasses import replace
REGION = {'ur': ('meso', (8.3, 8.4)), 'nippur': ('meso', (8.3, 8.4)), 'meso_mba_rest': ('meso', (8.3, 8.4)), 'meso_eba_diyala': ('meso', (8.3, 8.4)),
          'meso_eba_ebla': ('meso', (7.8, 7.8)), 'harappa': ('indus', (13.4, 13.7)), 'aegean_lba': ('aegean', (54.0, 68.0)),
          'europe': ('europe', (9.4, 10.2)), 'erechtheion': ('foot', (32.36, 32.44)), 'inset_weights': ('viking_ore', (21.0, 24.0)), 'kaupang': ('viking', (3.75, 4.25)), 'petrie_gezer': ('judah', (174.9, 174.9)), 'stone_circles_A': ('core', (27.2, 27.2)), 'aegean_eba': ('core', (9.3, 9.4)), 
          'rib_roman_weights': ('roman', (325.5, 327.45)), 'agora_lead_weights': ('attic', (882.0, 924.0))}
FAMS = ['L2@300', 'RC@300', 'L6@300', 'flat_std@300']; SETS = ['meso', 'europe', 'roman']


def form(ls, lvl, lo, hi): return replace(A.cfg, lineset=ls) if lvl == 2 else replace(A.cfg, lineset=ls, units=(lo/1.02, hi*1.02))


def job(j):
    if j[0] == 'real': _, name, lvl, k = j; ls, (lo, hi) = REGION[name]; return dict(job=j, steps=draw_row(data.load(name), form(ls, lvl, lo, hi), A.B, seed_of(name, 0), k, max_systems=1))
    _, fam, ls, lvl, rep, k = j; x, tr = simulate.record(fam, rep); s = simulate.seed('D/levels', '%s/%s/%d' % (fam, ls, lvl), rep); u = float(np.exp(np.random.default_rng(s).uniform(np.log(6.0), np.log(40.0))))
    return dict(job=j, steps=draw_row(x, form(ls, lvl, u, u), A.B_sim, s, k, max_systems=1))


if __name__ == '__main__':
    # REGION 'core': no regional series (the stone circles: whole yards too dense), only the unit given (level 3)
    A = args(__doc__, B=1999, B_sim=199, reps=200); names = list(REGION)[:2] if A.quick else list(REGION)
    jobs = [['real', n, l, k] for k in range(A.draws) for n in names for l in ((3,) if REGION[n][0] == 'core' else (2, 3))] + [['sim', f, ls, l, FIRST + r, k] for f in (FAMS[:1] if A.quick else FAMS) for ls in SETS for l in (2, 3) for r in range(A.reps) for k in range(A.draws)]
    rows = studies.run(job, jobs, out_name('levels', A), A.processes, every=200); T = {}
    for key, D in by_record(rows).items():
        ls = REGION[key[1]][0] if key[0] == 'real' else key[2]; r = reading(D, replace(A.cfg, lineset=ls), max_systems=1); s = r['systems'][0] if r['systems'] else None
        if key[0] == 'real': print('%-18s level %d  ' % key[1:], 'p %.3f (%d/%d) unit %.4g' % (s['p'], s['votes'], s['draws'], s['unit']) if s else 'not read, p %.3f' % r['stopped']['p'])
        elif len(D) == A.draws: t = T.setdefault(key[1:4], [0, 0]); t[0] += 1; t[1] += s is not None
    for k, t in sorted(T.items()): print('%-14s %-8s level %d   records %3d   read %3d' % (k + tuple(t)))
