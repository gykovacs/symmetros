"""Shared by the reproduce scripts: the results folder (../results), the command line, and the one job every study runs: the systems of a
record at one latent draw (symmetros.systems.sequence), stored compactly; a reading is assembled from a record's draws.

    A = args(__doc__, B=..., reps=...)     --quick (a smoke run), --processes, --variant (a name in symmetros.VARIANTS), the script's own
    row = draw_row(x, cfg, B, seed, k)     one draw: the steps [dict(p, unit, named, width, objects, n_rest)]
    reading(rows, cfg)                     the reading over a record's draws: dict(systems=[dict(p, votes, unit, named, tolerance)], stopped)
"""
import os, sys, argparse
os.environ.setdefault('SYMMETROS_RESULTS', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results'))   # results/ beside reproduce/
import numpy as np
import symmetros                                                          # noqa: F401  (this module's names are re-exported to the scripts)
from symmetros import Config, VARIANTS, data, declared, simulate, studies, systems, analysis      # noqa: F401
from symmetros.inference import seed_of                                   # noqa: F401

ALL = declared.DECLARED + declared.SET_ASIDE + declared.BESIDE + declared.CONSTRUCTED     # every record reported
STUDIED = [n for n in ALL if n not in declared.CONSTRUCTED]                       # the records of the checks (a constructed record is an illustration: its reading only, 01_read)
DRAWS = analysis.DRAWS                                                   # the seeds a reading is taken over (1)
FIRST = int(os.environ.get('SYMMETROS_FIRST', 40000))                    # the simulated records of these studies are numbered from 40000
SIZES = [30, 100, 300, 900, 3000]                                         # the sizes of the level and power grids


def args(doc, **defaults):
    p = argparse.ArgumentParser(description=doc.strip().splitlines()[0])
    p.add_argument('--quick', action='store_true', help='a smoke run: 2 records a cell, 19 copies, 3 checked moves a copy')
    p.add_argument('--processes', type=int, default=None)
    p.add_argument('--variant', default='declared', choices=list(VARIANTS), help='the form of the method (symmetros.VARIANTS)')
    p.add_argument('--lineset', default=None, help='replace the variant\'s line set (lines.SETS name); the output name gets the suffix _ls_<name>')
    for k, v in defaults.items(): p.add_argument('--' + k, type=type(v), default=v)
    a = p.parse_args(); a.draws = DRAWS
    if a.quick:
        for k in defaults:
            if k.startswith('B'): setattr(a, k, min(getattr(a, k), 19))
            elif k.startswith('reps'): setattr(a, k, min(getattr(a, k), 2))
    a.cfg = VARIANTS[a.variant]
    if a.lineset:
        from dataclasses import replace as _r
        a.cfg = _r(a.cfg, lineset=a.lineset)
    if a.quick:
        from dataclasses import replace
        a.cfg = replace(a.cfg, moves=3)
    import hashlib, json as _j                                            # the signature of the study's rows (studies.run refuses rows of another)
    settings = {k: v for k, v in sorted(vars(a).items()) if k not in ('processes', 'cfg') and not k.startswith('reps')}
    studies.SIGNATURE = hashlib.sha1(_j.dumps([symmetros.__version__, os.path.basename(sys.argv[0]), repr(a.cfg), settings], default=str).encode()).hexdigest()[:12]
    return a


def out_name(base, a): return base + ('' if a.variant == 'declared' else '_' + a.variant.replace(' ', '_').replace('%', 'pc').replace('.', '_')) + ('_ls_' + a.lineset if getattr(a, 'lineset', None) else '') + ('_quick' if a.quick else '')


def draw_row(x, cfg, B, seed, k, max_systems=2, B_further=None):
    """the systems of the values x at seed k (seed + 10**7 k): the steps, the first carrying the further step's selection ('further')"""
    st, y, rd = systems.sequence(x, cfg, B, int(seed) + 10**7*k, max_systems, B_further=B_further)
    return [dict(p=float(s['p']), unit=float(s['unit']), named=None if s['named'] is None else float(s['named']), width=float(s['width']), objects=int(len(s['held'])), n_rest=int(s['n_rest']),
                 **({'further': {a: (b if not isinstance(b, np.generic) else b.item()) for a, b in s['further'].items()}} if 'further' in s else {})) for s in st]


def reading(draws, cfg=Config(), alpha=.05, max_systems=3):
    """the reading over a record's draws (each the steps of draw_row): a system needs more than half of the draws at units of one family"""
    runs = [([dict(s, width=s['width'] if s['width'] is not None else float('nan')) for s in d], None, 0) for d in draws]; votes = len(draws)//2 + 1; active = list(range(len(draws))); out = []; stopped = None
    for k in range(max_systems + 1):
        read, group, ps = analysis.consensus(runs, k, active, alpha, votes, cfg)
        if not ps: break
        if not read or k == max_systems: stopped = dict(p=float(np.median(ps)), votes=len(group), draws=len(active)); break
        s = runs[sorted(group, key=lambda e: runs[e][0][k]['p'])[(len(group) - 1)//2]][0][k]
        out.append(dict(p=float(np.median(ps + [1.0]*(len(active) - len(ps)))), votes=len(group), draws=len(active), unit=s['unit'], named=s['named'], tolerance=s['width'], objects=s['objects'])); active = group
    return dict(systems=out, stopped=stopped)


def by_record(rows):
    """{record key: its draws in order} from a study's rows (each dict(job=[key..., k], steps=...))"""
    R = {}
    for r in rows: R.setdefault(tuple(r['job'][:-1]), {})[r['job'][-1]] = r['steps']
    return {k: [d[i] for i in sorted(d)] for k, d in R.items()}


def on_copy(cell, rep, cfg):
    """(values, unit) of a record 'c:<cell>': a system planted on a background that has first been replaced by one of its own copies
    under the null (one copy under the declared null), so that the humps and free piles have the shapes the null gives them and
    not shapes chosen by hand.  <cell>: 'D:<flat|humps|piles|real>:w:sg@n' or 'P:...' or 'SP@n' (one system among
    free tight piles); used by 05_systems and 32_unit_coverage ('c:D:humps:...', 'c:SP@300')"""
    from dataclasses import replace
    from symmetros import inference
    cell = cell[2:] if cell.startswith('c:') else cell; long = replace(Config(), moves=10*Config().moves)      # (the background's copy under the declared null, whatever form is being studied: the same records for every form)
    if cell.startswith('SP@'):
        n = int(cell[3:]); rng = np.random.default_rng([1415, n, rep]); bg, y, u = simulate.system_and_free_piles(n, rep, parts=True); bg = np.sort(simulate.record_steps(bg[bg > .5], rng))
        _, C, _ = inference.draw(bg, long, 1, simulate.seed('D/on_copy/bg', cell, rep)); x = np.concatenate([np.exp(C[0]), y]); return np.sort(simulate.record_steps(x[x > .5], rng)), float(u)
    kind, bgk, w, sg = cell.split('@')[0].split(':'); n = int(cell.split('@')[1]); w = float(w); sg = float(sg); m = int(round(w*n)); rng = np.random.default_rng([1414, n, rep])
    bg, tr = simulate.record('%s:%s:0:%s@%d' % (kind, bgk, sg, n - m), rep); u = float(tr['unit'])                 # the background alone (its scale follows the unit drawn)
    _, C, _ = inference.draw(bg, long, 1, simulate.seed('D/power_copied/bg', cell, rep)); bg = np.exp(C[0])
    if kind == 'D': d = np.array(list(simulate.DEN_DOC)); pw = np.array(list(simulate.DEN_DOC.values()), float); den = rng.choice(d, m, p=pw/pw.sum())
    else: den = rng.choice(simulate.DEN, m)
    z = u*den*(1 + rng.normal(0, sg, m))
    x = np.concatenate([bg, z]); return np.sort(simulate.record_steps(x[x > .5], rng)), u


def copied(fam, rep):
    """a record 'k:<family>' (13_copy_level): a record of the family replaced by one of its own copies under the DECLARED null (a chain
    one copy under the declared null), whatever form is being studied, so that every method reads the same records"""
    from dataclasses import replace
    from symmetros import inference
    x, tr = simulate.record(fam, rep); s = simulate.seed('D/copy_level', fam, rep)
    _, C, _ = inference.draw(x, replace(Config(), moves=10*Config().moves), 1, s + 5); return np.exp(np.sort(C[0]))


def record(fam, rep, cfg):
    """(values, truth) of a simulated record: simulate.record; on_copy for the cells 'c:...' (a system planted on a copied background);
    copied for the cells 'k:...' (a system-free record replaced by a copy)"""
    if fam.startswith('c:'): x, u = on_copy(fam, rep, cfg); return x, dict(unit=u)
    if fam.startswith('k:'): return copied(fam[2:], rep), dict(unit=0.0)
    return simulate.record(fam, rep)

