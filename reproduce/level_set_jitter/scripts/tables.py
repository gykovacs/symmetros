"""THE SIMULATION TABLES OF THE STATISTICS PAPER and the numbers its text quotes, from the saved results (nothing is recomputed):

  tab_level.tex     the declared null's level: twelve families x 30-3000 objects (03_level, 31_dense at 600 records a cell)
  tab_forms.tex     the forms compared on the same records: level (the 58 cells), raw and size-adjusted power (size_adjusted.py)
  tab_compare.tex   thirteen nulls with the declared statistic (compare_nulls.py)
  tab_stats.tex     four statistics on one set of copies (stats_demo.py)
  ../results/sim_numbers.json   the numbers of the text

A cell is marked (bold) when its rejection rate exceeds the binomial 97.5 % bound of a test of level 0.05 at the cell's number of records
(normal approximation), as in every table of the paper.

    python tables.py      (after size_adjusted.py)  -> ../paper/tab_*.tex, ../results/sim_numbers.json
"""
import os, json, math, collections, numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, '..', 'results'); JAS = os.path.join(HERE, '..', '..', 'ancient_measures', 'results')
PAPER = os.path.join(HERE, '..', 'output')
FAM = [('flat_std', 'flat'), ('flatwide', 'flat, 8--15 octaves'), ('L1', 'smooth'), ('a:L2', 'broad humps'), ('a:L6', 'tight piles'),
       ('a:H2r', 'two humps'), ('a:hf', 'humps on a flat background'), ('a:mixed', 'humps and piles'), ('a:R', 'realistic'),
       ('a:RC', 'realistic, calibrated'), ('NL:smooth', 'dense, smooth'), ('NL:piles', 'dense, with piles')]
SIZES = [30, 100, 300, 900, 3000]
FORMS = [('level-set jitter', 'level-set jitter (declared)', [os.path.join(JAS, 'level.json'), os.path.join(RES, 'dense.json')]),
         ('cells quarter octave', '\\quad cells of a quarter octave', [os.path.join(RES, 'level_cells_quarter_octave.json'), os.path.join(RES, 'dense_cells_quarter_octave.json')]),
         ('cells 1 octave', '\\quad cells of an octave', [os.path.join(RES, 'level_cells_1_octave.json'), os.path.join(RES, 'dense_cells_1_octave.json')]),
         ('not blind', '\\quad statistic not blind', [os.path.join(RES, 'level_not_blind.json'), os.path.join(RES, 'dense_not_blind.json')]),
         ('pattern jitter', 'pattern jitter, $R$ 2\\,\\%', [os.path.join(JAS, 'level_pattern_jitter.json'), os.path.join(JAS, 'dense_pattern_jitter.json')]),
         ('gap mirror', 'gap tree, mirror', [os.path.join(RES, 'level_gap_mirror.json'), os.path.join(RES, 'dense_gap_mirror.json')]),
         ('gap dihedral', 'gap tree, dihedral', [os.path.join(RES, 'level_gap_dihedral.json'), os.path.join(RES, 'dense_gap_dihedral.json')]),
         ('gap permutation', 'gap tree, permutation', [os.path.join(RES, 'level_gap_permutation.json'), os.path.join(RES, 'dense_gap_permutation.json')])]


def two(a, b): return '\\begin{tabular}[b]{@{}c@{}}%s\\\\%s\\end{tabular}' % (a, b)


def bound(m, a=.05): return a + 1.96*math.sqrt(a*(1 - a)/m)


def fmt(r, m, bold=True):
    s = ('%.3f' % r).lstrip('0') if r < 1 else '1'
    return '\\textbf{%s}' % s if bold and r > bound(m) else s


def level_cells(files):
    c = collections.defaultdict(list)
    for f in files:
        for r in json.load(open(f)): c[r['job'][0]].append(r['steps'][0]['p'] <= .05)
    return {k: (float(np.mean(v)), len(v)) for k, v in c.items()}


def tab_level(N):
    L = level_cells(FORMS[0][2]); rows = []
    for f, name in FAM:
        cells = []
        for n in SIZES:
            k = '%s@%d' % (f, n); cells.append(fmt(*L[k]) if k in L else '--')
        rows.append('%s & %s \\\\' % (name, ' & '.join(cells)))
    over = [k for k, (r, m) in L.items() if r > bound(m)]
    N['level'] = dict(cells=len(L), over=len(over), over_cells=over, largest=max(r for r, m in L.values()),
                      mean=float(np.average([r for r, m in L.values()], weights=[m for r, m in L.values()])),
                      records=int(sum(m for r, m in L.values())))
    tot = sum(r*m for r, m in L.values()); M = sum(m for r, m in L.values())
    N['level']['pooled_ci95'] = [float(tot/M - 1.96*math.sqrt(.0475/M)), float(tot/M + 1.96*math.sqrt(.0475/M))]
    big = [L[k] for k in ('NL:smooth@900', 'NL:piles@900', 'NL:smooth@3000', 'NL:piles@3000')]
    dr = sum(r*m for r, m in big)/sum(m for r, m in big); N['level']['dense_large'] = dict(rate=dr, records=int(sum(m for r, m in big)),
        z=float((dr - .05)/math.sqrt(.0475/sum(m for r, m in big))))
    sp = [L['%s@3000' % f] for f, _ in FAM if not f.startswith('NL:')]; N['level']['sparse_3000'] = sum(r*m for r, m in sp)/sum(m for r, m in sp)
    tr = {}
    for f, _ in FAM:                                              # Cochran-Armitage trend in the size (scores 0, 1, 2, ...), one-sided
        cs = [L['%s@%d' % (f, n)] for n in SIZES if '%s@%d' % (f, n) in L]; x = np.arange(len(cs)); m = np.array([c[1] for c in cs]); k = np.array([c[0]*c[1] for c in cs])
        pb = k.sum()/m.sum(); T = np.sum(x*(k - m*pb)); V = pb*(1 - pb)*(np.sum(m*x**2) - np.sum(m*x)**2/m.sum())
        tr[f] = float(T/math.sqrt(V)) if V > 0 else 0.0
    N['level']['trend_z'] = tr
    return '\n'.join(['\\begin{tabular}{@{}lccccc@{}}', '\\toprule', 'family & 30 & 100 & 300 & 900 & 3000 \\\\', '\\midrule'] + rows +
                     ['\\bottomrule', '\\end{tabular}'])


def tab_forms(N):
    S = json.load(open(os.path.join(RES, 'size_adjusted_power.json')))['forms']; rows = []; N['forms'] = {}
    for key, name, files in FORMS:
        L = level_cells(files); over = [k for k, (r, m) in L.items() if r > bound(m)]
        dense = {k: v for k, v in L.items() if k.startswith('NL:')}; od = [k for k in over if k.startswith('NL:')]
        mean = float(np.average([r for r, m in L.values()], weights=[m for r, m in L.values()]))
        d = dict(level_mean=mean, over=len(over), over_dense=len(od), cells=len(L), largest=max(r for r, m in L.values()),
                 largest_dense=max(r for r, m in dense.values()), dense_records=max(m for r, m in dense.values()))
        if key in S:
            s = S[key]; d.update(raw=s['all']['raw'], adjusted=s['all']['adjusted'], capped=s['all']['capped'], capped_se=s['all']['capped_se'],
                                 dense_raw=s['dense']['raw'], dense_adjusted=s['dense']['adjusted'], dense_capped=s['dense']['capped'],
                                 sparse_raw=s['not_dense']['raw'], sparse_adjusted=s['not_dense']['adjusted'], sparse_capped=s['not_dense']['capped'],
                                 sparse3000_raw=s['sparse_3000']['raw'], sparse3000_adjusted=s['sparse_3000']['adjusted'], sparse3000_capped=s['sparse_3000']['capped'])
            f3 = lambda v: ('%.3f' % v).lstrip('0')
            pw = ' & '.join([f3(d['raw']), f3(d['capped']), f3(d['dense_raw']), f3(d['dense_capped']), f3(d['sparse_capped']), f3(d['sparse3000_capped'])])
        else: pw = ' & '.join(['--']*6)
        N['forms'][key] = d
        rows.append('%s & %s & %d & %s & %d of 8 & %s & %s \\\\' % (name, ('%.3f' % mean).lstrip('0'), len(over) - len(od),
                    ('%.3f' % max(r for k, (r, m) in L.items() if not k.startswith('NL:'))).lstrip('0'), len(od),
                    ('%.3f' % d['largest_dense']).lstrip('0'), pw))
    head = ['\\begin{tabular}{@{}lcccccccccccc@{}}', '\\toprule',
            ' & \\multicolumn{5}{c}{level (without a system)} & \\multicolumn{6}{c}{power (one system)} \\\\',
            '\\cmidrule(lr){2-6}\\cmidrule(lr){7-12}',
            ' & & \\multicolumn{2}{c}{ten families} & \\multicolumn{2}{c}{dense} & \\multicolumn{2}{c}{all} & \\multicolumn{2}{c}{dense} & sparse & \\begin{tabular}[b]{@{}c@{}}sparse,\\\\3000\\end{tabular} \\\\',
            '\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}\\cmidrule(lr){9-10}',
            'form & mean & over & largest & over & largest & raw & capped & raw & capped & capped & capped \\\\', '\\midrule']
    return '\n'.join(head + rows + ['\\bottomrule', '\\end{tabular}'])


CMP_LEVEL = [('flat_std@300', 'flat'), ('L1@300', 'smooth'), ('a:L2@300', two('broad', 'humps')), ('a:L6@300', two('tight', 'piles')),
             ('a:RC@300', 'realistic'), ('NL:smooth@900', two('dense,', 'smooth')), ('NL:piles@900', two('dense,', 'piles'))]
CMP_POWER = [('D:flat:0.2:0.03@300', two('smooth', '$\\tfrac15$, 3\\,\\%')), ('D:flat:0.1:0.01@300', two('smooth', '$\\tfrac1{10}$, 1\\,\\%')),
             ('D:humps:0.2:0.02@300', two('humps', '$\\tfrac15$, 2\\,\\%')), ('S:NL:smooth:0.2:0.01@900', two('dense', '$\\tfrac15$, 1\\,\\%'))]
CMP_NAMES = {'level-set jitter': 'level-set jitter (this paper)', 'smoothed': 'smoothed copies', 'kernel replicas': 'kernel replicas',
             'uniform': 'uniform on the range', 'jitter 15 %': 'values jittered by 15\\,\\%', 'spacings': 'spacings permuted',
             'blocks of 10': 'blocks of 10 spacings', 'random shift': 'random shift', 'interval jitter, 2 %': 'interval jitter, 2\\,\\%',
             'interval jitter, half octave': 'interval jitter, half octave', 'pattern jitter, R 0.5 %': 'pattern jitter, $R$ 0.5\\,\\%',
             'pattern jitter, R 2 %': 'pattern jitter, $R$ 2\\,\\%', 'gap mirror': 'gap tree, mirror'}


def tab_compare(N):
    R = json.load(open(os.path.join(RES, 'compare_nulls.json'))); by = collections.defaultdict(list)
    for r in R: by[r['job'][0]].append(r['p'])
    rows = []; N['compare'] = {}
    for nm, name in CMP_NAMES.items():
        lv = [(np.mean([p[nm] <= .05 for p in by[c]]), len(by[c])) for c, _ in CMP_LEVEL]
        pw = [np.mean([p[nm] <= .05 for p in by[c]]) for c, _ in CMP_POWER]
        N['compare'][nm] = dict(level={c: r for (c, _), (r, m) in zip(CMP_LEVEL, lv)}, power={c: r for (c, _), r in zip(CMP_POWER, pw)},
                                over=sum(r > bound(m) for r, m in lv), records=lv[0][1])
        rows.append('%s & %s & %s \\\\' % (name, ' & '.join(fmt(r, m) for r, m in lv), ' & '.join(fmt(r, 1, False) for r in pw)))
    head = ['\\begin{tabular}{@{}l%s@{}}' % ('c'*(len(CMP_LEVEL) + len(CMP_POWER))), '\\toprule',
            ' & \\multicolumn{%d}{c}{without a system (level)} & \\multicolumn{%d}{c}{one system (power)} \\\\' % (len(CMP_LEVEL), len(CMP_POWER)),
            '\\cmidrule(lr){2-%d}\\cmidrule(lr){%d-%d}' % (len(CMP_LEVEL) + 1, len(CMP_LEVEL) + 2, len(CMP_LEVEL) + len(CMP_POWER) + 1),
            'null & %s & %s \\\\' % (' & '.join(n for _, n in CMP_LEVEL), ' & '.join(n for _, n in CMP_POWER)), '\\midrule']
    return '\n'.join(head + rows + ['\\bottomrule', '\\end{tabular}'])


ST_CELLS = [('a:L6@300', 'piles'), ('L1@300', 'smooth'), ('D:humps:0:0.02@300', 'humps'), ('NL:smooth@900', 'dense')]
ST_POWER = [('S:a:L6:0.2:0.01@300', 'piles'), ('S:NL:smooth:0.2:0.01@900', 'dense')]
ST_NAMES = [('declared', 'declared'), ('known', 'windowed count, known unit'), ('searched', 'windowed count, searched'),
            ('cosine', 'cosine quantogram')]


def tab_stats(N):
    R = json.load(open(os.path.join(RES, 'stats_demo.json'))); by = collections.defaultdict(list)
    for r in R: by[(r['job'][0], r['job'][1])].append(r['p'])
    rows = []; N['stats'] = {}
    for st, name in ST_NAMES:
        cp = [(np.mean([p[st] <= .05 for p in by[('copy', c)]]), len(by[('copy', c)])) for c, _ in ST_CELLS]
        lv = [(np.mean([p[st] <= .05 for p in by[('level', c)]]), len(by[('level', c)])) for c, _ in ST_CELLS]
        pw = [np.mean([p[st] <= .05 for p in by[('power', c)]]) for c, _ in ST_POWER]
        N['stats'][st] = dict(copy=[r for r, m in cp], level=[r for r, m in lv], power=pw)
        rows.append('%s & %s & %s & %s \\\\' % (name, ' & '.join(fmt(r, m) for r, m in cp), ' & '.join(fmt(r, m) for r, m in lv),
                                               ' & '.join(fmt(r, 1, False) for r in pw)))
    head = ['\\begin{tabular}{@{}lcccccccccc@{}}', '\\toprule',
            ' & \\multicolumn{4}{c}{record replaced by a copy} & \\multicolumn{4}{c}{as drawn, no system} & \\multicolumn{2}{c}{one system} \\\\',
            '\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}\\cmidrule(lr){10-11}',
            'statistic & %s & %s & %s \\\\' % (' & '.join(n for _, n in ST_CELLS), ' & '.join(n for _, n in ST_CELLS), ' & '.join(n for _, n in ST_POWER)),
            '\\midrule']
    return '\n'.join(head + rows + ['\\bottomrule', '\\end{tabular}'])


ADV_FAM = [('flank', 'piles on a steep flank'), ('narrow', 'narrower than a cell'), ('cliff', 'a cliff'), ('coarse', 'written to whole grams')]
ADV_FORMS = [('declared', 'level-set jitter'), ('pattern jitter', 'pattern jitter, 2\\,\\%'), ('pattern jitter scaled', 'pattern jitter, scaled'),
             ('gap dihedral', 'gap tree, dihedral')]


def tab_heldout(N):
    """the held-out (adversarial) families of adversarial.py: the share rejected at the 5 % level, family x size, under four forms"""
    c = collections.defaultdict(list)
    for r in json.load(open(os.path.join(RES, 'adversarial.json'))): c[(r['job'][1], r['job'][0])].append(r['steps'][0]['p'] <= .05)
    rows = []; N['heldout'] = {}
    for f, name in ADV_FAM:
        for i, n in enumerate([100, 300, 900, 3000]):
            k = '%s@%d' % (f, n); v = [(float(np.mean(c[(k, fm)])), len(c[(k, fm)])) for fm, _ in ADV_FORMS]
            N['heldout'][k] = {fm: r for (fm, _), (r, m) in zip(ADV_FORMS, v)}
            rows.append('%s & %d & %s \\\\' % (name if i == 0 else '', n, ' & '.join(fmt(r, m) for r, m in v)))
        if f != ADV_FAM[-1][0]: rows.append('\\addlinespace')
    head = ['\\begin{tabular}{@{}lrcccc@{}}', '\\toprule', 'family & objects & %s \\\\' % ' & '.join(n for _, n in ADV_FORMS), '\\midrule']
    return '\n'.join(head + rows + ['\\bottomrule', '\\end{tabular}'])


def pj_scaled(N):
    """pattern jitter with the linkage 2 % min(1, 300/n) (pj_scaled.py): level at 900 and 3000 objects, raw and capped power against
    the declared form on the same power cells (the capped threshold from each form's own level cells)"""
    from symmetros import analysis, Config
    cfg = Config(); R = json.load(open(os.path.join(RES, 'pj_scaled.json')))
    L = collections.defaultdict(list); P = collections.defaultdict(list)
    for r in R:
        s = r['steps'][0]
        if r['job'][0] == 'power': P[r['job'][1]].append((s['p'], r['truth'], s['unit']))
        else: L[r['job'][1]].append(s['p'])
    L0 = collections.defaultdict(list); P0 = collections.defaultdict(list)
    for f in FORMS[0][2]:
        for r in json.load(open(f)): L0[r['job'][0]].append(r['steps'][0]['p'])
    for r in json.load(open(os.path.join(JAS, 'power_families.json'))):
        if r['job'][0] in P: s = r['steps'][0]; P0[r['job'][0]].append((s['p'], r['truth'], s['unit']))
    def thr(ps):
        ps = np.sort(ps); ok = [v for v in np.unique(ps) if np.mean(ps <= v) <= .05]; return min(.05, max(ok) if ok else 0.0)
    lv = lambda c: ':'.join(c.split('@')[0].split(':')[1:-2]) + '@' + c.split('@')[1]
    def power(Lx, Px, cut):
        return {c: float(np.mean([p <= (thr(Lx[lv(c)]) if cut else .05) and bool(u) and analysis.same_family(t, u, .03, cfg) for p, t, u in rows]))
                for c, rows in Px.items()}
    out = dict(level={c: float(np.mean(np.array(v) <= .05)) for c, v in L.items()}, records={c: len(v) for c, v in L.items()})
    for n in ('900', '3000'):
        ks = [c for c in P if c.endswith('@' + n)]
        for name, Lx, Px in (('scaled', L, P), ('declared', L0, P0)):
            for cut in (False, True):
                v = power(Lx, Px, cut); out['%s_%s_%s' % (name, 'capped' if cut else 'raw', n)] = float(np.mean([v[c] for c in ks]))
    lvl = out['level']; clustered = [c for c in lvl if c.endswith('@3000') and not c.startswith(('flat_std', 'flatwide', 'L1'))]
    out['clustered_3000_range'] = [min(lvl[c] for c in clustered), max(lvl[c] for c in clustered)]
    N['pj_scaled'] = out


if __name__ == '__main__':
    N = {}
    for name, fn in [('tab_level', tab_level), ('tab_forms', tab_forms), ('tab_compare', tab_compare), ('tab_stats', tab_stats), ('tab_heldout', tab_heldout)]:
        open(os.path.join(PAPER, name + '.tex'), 'w').write('%% written by reproduce/level_set_jitter/scripts/tables.py from the saved results; do not edit\n' + fn(N) + '\n')
    pj_scaled(N)
    json.dump(N, open(os.path.join(RES, 'sim_numbers.json'), 'w'), indent=1, default=lambda o: o.item())
    print(json.dumps({k: v for k, v in N.items() if k in ('level',)}, indent=1))
    for k, d in N['forms'].items(): print('%-22s' % k, {a: (round(b, 3) if isinstance(b, float) else b) for a, b in d.items()})
