"""SIZE-ADJUSTED POWER: raw power favours a null that rejects too often, so every form is also compared at the threshold at which it
rejects 5 % of the null records of the same family and size.

For a form and a level cell (family @ objects) the adjusted threshold is the largest p-value c with  share(p <= c) <= 5 %  over that
cell's null records (the level runs: 03_level for the ten families, 31_dense for the dense ones).  A record with a planted system
counts as read when p <= c and the named unit is of the planted unit's family (analysis.same_family at 3 %), as in 33_power_families.
Reported per form: raw power (c = 5 %), adjusted power (c from the level run, either side of 5 %), and capped power (c = min(5 %, the
adjusted c): a conservative form is not given more than the nominal threshold).  Power cells without a level cell of the same family
and size are left out (the same set for every form).

    python size_adjusted.py        -> ../results/size_adjusted_power.json
"""
import os, json, collections, numpy as np
from symmetros import Config, analysis

HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, '..', 'results'); JAS = os.path.join(HERE, '..', '..', 'ancient_measures', 'results')
CFG = Config()
FORMS = {   # form: (level files, power file)
    'level-set jitter': ([os.path.join(JAS, 'level.json'), os.path.join(RES, 'dense.json')], os.path.join(JAS, 'power_families.json')),
    'pattern jitter': ([os.path.join(JAS, 'level_pattern_jitter.json'), os.path.join(JAS, 'dense_pattern_jitter.json')],
                       os.path.join(JAS, 'power_families_pattern_jitter.json')),
    'gap mirror': ([os.path.join(RES, 'level_gap_mirror.json'), os.path.join(RES, 'dense_gap_mirror.json')], os.path.join(RES, 'power_families_gap_mirror.json')),
    'gap dihedral': ([os.path.join(RES, 'level_gap_dihedral.json'), os.path.join(RES, 'dense_gap_dihedral.json')], os.path.join(RES, 'power_families_gap_dihedral.json')),
    'gap permutation': ([os.path.join(RES, 'level_gap_permutation.json'), os.path.join(RES, 'dense_gap_permutation.json')], os.path.join(RES, 'power_families_gap_permutation.json')),
    'cells quarter octave': ([os.path.join(RES, 'level_cells_quarter_octave.json'), os.path.join(RES, 'dense_cells_quarter_octave.json')], os.path.join(RES, 'power_families_cells_quarter_octave.json')),
    'cells 1 octave': ([os.path.join(RES, 'level_cells_1_octave.json'), os.path.join(RES, 'dense_cells_1_octave.json')], os.path.join(RES, 'power_families_cells_1_octave.json')),
}


def level_cell(power_cell):
    """'S:a:L6:0.2:0.01@300' -> 'a:L6@300'"""
    head, n = power_cell.split('@'); return ':'.join(head.split(':')[1:-2]) + '@' + n


def threshold(ps, alpha=.05):
    ps = np.sort(np.asarray(ps)); ok = [v for v in np.unique(ps) if np.mean(ps <= v) <= alpha]
    return float(max(ok)) if ok else 0.0


def main():
    L, P = {}, {}
    for f, (lv, pw) in FORMS.items():
        c = collections.defaultdict(list)
        for fn in lv:
            for r in json.load(open(fn)): c[r['job'][0]].append(r['steps'][0]['p'])
        L[f] = c; P[f] = collections.defaultdict(list)
        for r in json.load(open(pw)): s = r['steps'][0]; P[f][r['job'][0]].append((s['p'], r['truth'], s['unit']))
    cells = sorted(set.intersection(*[{c for c in P[f] if level_cell(c) in L[f]} for f in FORMS]))
    out = dict(cells=len(cells), forms={})
    for f in FORMS:
        rows = []
        for c in cells:
            t = threshold(L[f][level_cell(c)]); hit = lambda q, cut: q[0] <= cut and analysis.same_family(q[1], q[2], .03, CFG)
            rows.append(dict(cell=c, records=len(P[f][c]), threshold=t, raw=np.mean([hit(q, .05) for q in P[f][c]]),
                             adjusted=np.mean([hit(q, t) for q in P[f][c]]), capped=np.mean([hit(q, min(t, .05)) for q in P[f][c]])))
        n = lambda r: int(r['cell'].split('@')[1]); dense = lambda r: r['cell'].startswith('S:NL:')
        def agg(sel):
            R = [r for r in rows if sel(r)]; o = {k: float(np.mean([r[k] for r in R])) for k in ('raw', 'adjusted', 'capped')}
            o.update({k + '_se': float(np.sqrt(sum(r[k]*(1 - r[k])/r['records'] for r in R))/len(R)) for k in ('raw', 'capped')}); o['cells'] = len(R); return o
        sparse3000 = lambda r: n(r) == 3000 and not dense(r)
        out['forms'][f] = dict(all=agg(lambda r: True), dense=agg(dense), not_dense=agg(lambda r: not dense(r)),
                               by_size={m: agg(lambda r, m=m: n(r) == m) for m in sorted({n(r) for r in rows})}, sparse_3000=agg(sparse3000), cells=rows)
    # the chance that a unit drawn log-uniformly within 3 octaves either side of the planted unit counts as a detection
    rng = np.random.default_rng(1); t = np.exp(rng.uniform(np.log(6), np.log(40), 20000)); u = t*np.exp(rng.uniform(-3, 3, 20000)*np.log(2))
    out['chance_match'] = float(np.mean([analysis.same_family(a, b, .03, CFG) for a, b in zip(t, u)]))
    json.dump(out, open(os.path.join(RES, 'size_adjusted_power.json'), 'w'), indent=1); print('chance match %.3f' % out['chance_match'])
    print('%d power cells with a level cell of the same family and size' % len(cells))
    print('%-22s %21s %21s %21s' % ('', 'all', 'dense', 'at 3000'))
    print('%-22s' % 'form' + ' %6s %7s %6s' % ('raw', 'adjust', 'capped')*3)
    for f, o in out['forms'].items():
        print('%-22s' % f + ''.join(' %6.3f %7.3f %6.3f' % (d['raw'], d['adjusted'], d['capped']) for d in (o['all'], o['dense'], o['by_size'][3000])))


if __name__ == '__main__':
    main()
