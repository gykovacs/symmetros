"""The published records under level-set jitter and pattern jitter: objects, the fibre's size in bits (log2 |F(c)|, the record's own
grid), p of the first system at 1999 copies under each null (the saved readings, ../../results/read.json and read_pattern_jitter.json),
and the unit named where level-set jitter reads the record.
    python records_table.py      -> ../results/records_table.json, ../paper/tab_records.tex"""
import os, json, numpy as np
from decimal import Decimal, ROUND_HALF_UP
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..', '..', 'ancient_measures')
from symmetros import Config, data, declared, inference, null
from symmetros.inference import seed_of

SOURCE = {'meso_mba_rest': 'ialongo2021pnas', 'ur': 'hafford2012', 'nippur': 'hafford2013', 'meso_eba_ebla': 'ialongo2021pnas',
          'meso_eba_diyala': 'ialongo2021pnas', 'aegean_eba': 'ialongo2021pnas', 'aegean_lba': 'ialongo2021pnas', 'europe': 'ialongolago2024',
          'harappa': 'ialongo2021pnas', 'erechtheion': 'pakkanen2007', 'stone_circles_A': 'barnatt1984', 'inset_weights': 'hadley2025ads',
          'kaupang': 'pedersen2008', 'rib_roman_weights': 'rib1991', 'agora_lead_weights': 'langcrosby1964', 'bronze_rings_ribs': 'kuijpers2021',
          'petrie_gezer': 'petrie1926'}
cfg = Config(); G = cfg.grid_cell*np.log(2.0)/cfg.tau


def r3(p):
    if p < .001: return ('%.4f' % p).lstrip('0')                 # the floor of 1999 copies, 1/2000
    return str(Decimal(repr(round(float(p), 10))).quantize(Decimal('0.001'), ROUND_HALF_UP)).lstrip('0')


def documented(name, u):
    """the named unit against the documented one: 'documented x ratio' (declared.match), '' if not read"""
    if u is None: return ''
    ok, txt = declared.match(name, u)
    if ok is None: return 'none single'
    base = txt.split(' (')[0].replace(' x ', ' $\\times$ ').replace('-', '--'); return base + ('' if ok else ', not within 2\\,\\%')


def bits(name):
    x = data.load(name); y = inference.draw(x, cfg, 1, seed_of(name))[0]; lo = float(y.min())
    cnt = np.bincount(np.clip(np.floor((y - lo)/cfg.tau).astype(int), 0, None))
    return float(null.log2cell_cells(null.rigidify(null.tree(cnt), cfg.rigid_above), G, fixed=True)), len(x)


if __name__ == '__main__':
    L = {r['job'][0]: r['steps'][0] for r in json.load(open(os.path.join(ROOT, 'results', 'read.json')))}
    P = {r['job'][0]: r['steps'][0] for r in json.load(open(os.path.join(ROOT, 'results', 'read_pattern_jitter.json')))}
    rows = []
    for n in declared.DECLARED:
        b, k = bits(n); rows.append(dict(record=n, name=declared.NAMES[n], objects=k, bits=b, p_lsj=L[n]['p'], p_pj=P[n]['p'],
                                         named=L[n]['named'] if L[n]['p'] <= .05 else None))
    json.dump(rows, open(os.path.join(HERE, '..', 'results', 'records_table.json'), 'w'), indent=1)
    body = []
    for r in rows:
        u = '' if r['named'] is None else ('%.3g' % r['named'])
        body.append('%s \\citep{%s} & %d & %.0f & %s%s & %s%s & %s & %s \\\\' % (r['name'], SOURCE[r['record']], r['objects'], r['bits'], r3(r['p_lsj']),
                    '$^\\ast$' if r['p_lsj'] <= .05 else '', r3(r['p_pj']), '$^\\ast$' if r['p_pj'] <= .05 else '', u, documented(r['record'], r['named'])))
    tex = ('\\begin{tabular}{@{}lrrrrrl@{}}\n\\toprule\nrecord & objects & fibre (bits) & $p$, level-set jitter & $p$, pattern jitter & unit named & documented unit $\\times$ line \\\\\n'
           '\\midrule\n' + '\n'.join(body) + '\n\\midrule\nread at 5\\,\\%% & & & %d & %d & & \\\\\n\\bottomrule\n\\end{tabular}\n' % (
               sum(r['p_lsj'] <= .05 for r in rows), sum(r['p_pj'] <= .05 for r in rows)))
    open(os.path.join(HERE, '..', 'output', 'tab_records.tex'), 'w').write(tex); print(tex)
