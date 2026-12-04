"""LEADS: published records read in parts, each part split off by a field its source recorded and read as a record of its own (the
first test, 1999 copies), blind and told a documented unit (as 07_levels: the general lines, the unit's range widened by 2 %).  Every
split of every record listed here is read and reported (Supplementary Table S13); a part needs at least 40 objects.  The paper's
section 5 presents three questions from them.  Splits (record: field of the source table):
  aegean_lba: the wrecks of Uluburun and Cape Gelidonya and the land sites (and the whole record told the shekel); each site with 40
    objects; told the Levantine shekel (9.2-9.4 g; Alberti 2003, pp. 625-626) and the Minoan unit (54-68 g, the regional range of 07_levels)
  stone_circles_A: Barnatt & Moir's flag of Thom's 1955 set; told the megalithic yard (2.72 ft) (its parts, 15 and 39 circles, are
    below the 40 objects a part needs: not read)
  europe (Ialongo & Lago 2024): order of magnitude (the author's assignment of each type: shekel-range, mina-range hanging weights; told
    9.4-10.2 g and the 445 g mina), country, period, context, material, type (told 9.4-10.2 g)
  meso_mba_rest, meso_eba_diyala, harappa: site (the dataset's group); ur: shape (Hafford's type); nippur: material; kaupang: type and
  material (Pedersen's columns); inset_weights: type; petrie_gezer: Petrie's period; each told the record's documented unit (declared.UNITS)
Holm's adjustment within each record (the family of a record's readings) and, beside it, over all the readings
-> results/leads.json, results/leads_holm.json"""
from _common import *
from dataclasses import replace
import json, pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); SRC = f'{data.HERE}/sources'; RECS = f'{data.HERE}/records'; MIN = 40
LEV, MINOAN, YARD, EUR, MINA = (9.2, 9.4), (54.0, 68.0), (27.2, 27.2), (9.4, 10.2), (445.0, 445.0)


def doc(rec): u = declared.UNITS[rec][0]; return (float(u[0]), float(u[1]))


def parts():
    """name 'record | field | part' -> (record, masses, the told units)"""
    P = {}
    def add(rec, field, label, x, told=None):
        x = np.asarray(x, float); lo = data.meta(rec).get('lo') or 0.0; x = x[x > lo]
        if len(x) >= MIN: P['%s | %s | %s' % (rec, field, label)] = (rec, x, [doc(rec)] if told is None else told)
    a = pd.read_csv(f'{RECS}/aegean_lba.csv'); wreck = a.group.isin(['Uluburun', 'Cape Gelydonia'])
    add('aegean_lba', 'whole', 'all', a.mass, [LEV]); add('aegean_lba', 'wreck or site', 'wrecks', a.mass[wreck], [LEV, MINOAN])
    add('aegean_lba', 'wreck or site', 'land sites', a.mass[~wreck], [LEV, MINOAN])
    for v, c in a.group.astype(str).value_counts().items(): add('aegean_lba', 'site', v, a.mass[a.group.astype(str) == v], [MINOAN])
    s = pd.read_csv(f'{SRC}/barnatt_moir_1984_stone_circle_diameters_parsed.csv'); s = s[(s.my_class == 'A') & (s.circle == 1)]
    add('stone_circles_A', "Thom's 1955 set", 'in it', s.diam_msb_ft[s.in_1955 == 1]*10, [YARD]); add('stone_circles_A', "Thom's 1955 set", 'not in it', s.diam_msb_ft[s.in_1955 != 1]*10, [YARD])
    w = pd.read_csv(f'{SRC}/ialongo_lago_2024_european_balance_weights.csv'); w = w[w.decision == 'keep']
    add('europe', 'order of magnitude', 'shekel-range', w.mass_g[w.order_of_magnitude == 'shekel'], [EUR]); add('europe', 'order of magnitude', 'mina-range', w.mass_g[w.order_of_magnitude == 'mina'], [MINA])
    for v in ('Italy', 'Switzerland', 'Germany', 'France', 'Portugal'): add('europe', 'country', v, w.mass_g[w.country == v])
    for v in ('Ha A-B', 'MBA-RBA', 'Br D'): add('europe', 'period', v, w.mass_g[w.period_book == v])
    for v in ('settlement', 'burial'): add('europe', 'context', v, w.mass_g[w.site_type == v])
    m = w.material.fillna(''); add('europe', 'material', 'stone', w.mass_g[m.str.startswith('Stone')]); add('europe', 'material', 'copper/bronze', w.mass_g[m.str.startswith('Copper')])
    for v in ('Kannelurensteine', 'Parallelepiped', 'Disc', 'Piriform'): add('europe', 'type', v, w.mass_g[w.type == v])
    for rec in ('meso_mba_rest', 'meso_eba_diyala', 'harappa'):
        r = pd.read_csv(f'{RECS}/{rec}.csv')
        for v, c in r.group.astype(str).value_counts().items(): add(rec, 'site', v, r.mass[r.group.astype(str) == v])
    u = pd.read_csv(f'{SRC}/hafford_2012_ur_weights_parsed.csv'); ty = u.type.fillna('').str.rstrip('?')
    for v in ('sphendonoid', 'duck'): add('ur', 'shape', v, u.mass_g[ty == v])
    n = pd.read_csv(f'{SRC}/hafford_nippur_balance_pan_weights_opencontext.csv'); n = n[n['Has type [Label]'] == 'weight']
    c = n['Condition'].fillna('').str.strip(); n = n[~(c.str.contains('broken', case=False) & ~c.isin(['broken and glued', 'broken, pieces preserved']))]
    add('nippur', 'material', 'hematite', n['Weight (g)'][n['Material'] == 'hematite']); add('nippur', 'material', 'other stones', n['Weight (g)'][n['Material'] != 'hematite'])
    k = pd.read_csv(f'{SRC}/pedersen_2008_kaupang_weights_parsed.csv'); k = k[(k.site == 'Kaupang') & (k.uncertain.fillna('') != 'X') & k.mass_g.notna()]; t = k.type.fillna('').str.rstrip('?')
    for v in ('Cylindrical', 'Cubo-octahedral', 'Conical', 'Oblate spheroid'): add('kaupang', 'type', v, k.mass_g[t == v])
    add('kaupang', 'type', 'cubo-octahedral or oblate spheroid', k.mass_g[t.isin(['Cubo-octahedral', 'Oblate spheroid'])])
    add('kaupang', 'material', 'lead', k.mass_g[k.material == 'Lead']); add('kaupang', 'material', 'copper alloy', k.mass_g[k.material.str.startswith('Copper')])
    h = pd.read_csv(f'{SRC}/hadley_etal_2025_inset_lead_weights_catalogue_ads.csv'); h = h[h['Weight (g)'].notna()]
    for v in ('decorated metal', 'other metal', 'coin'): add('inset_weights', 'type', v, h['Weight (g)'][h['Type'] == v])
    g = pd.read_csv(f'{SRC}/petrie_1926_gezer_weights_parsed.csv'); gr = pd.read_csv(f'{RECS}/petrie_gezer.csv').mass.values      # the record's own values (one decimal),
    assert len(gr) == len(g) and np.array_equal(np.round(g.grains.values, 1), gr), 'petrie_gezer: the record is not its source row by row'  # its rows those of the source, in order
    for v in (1, 2, 3, 4): add('petrie_gezer', 'period', 'period %d' % v, gr[(g.period == v).values])
    from collections import Counter                                                     # the Gezer parts together: a sub-multiset of the record's values
    have, used = Counter(gr.tolist()), Counter(v for name, (rec, x, _) in P.items() if rec == 'petrie_gezer' for v in x.tolist())
    assert all(have[v] >= c for v, c in used.items()), 'petrie_gezer: the parts are not a sub-multiset of the record'
    return P


def jobs(P):
    """every part blind and told each of its units; the whole Aegean record only told the shekel"""
    J = []
    for name, (rec, x, told) in P.items():
        if not name.endswith('| whole | all'): J.append([name, None])
        J += [[name, list(t)] for t in told]
    return J


def job(j):
    name, told = j; rec, x, _ = parts()[name]; cfg = A.cfg if told is None else replace(A.cfg, lineset='core', units=(told[0]/1.02, told[1]*1.02))
    st = draw_row(x, cfg, A.B, seed_of(rec, 0), 0, max_systems=1)
    return dict(job=[name, None if told is None else list(told)], record=rec, n=int(len(x)), p=st[0]['p'], named=st[0]['named'], objects=st[0]['objects'])


def holm(rows):
    P = sorted(rows, key=lambda r: r['p']); m = len(P); run = 0.0; out = {}
    for i, r in enumerate(P): run = max(run, min(1.0, (m - i)*r['p'])); out[(r['job'][0], None if r['job'][1] is None else tuple(r['job'][1]))] = run
    return out


if __name__ == '__main__':
    A = args(__doc__, B=1999); P = parts()
    rows = studies.run(job, jobs(P), out_name('leads', A), A.processes, every=10)
    within = {}
    for rec in sorted({r['record'] for r in rows}): within.update(holm([r for r in rows if r['record'] == rec]))
    every = holm(rows)
    H = [dict(part=r['job'][0], record=r['record'], told=r['job'][1], p=r['p'], holm=within[(r['job'][0], None if r['job'][1] is None else tuple(r['job'][1]))],
              holm_all=every[(r['job'][0], None if r['job'][1] is None else tuple(r['job'][1]))]) for r in sorted(rows, key=lambda r: (r['record'], r['job'][0], str(r['job'][1])))]
    json.dump(dict(readings=len(rows), family='within each record (holm); over all the readings (holm_all)', holm=H), open(os.path.join(ROOT, 'results', 'leads_holm.json'), 'w'), indent=1)
    for h in sorted(H, key=lambda h: h['p']): print('%-58s %-14s p %.4f  holm (record) %.4f  holm (all) %.4f' % (h['part'], h['told'], h['p'], h['holm'], h['holm_all']))
