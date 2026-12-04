"""THE DESCRIPTIVE NUMBERS of the paper and its supplement that come from the data rather than from a test (no study is run):
  inscribed       the unit implied by the inscribed weights of Ialongo et al. (2021, Dataset S01; mass / inscribed number of units), per
                  group (declared.inscribed), and the share of the dataset's weights that carry an inscription
  composition     the objects of each site in the records assembled from several (the Diyala, the Indus sites)
  largest pile    the share of a record's objects in its largest 2 % pile (bins of 2 % on the log scale anchored at the lightest
                  value, as in 40_paper_figures.largest_pile), for every published record: the profile the calibrated realistic
                  piles (simulate.realistic_calibrated) were built to follow
  chaining        pattern jitter's single-linkage runs at its linkage (2 %): the share of the objects in the largest run, on the first
                  20 smooth records of 3000 objects (L1@3000) and of the dense families of Table 2 (NL:smooth, NL:piles at 900 and 3000;
                  31_dense), median and range; and in every published record
  written step    for every published record, its typical written step (the median number of decimals) against its median value:
                  the condition of use of Supplement S4 (every record written more finely than a hundredth of its median)
  line share      the largest share of a half-octave cell, over all its positions, that lies within +-2 % of a line of the
                  general set: the most a concentration moved anywhere in its cell can keep its line (Supplement S1.2)
  agora window    the Agora weights the told form keeps (masses 7/8.33-200/8.33 of the stater, 882-924 g, geometric mean)
  record entries  the descriptive counts of the supplement's record entries (S8), one key per record (ur, nippur, europe, kaupang,
                  meso_mba_rest, aegean_lba, stone_circles_A, meso_eba_diyala, inset_weights, meso_eba_ebla, aegean_eba,
                  agora_lead_weights, meso_mba), each fact dict(value, what), computed from data/sources, data/records,
                  data/sources/<record>/ (and, for Ebla, the catalogue matching of its rows to Archi's Table I)
  declared_disjoint   no two records of the declared set share an object: each record rebuilt from its source table's rows (and
                  checked equal, value by value, to its CSV); records on one source table must use disjoint rows, and the rows of a
                  compiled table that duplicate another declared record's source (Dataset S01's Ur and Nippur rows = Hafford's
                  publications; its Europe group = Ialongo's database) must be used by none
-> results/record_facts.json"""
from _common import *
import json
from symmetros.lines import log_lines
REC = declared.DECLARED + declared.BESIDE + declared.SET_ASIDE      # the published records (the constructed one aside)


def largest_pile_share(x):
    x = np.asarray(x, float); b = np.floor(np.log(x)/np.log(1.02)).astype(int); return float(np.bincount(b - b.min()).max()/len(x))


def largest_run_share(x, R):
    y = np.sort(np.log(np.asarray(x, float))); br = np.r_[0, np.flatnonzero(np.diff(y) > R + symmetros.pattern_jitter.EPS) + 1, len(y)]
    return float(np.diff(br).max()/len(y))


def _src(*a):
    import pandas as pd
    return pd.read_csv(os.path.join(data.HERE, *a))


def _rec(name):
    import pandas as pd
    return pd.read_csv(os.path.join(data.HERE, 'records', name + '.csv'))


def F(value, what): return dict(value=value.item() if isinstance(value, np.generic) else value, what=what)


S01 = ('sources', 'ialongo_hermann_rahmstorf_2021_pnas_sd01_balance_weights.csv')
INSET_REGIONS = {    # the catalogue's `County or broad area` values outside England (every other value with a place is an English county or area)
    'Ireland': ['County Waterford, Ireland', 'Dublin', 'County Westmeath, Ireland', 'County Donegal', 'County Kildare'],
    'Northern Ireland': ['County Armagh and County Tyrone, Northern Ireland', 'County Antrim, Northern Ireland'],
    'Scotland': ['Dumfries and Galloway', 'West Dumbartonshire', 'Bute', 'Argyll', 'East Lothian', 'Berwickshire', 'South Uist'],
    'Wales': ['Anglesey', 'Pembrokeshire', 'Vale of Glamorgan'], 'Isle of Man': ['Isle of Man'], 'unknown': ['Unknown', '']}
RAHMSTORF_SPOOL_SITES = ['Tiryns', 'Kolonna', 'Zygouries', 'Lerna']     # the sites whose spools Rahmstorf (2003, p. 299) weighed (literature)


def nippur_register():
    """the Nippur record's register rows (data/build_records.nippur)"""
    s = _src('sources', 'hafford_nippur_balance_pan_weights_opencontext.csv'); w = s[s['Has type [Label]'] == 'weight']; c = w['Condition'].fillna('').str.strip()
    return w[~(c.str.contains('broken', case=False) & ~c.isin(['broken and glued', 'broken, pieces preserved']))]


def entry_facts():
    """the descriptive counts of the supplement's record entries, per record: {record: {fact: dict(value, what)}}"""
    import pandas as pd, collections
    C = collections.Counter; out = {}
    # Ur: Hafford 2012 appendix (the record is every row)
    u = _src('sources', 'hafford_2012_ur_weights_parsed.csv'); assert np.array_equal(u.mass_g.values, _rec('ur').mass.values)
    spot = u.rest.fillna('').astype(str).str.split('|').str[0].str.strip(); has = spot != ''
    dq, rj = spot.str.startswith('Diqdiqqeh'), spot.str.startswith('Reijibeh')
    out['ur'] = dict(rows=F(int(len(u)), 'rows of the appendix (the record)'), find_spot=F(int(has.sum()), 'rows with a find-spot (provenance field not empty)'),
                     outside=F(int((dq | rj).sum()), 'rows with a find-spot outside the site (Diqdiqqeh or Reijibeh)'),
                     outside_pct=F(float(100*(dq | rj).sum()/has.sum()), 'outside the site, % of the rows with a find-spot'),
                     diqdiqqeh=F(int(dq.sum()), 'from Diqdiqqeh'), diqdiqqeh_queried=F(int((spot == 'Diqdiqqeh?').sum()), 'of them queried (Diqdiqqeh?)'),
                     reijibeh=F(int(rj.sum()), 'from Reijibeh'))
    # Nippur: the register rows of the record
    r = nippur_register(); assert np.array_equal(r['Weight (g)'].values, _rec('nippur').mass.values)
    late = r['Early Date (BCE/CE)'] >= -1000
    out['nippur'] = dict(late_rows=F(int(late.sum()), 'rows from first-millennium or later contexts (register Early Date from 1000 BC on: %s)' % ', '.join(r.Period[late].astype(str))),
                         akrawi=F(int((r['Weighed by'] == 'Akrawi').sum()), "rows weighed by T. Akrawi (register field `Weighed by')"))
    # Europe: Ialongo's database, the kept rows (= the record)
    e = _src('sources', 'ialongo_lago_2024_european_balance_weights.csv'); w = e[e.decision == 'keep']
    assert np.array_equal(w.mass_g.values, _rec('europe').mass.values); wr = w[w.mass_g > .5]; om = wr.order_of_magnitude
    T = lambda o, t: int(((om == o) & (wr.type == t)).sum()); win = wr[(wr.mass_g >= 7) & (wr.mass_g <= 200)]
    out['europe'] = dict(rows=F(int(len(w)), 'rows'), read=F(int(len(wr)), 'read (above 0.5 g)'), mina_read=F(int((om == 'mina').sum()), "read, of the mina range (`order of magnitude')"),
                         shekel_read=F(int((om == 'shekel').sum()), 'read, of the shekel range'), shekel_rows=F(int((w.order_of_magnitude == 'shekel').sum()), 'rows of the shekel range (the database)'),
                         shekel_below_floor=F(int(((w.order_of_magnitude == 'shekel') & (w.mass_g <= .5)).sum()), 'shekel-range rows at or below the 0.5 g floor'),
                         fragmented=F(int((w.condition == 'fragmented').sum()), "rows whose condition (from the book's catalogue) is 'fragmented'"),
                         disc=F(T('shekel', 'Disc'), 'read, discs (shekel range)'), parallelepiped=F(T('shekel', 'Parallelepiped'), 'read, parallelepipeds (shekel range)'),
                         sphere=F(T('shekel', 'Sphere'), 'read, spheres (shekel range)'), sphendonoid=F(T('shekel', 'Sphendonoid'), 'read, sphendonoids (shekel range)'),
                         kannelurenstein=F(T('mina', 'Kannelurensteine'), 'read, Kannelurensteine (mina range)'), piriform=F(T('mina', 'Piriform'), 'read, piriform (mina range)'),
                         other_hanging=F(T('mina', 'Other Hanging Weights'), 'read, other hanging weights (mina range)'),
                         types_by_range=F({o: sorted(set(wr.type[om == o])) for o in ('shekel', 'mina')}, 'the types of each range (every type in one range only)'),
                         window_7_200=F(int(len(win)), 'read, within 7-200 g (the record\'s window)'), window_hanging=F(int((win.order_of_magnitude == 'mina').sum()), 'of them hanging weights (mina range)'))
    assert not set(wr.type[om == 'shekel']) & set(wr.type[om == 'mina'])
    # Kaupang: Pedersen's appendix
    k = _src('sources', 'pedersen_2008_kaupang_weights_parsed.csv'); keep = (k.site == 'Kaupang') & (k.uncertain.fillna('') != 'X') & k.mass_g.notna()
    kk = k[keep]; assert np.array_equal(kk.mass_g.values, _rec('kaupang').mass.values)
    out['kaupang'] = dict(sites=F({a: int(b) for a, b in C(k.site).items()}, 'rows of the appendix by site'), huseby=F(int((k.site == 'Huseby').sum()), 'Huseby rows (out)'),
                          lead_read=F(int(((kk.material == 'Lead') & (kk.mass_g > .5)).sum()), 'read (above 0.5 g), of lead'), lead=F(int((kk.material == 'Lead').sum()), 'of the record, of lead'),
                          materials_read=F({a: int(b) for a, b in C(kk.material[kk.mass_g > .5]).items()}, 'read, by material'))
    # Mesopotamia MBA without Ur and Nippur: per site
    m = _rec('meso_mba_rest'); mr = m[m.mass > .5]
    out['meso_mba_rest'] = dict(rows=F(int(len(m)), 'rows'), read=F(int(len(mr)), 'read (above 0.5 g)'), sites_read=F({a: int(b) for a, b in C(mr.group).items()}, 'read, by site (S01 site)'),
                                sites_rows=F({a: int(b) for a, b in C(m.group).items()}, 'rows, by site'))
    # Aegean LBA: per site
    a = _rec('aegean_lba'); ca = C(a.group); wrecks = ['Uluburun', 'Cape Gelydonia']; top = ['Akrotiri', 'Ayia Irini', 'Knossos', 'Tylissos', 'Mochlos']
    others = sorted(g for g in ca if g not in wrecks + top)
    out['aegean_lba'] = dict(n=F(int(len(a)), 'objects'), wrecks=F(int(sum(ca[g] for g in wrecks)), 'from the wrecks (Uluburun, Cape Gelidonya)'),
                             uluburun=F(ca['Uluburun'], 'Uluburun'), cape_gelidonya=F(ca['Cape Gelydonia'], "Cape Gelidonya (S01 'Cape Gelydonia')"),
                             aegean_sites=F(int(len(a) - sum(ca[g] for g in wrecks)), 'from the Aegean sites'),
                             sites=F({g: ca[g] for g in top}, 'the five largest Aegean sites'), other_entries=F(len(others), 'other site entries: ' + ', '.join(others)))
    # stone circles: Barnatt and Moir's appendix
    b = pd.read_csv(os.path.join(data.HERE, 'sources', 'barnatt_moir_1984_stone_circle_diameters_parsed.csv'), dtype={'diam_msb_ft': str, 'diam_1955_ft': str})   # as printed
    A_ = b[(b.my_class == 'A') & (b.circle == 1)]; c = A_[A_.diam_msb_ft.notna()]
    assert np.allclose(10*c.diam_msb_ft.astype(float).values, _rec('stone_circles_A').mass.values)      # the record is in tenths of a foot
    whole = c.site[~c.diam_msb_ft.str.contains('.', regex=False)].tolist(); gs = c[(c.in_1955 == 1) & (c.in_msb_star == 1)]
    out['stone_circles_A'] = dict(rows=F(int(len(b)), 'rows of the appendix'), n=F(int(len(c)), 'class A circles with a 1967 (MSB) diameter: the record'),
                                  printed_whole=F(len(whole), '1967 diameters printed to whole feet (no decimal in the parse of the print): ' + ', '.join(whole)),
                                  flagged_1955=F(int(c.in_1955.sum()), "flagged as in Thom's 1955 set"), not_flagged=F(int((c.in_1955 == 0).sum()), 'not flagged'),
                                  class_A_in_1955=F(int(A_.in_1955.sum()), 'class A circles flagged as in the 1955 set'),
                                  in_1955_no_1967=F(int(((A_.in_1955 == 1) & A_.diam_msb_ft.isna()).sum()), 'of them with no 1967 diameter: ' + ', '.join(A_.site[(A_.in_1955 == 1) & A_.diam_msb_ft.isna()])),
                                  msb_star=F(int(A_.in_msb_star.sum()), 'class A circles in MSB* (Table 2)'),
                                  msb_star_and_1955=F(gs.site.tolist(), 'in MSB* and flagged 1955 (1955 / 1967 diameter: %s)' % ', '.join('%s / %s' % (x, y) for x, y in zip(gs.diam_1955_ft, gs.diam_msb_ft))))
    # Diyala: the units its inscribed weights imply (Dataset S01)
    s = _src(*S01); d = s[(s.system == 'Mesopotamia') & (s.phase == 'EBA') & s.site.isin(['Tell Asmar', 'Khafajeh']) & s.inscription.notna() & (s.inscription > 0)]
    v = (d.mass_g/d.inscription).values; big = d.mass_g.values == 185.73; sh = (v >= 8.3/1.08) & (v <= 8.4*1.08)
    out['meso_eba_diyala'] = dict(inscribed=F(int(len(d)), 'inscribed weights'), median_unit=F(float(np.median(v)), 'median implied unit (g)'),
                                  coded3_unit=F(float(v[big][0]), 'the unit implied by the 185.73 g weight coded 3 (g)'), coded3_inscription=F(float(d.inscription.values[big][0]), 'its code'),
                                  shekel_like=F(int(sh.sum()), 'implied units within 8 % of the documented shekel of 8.3-8.4 g (7.69-9.07 g)'),
                                  shekel_like_median=F(float(np.median(v[sh])), 'their median implied unit (g)'),
                                  outside=F(sorted(float(x) for x in v[~sh]), 'the implied units outside (g)'))
    # inset weights: the catalogue's rows with a mass, by region
    h = _src('sources', 'hadley_etal_2025_inset_lead_weights_catalogue_ads.csv'); h = h[h['Weight (g)'].notna()]
    assert np.array_equal(h['Weight (g)'].values, _rec('inset_weights').mass.values); area = h['County or broad area'].fillna('')
    reg = {k: int(area.isin(v).sum()) for k, v in INSET_REGIONS.items()}; reg['English county'] = int(len(h) - sum(reg.values()))
    out['inset_weights'] = dict(n=F(int(len(h)), 'rows with a mass (the record)'), regions=F(reg, "by `County or broad area' (England = every place value not listed in INSET_REGIONS)"),
                                england=F(reg['English county'] + reg['unknown'], 'English county or unknown find-spot (Hadley et al.\'s 273 from England)'))
    # Ebla: Archi's Table I weights in the record (the catalogue matching of the 73 rows)
    eb = pd.read_csv(os.path.join(data.HERE, 'sources', 'ebla_eb_catalogue_match_archi1987.csv'))
    assert np.array_equal(eb.sort_values('s01_row').mass_g.values, _rec('meso_eba_ebla').mass.values)
    out['meso_eba_ebla'] = dict(n=F(int(len(eb)), 'rows (S01 Ebla EBA)'), archi_table1=F(int(eb.archi1987_table1.notna().sum()), "rows matched (by mass, to Ascalone and Peyronel's catalogue) to a weight of Archi's (1987) Table I (27 weights)"))
    # Aegean EBA: the sites whose spools Rahmstorf weighed
    ae = _rec('aegean_eba'); ce = C(ae.group)
    out['aegean_eba'] = dict(n=F(int(len(ae)), 'objects'), spool_sites=F(int(sum(ce[g] for g in RAHMSTORF_SPOOL_SITES)), 'from the sites whose spools Rahmstorf weighed (%s)' % ', '.join('%s %d' % (g, ce[g]) for g in RAHMSTORF_SPOOL_SITES)))
    # Agora: the stater column
    ag = pd.read_csv(os.path.join(data.HERE, 'sources', 'agora_lead_weights', 'agora_lead_weights_with_tampered.csv'))
    assert np.array_equal(ag.mass[~ag.tampered].values, _rec('agora_lead_weights').mass.values)
    out['agora_lead_weights'] = dict(rows=F(int(len(ag)), 'rows of the table'), tampered=F(int(ag.tampered.sum()), 'marked as tampered (out)'),
                                     stater_median=F(float(ag.stater_or_dimnoun_g[~ag.tampered].median()), 'median of the stater column, the 50 kept rows (g)'),
                                     stater_median_all=F(float(ag.stater_or_dimnoun_g.median()), 'the same with the two tampered rows (g)'))
    # Mesopotamia MBA whole: its Ur rows and its Nippur rows against the records of Ur and Nippur
    mb = s[(s.system == 'Mesopotamia') & (s.phase == 'MBA')]; assert np.array_equal(mb.mass_g.values, _rec('meso_mba').mass.values)
    nip = C(mb.mass_g[mb.site == 'Nippur'].round(3)); regc = C(r['Weight (g)'].round(3)); un = nip - regc; left = regc - (nip - un); near = []
    for x in sorted(un.elements()):
        y = min(left.elements(), key=lambda z: abs(z - x)); left[y] -= 1
        near.append(dict(s01=x, register=y, diff=round(abs(x - y), 3), labels=r.Label[r['Weight (g)'].round(3) == y].str.replace('Cat # ', '').tolist()))
    out['meso_mba'] = dict(n=F(int(len(mb)), 'objects'), ur_rows=F(int((mb.site == 'Ur').sum()), 'Ur rows'),
                           ur_equal=F(bool(C(mb.mass_g[mb.site == 'Ur'].round(3)) == C(_rec('ur').mass.round(3))), "the Ur rows' masses equal the Ur record's (Hafford's appendix), as a multiset"),
                           nippur_rows=F(int(sum(nip.values())), 'Nippur rows'), nippur_in_record=F(int(sum(nip.values()) - sum(un.values())), 'of them at a mass of a Nippur record row (multiset match)'),
                           nippur_differ=F(near, 'the others, matched to the nearest unmatched Nippur record row (register mass, label)'))
    return out


def declared_disjoint():
    """every record of the declared set rebuilt from its source table's rows, checked equal to its CSV; the pairs of records on one
    source table share no row; no record uses the rows of a compiled table (S01) that duplicate another declared record's source"""
    import pandas as pd
    s = _src(*S01); sys_, ph = s.system, s.phase
    S01_RULES = {'meso_mba_rest': (sys_ == 'Mesopotamia') & (ph == 'MBA') & ~s.site.isin(['Ur', 'Nippur']),
                 'meso_eba_ebla': (sys_ == 'Mesopotamia') & (ph == 'EBA') & (s.site == 'Ebla EBA'),
                 'meso_eba_diyala': (sys_ == 'Mesopotamia') & (ph == 'EBA') & s.site.isin(['Tell Asmar', 'Khafajeh']),
                 'aegean_eba': (sys_ == 'Aegean-Anatolia') & (ph == 'EBA'), 'aegean_lba': (sys_ == 'Aegean-Anatolia') & (ph == 'LBA'), 'harappa': sys_ == 'Indus Valley'}
    rows = {n: ('S01', np.flatnonzero(q.values), s.mass_g.values[q.values]) for n, q in S01_RULES.items()}
    one = lambda n, f, keep, vals: rows.__setitem__(n, (f, np.flatnonzero(np.asarray(keep)), np.asarray(vals, float)[np.asarray(keep)]))
    u = _src('sources', 'hafford_2012_ur_weights_parsed.csv'); one('ur', 'hafford_2012_ur', np.ones(len(u), bool), u.mass_g)
    o = _src('sources', 'hafford_nippur_balance_pan_weights_opencontext.csv'); one('nippur', 'hafford_nippur_register', o.index.isin(nippur_register().index), o['Weight (g)'])
    e = _src('sources', 'ialongo_lago_2024_european_balance_weights.csv'); one('europe', 'ialongo_lago_2024', e.decision == 'keep', e.mass_g)
    k = _src('sources', 'pedersen_2008_kaupang_weights_parsed.csv'); one('kaupang', 'pedersen_2008', (k.site == 'Kaupang') & (k.uncertain.fillna('') != 'X') & k.mass_g.notna(), k.mass_g)
    h = _src('sources', 'hadley_etal_2025_inset_lead_weights_catalogue_ads.csv'); one('inset_weights', 'hadley_2025', h['Weight (g)'].notna(), h['Weight (g)'])
    b = _src('sources', 'barnatt_moir_1984_stone_circle_diameters_parsed.csv'); one('stone_circles_A', 'barnatt_moir_1984', (b.my_class == 'A') & (b.circle == 1) & b.diam_msb_ft.notna(), 10*b.diam_msb_ft)
    p = _src('sources', 'pakkanen_2013_erechtheion_IG_I3_474_blocks.csv'); one('erechtheion', 'pakkanen_2013', np.ones(len(p), bool), 100*p.measured_m)
    g = _src('sources', 'petrie_1926_gezer_weights_parsed.csv'); one('petrie_gezer', 'petrie_1926_gezer', np.ones(len(g), bool), g.grains)
    rb = _src('sources', 'rib_roman_weights', 'rib_roman_weights.csv'); one('rib_roman_weights', 'rib_ii_2412', ~rb.rib.isin(['RIB II 2412.17', 'RIB II 2412.93', 'RIB II 2412.102']), rb.mass)
    ag = _src('sources', 'agora_lead_weights', 'agora_lead_weights_with_tampered.csv'); one('agora_lead_weights', 'lang_crosby_1964', ~ag.tampered, ag.mass)
    br = _src('sources', 'bronze_rings_ribs', 'bronze_rings_ribs.csv'); one('bronze_rings_ribs', 'kuijpers_popa_2021', np.ones(len(br), bool), br.mass)
    assert sorted(rows) == sorted(declared.DECLARED), set(declared.DECLARED) ^ set(rows)
    for n, (f, i, v) in rows.items():         # the rebuilt rows are the record (Gezer's CSV holds the grains to 0.1)
        x = _rec(n).mass.values.astype(float); assert len(x) == len(v) and np.allclose(x, v, atol=0.06, rtol=0), n
    shared = [dict(a=a, b=c, source=rows[a][0], rows=int(len(np.intersect1d(rows[a][1], rows[c][1]))))
              for j, a in enumerate(sorted(rows)) for c in sorted(rows)[j + 1:] if rows[a][0] == rows[c][0]]
    dup = {'Ur (= Hafford 2012, the record ur)': np.flatnonzero((s.site == 'Ur').values), 'Nippur (= Hafford\'s register, the record nippur)': np.flatnonzero((s.site == 'Nippur').values),
           'Europe (= Ialongo\'s database, the record europe)': np.flatnonzero((sys_ == 'Europe').values)}
    dup_used = {k: int(sum(len(np.intersect1d(v, i)) for f, i, _ in rows.values() if f == 'S01')) for k, v in dup.items()}
    ok = all(d['rows'] == 0 for d in shared) and not any(dup_used.values())
    return dict(value=bool(ok), what='no two records of the declared set share an object: compared by source rows (each record rebuilt from its source '
                'table and checked equal to its CSV value by value); records on different source tables are taken as disjoint where the tables '
                'describe different objects, and the S01 rows that duplicate another declared source are used by no record',
                sources={n: dict(source=f, rows=int(len(i))) for n, (f, i, _) in sorted(rows.items())}, pairs_on_one_source=shared, s01_duplicate_rows_used=dup_used)


if __name__ == '__main__':
    A = args(__doc__); out = {}
    import pandas as pd
    t = pd.read_csv(os.path.join(data.HERE, 'sources', 'ialongo_hermann_rahmstorf_2021_pnas_sd01_balance_weights.csv'))
    k = int((t['inscription'].notna() & (t['inscription'] > 0)).sum()); out['inscribed'] = dict(groups=declared.inscribed(), dataset_rows=int(len(t)), inscribed_rows=k, share=k/len(t))
    print('inscribed: %d of the %d weights of the dataset (%.1f %%)' % (k, len(t), 100*k/len(t)))
    for g, v in out['inscribed']['groups'].items(): print('  %-40s %3d inscribed, implied unit %.2f g (%.2f-%.2f)' % (g, v['n'], v['median'], v['q25'], v['q75']))
    out['composition'] = {}
    for name in ('meso_eba_diyala', 'harappa'):
        g = data.table(name)['group'].astype(str).value_counts().to_dict(); out['composition'][name] = {k: int(v) for k, v in g.items()}
        print('composition %-16s %s (%d)' % (name, ', '.join('%s %d' % kv for kv in sorted(g.items())), sum(g.values())))
    P = {n: dict(n=int(len(data.load(n))), share=largest_pile_share(data.load(n))) for n in REC}; out['largest_pile'] = P
    for n, v in sorted(P.items(), key=lambda kv: kv[1]['n']): print('largest 2 %% pile %-22s n %5d  %.1f %%' % (n, v['n'], 100*v['share']))
    R = A.cfg.tau; out['chaining'] = {}
    for fam in ('flat_std@900', 'flat_std@3000', 'L1@3000', 'NL:smooth@900', 'NL:piles@900', 'NL:smooth@3000', 'NL:piles@3000'):
        s = [largest_run_share(simulate.record(fam, FIRST + r)[0], R) for r in range(20)]
        out['chaining'][fam] = dict(median=float(np.median(s)), lo=float(min(s)), hi=float(max(s)), records=20)
        print('chaining %-12s largest run holds %.1f %% of the objects (median of 20; %.1f-%.1f %%)' % (fam, 100*np.median(s), 100*min(s), 100*max(s)))
    out['chaining_records'] = {n: largest_run_share(data.load(n), R) for n in REC}
    FROZEN = {}                                                              # pattern jitter frozen: its copies equal the record (p = 1), level records as drawn
    for r in studies.load('level_pattern_jitter') or []:
        c = r['job'][0]
        if c in ('flat_std@900', 'flat_std@3000', 'flatwide@3000', 'L1@3000'): v = FROZEN.setdefault(c, [0, 0]); v[1] += 1; v[0] += r['steps'][0]['p'] >= .999
    out['pattern_jitter_frozen'] = {c: dict(frozen=v[0], records=v[1]) for c, v in FROZEN.items()}
    for c, v in sorted(FROZEN.items()): print('pattern jitter frozen %-14s %d of %d records' % (c, *v))
    S = {}                                                              # the share of a dense family's planted system in its bulk (the largest run), 40 records
    for c in ('S:NL:smooth:0.2:0.01@900', 'S:NL:piles:0.2:0.01@900', 'S:NL:smooth:0.2:0.01@3000', 'S:NL:piles:0.2:0.01@3000'):
        sh = []
        for r in range(40):
            x, tr = simulate.record(c, FIRST + r); y = np.log(np.sort(x)); cut = np.where(np.diff(y) > R)[0]; e = np.r_[0, cut + 1, len(y)]; k = int(np.argmax(np.diff(e)))
            lo, hi = np.exp(y[e[k]]), np.exp(y[e[k + 1] - 1]); sh.append(float(np.mean((tr['system'] >= lo) & (tr['system'] <= hi))))
        S[c] = dict(median=float(np.median(sh)), q25=float(np.quantile(sh, .25)), q75=float(np.quantile(sh, .75)), records=40)
        print('dense system in the bulk %-28s median %.0f %% (quartiles %.0f-%.0f %%)' % (c, 100*S[c]['median'], 100*S[c]['q25'], 100*S[c]['q75']))
    out['dense_system_in_bulk'] = S
    for n, v in sorted(out['chaining_records'].items(), key=lambda kv: kv[1]): print('chaining %-22s largest run holds %.1f %% of the objects' % (n, 100*v))
    W = {}
    for n in REC:
        x = np.asarray(data.load(n), float); d = [len(repr(float(v)).split('.')[1].rstrip('0')) for v in x]
        step = 10.0**(-float(np.median(d))); W[n] = dict(step=step, median=float(np.median(x)), ratio=float(np.median(x)/step))
    out['written_step'] = W; m = min(W, key=lambda k: W[k]['ratio'])
    print('written step: the smallest ratio of median value to typical step is %.0f (%s)' % (W[m]['ratio'], m))
    L = np.sort(log_lines(A.cfg.lineset)); H = np.log(2)/2; w = np.log(1.02); g0 = np.linspace(0, H, 3000)
    share = max(float((np.min(np.abs((a + g0)[:, None] - L[None, :]), axis=1) <= w).mean()) for a in np.linspace(L.min(), L.max() - H, 4000))
    out['line_share'] = dict(window=0.02, cell_octaves=0.5, max_share=share); print('line share: at most %.1f %% of a half-octave cell lies within 2 %% of a line' % (100*share))
    x = np.asarray(data.load('agora_lead_weights'), float); U = np.sqrt(882*924); k = int(((x >= 7/8.33*U) & (x <= 200/8.33*U)).sum())
    out['agora_window'] = dict(unit=U, kept=k, n=int(len(x))); print('agora: the told form keeps %d of %d weights' % (k, len(x)))
    E = entry_facts(); out.update(E)
    for n, fs in E.items():
        for f, v in fs.items(): print('%-20s %-20s %s' % (n, f, json.dumps(v['value']) if not isinstance(v['value'], float) else '%.4g' % v['value']))
    out['declared_disjoint'] = declared_disjoint(); print('declared set: no two records share an object: %s (pairs on one source: %s; S01 duplicate rows used: %s)'
          % (out['declared_disjoint']['value'], ', '.join('%s/%s %d' % (d['a'], d['b'], d['rows']) for d in out['declared_disjoint']['pairs_on_one_source']), out['declared_disjoint']['s01_duplicate_rows_used']))
    studies.save(out_name('record_facts', A), [dict(job=['facts'], **out)])
