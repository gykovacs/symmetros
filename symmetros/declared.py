"""THE DECLARATIONS: which records are read, how they are named, what the literature documents for them, and the documented-unit check.

The records: each is its source table as published, filtered only by the table's own object-level fields (data/build_records.py), and no
two share an object.
  - Ur and Nippur are Hafford's site publications (2012, 2013); the Mesopotamian MBA record of Ialongo et al. (2021) is read without its
    Ur and Nippur rows.
  - The Mesopotamian EBA record is read as its two sites, Ebla and the Diyala (Tell Asmar, Khafajah), for which the literature gives
    different standards (the Syrian 7.8 g and the Mesopotamian 8.3 g).
  - Kaupang is Pedersen's Appendix 1, the Kaupang rows less his Uncertain = X.
  - Constructed: two_hn, the union of the Indus and the Nippur records, an illustration of the further step (its reading only); and the
    mixtures of two records (data.mixture), which measure the further step (MIXED, reproduce/16_mixtures.py).
Documented units: docs/documented_units.md (sources, pages, and whether the unit was inferred from these same objects)."""
import os, numpy as np
from fractions import Fraction
from .lines import SETS

DECLARED = ['meso_mba_rest', 'ur', 'nippur', 'meso_eba_ebla', 'meso_eba_diyala', 'aegean_eba', 'aegean_lba', 'europe', 'harappa', 'erechtheion',
            'stone_circles_A', 'inset_weights', 'kaupang', 'rib_roman_weights', 'agora_lead_weights', 'bronze_rings_ribs', 'petrie_gezer']
SET_ASIDE = []
CONSTRUCTED = ['two_hn']                                # a mixture of two records made for the purpose: a worked example, not a reading
MIXED = ['harappa', 'nippur', 'kaupang', 'europe', 'aegean_lba']       # the mixtures study: every pair of these (records in grams, read alone, disjoint)
MIXED_EXCLUDE = [('europe', 'aegean_lba')]          # units barely distinguishable (the European 9.4-10.2 g and the Levantine 9.2-9.3 g shekel, PNAS p. 4, found at 9.3 g in the wrecks, PNAS Fig. 3E): not two standards
MIXED_SAME = [('nippur', 'ur'), ('nippur', 'meso_mba_rest'), ('ur', 'meso_mba_rest')]      # pairs of one standard (the Mesopotamian shekel): one system expected
BESIDE = []
LENGTHS = {'erechtheion', 'stone_circles_A'}
NAMES = {'meso_mba_rest': 'Mesopotamia MBA, other sites', 'ur': 'Ur', 'nippur': 'Nippur', 'meso_eba_diyala': 'Diyala', 'meso_eba_ebla': 'Ebla (EBA)',
         'aegean_eba': 'Aegean EBA', 'aegean_lba': 'Aegean LBA', 'europe': 'Europe', 'harappa': 'Indus sites', 'erechtheion': 'Erechtheion',
         'stone_circles_A': 'stone circles', 'inset_weights': 'inset weights', 'kaupang': 'Kaupang', 'rib_roman_weights': 'Roman Britain',
         'agora_lead_weights': 'Athenian Agora', 'bronze_rings_ribs': 'ring and rib ingots', 'petrie_gezer': 'Gezer', 'two_hn': 'Indus + Nippur'}
SYSTEM = {'meso_mba_rest': 'Mesopotamian shekel', 'ur': 'Mesopotamian shekel', 'nippur': 'Mesopotamian shekel', 'meso_eba_diyala': 'Mesopotamian shekel',
          'meso_eba_ebla': 'Syrian shekel', 'aegean_eba': 'Aegean EBA unit', 'aegean_lba': 'Levantine shekel and Minoan unit', 'europe': 'European unit',
          'harappa': 'Indus unit', 'erechtheion': 'Doric-Pheidonic foot', 'stone_circles_A': 'megalithic yard', 'inset_weights': 'Norse øre', 'kaupang': 'Norse øre',
          'petrie_gezer': 'Egyptian qedet and Judahite shekel', 'rib_roman_weights': 'Roman libra', 'agora_lead_weights': 'Attic stater',
          'bronze_rings_ribs': 'ingot standard'}

# the documented units, in the record's own unit of measurement: (low, high, source, inferred from these objects?)
_SH = [(8.3, 8.4, 'Powell 1989 p. 509 (8.3-8.4 g); Hafford 2012 pp. 37-38 (8.3 g), p. 42 (in the range of 8.4 g)', 'partly')]
UNITS = {'meso_mba_rest': _SH, 'ur': _SH, 'nippur': [(8.3, 8.4, 'Powell 1989 p. 509 (8.3-8.4 g); Hafford 2005 p. 355 (c. 8.4 g), p. 366 (8.1-8.4 g)', 'partly')],
         'meso_eba_diyala': [(8.3, 8.4, 'Powell 1989 p. 509 (8.3-8.4 g, a norm in use from the late third millennium, later than these Early Dynastic weights; PNAS Fig. 3E: 8.2 g Tell Asmar, 8.5 g Khafajah)', 'no')],
         'meso_eba_ebla': [(7.8, 7.8, 'Archi 1987 pp. 47-53 (Table I: 27 weights of Palace G, EB IVA); Ascalone & Peyronel 2006 pp. 80-86', 'yes'), (9.4, 9.4, 'Archi 1987 pp. 49-51 (a shekel of about 9.4 g; "Levantine" in Ialongo 2025 p. 48)', 'yes'),
                           (11.75, 11.75, 'Archi 1987 pp. 50-51, 53 ("Anatolian" in Ialongo 2025 pp. 48-50)', 'yes')],
         'aegean_eba': [(9.3, 9.4, 'Rahmstorf 2003 pp. 294-295 (9.4 g); Alberti 2003 p. 608 (9.3-9.4 g)', 'partly'), (8.3, 8.4, 'Rahmstorf 2003 p. 295 (the Mesopotamian shekel of 8.33 g, tried tentatively for the remaining c. 30 % of his spools: "more evidence is needed")', 'partly')], 'aegean_lba': [(54.0, 68.0, 'Ialongo et al. 2021 p. 4 (the unit of ~54-68 g, from marked weights; the Aegean sites after Petruso 1992, the wreck weights after Pulak 2000, p. 6)', 'partly'),
                                (9.2, 9.4, 'Alberti 2003 pp. 625-626 (the Levantine shekel of the eastern cargoes, 9.2-9.4 g; the Uluburun weights, Pulak 2000)', 'partly')],      # the record holds the wrecks' weights as well: both standards are checked
         'europe': [(9.4, 10.2, 'Ialongo et al. 2021 p. 4 (9.4-10.2 g); see also Ialongo & Rahmstorf 2019 p. 118 (peaks at 9.5-10.2 g) and Ialongo 2025 pp. 56-57 (c. 9-10 g, best quanta 9.3-10.2 g)', 'yes'), (445.0, 445.0, 'Ialongo 2025 p. 57 (the mina)', 'yes')], 'harappa': [(13.4, 13.7, 'the union of Ialongo et al. 2021 p. 4 (13.4-13.6 g) and Miller 2013 Table 9.1 p. 165 (13.6-13.7 g, after Hemmy)', 'yes')],
         'erechtheion': [(32.36, 32.44, 'Pakkanen 2007 p. 109 (the Erechtheion foot, his revised length of the Doric-Pheidonic foot)', 'yes')], 'stone_circles_A': [(27.2, 27.2, 'Thom 1967 pp. 34, 43 (1 MY = 2.720 +- 0.003 ft)', 'yes')],
         'inset_weights': [(21.0, 24.0, 'Hadley et al. 2026 sec. 6 (the 21-24 g block of their histogram, which "would correspond to one øre")', 'yes')],
         'kaupang': [(3.75, 4.25, 'Pedersen 2008 p. 144 (the concentration at 4 g, +- 0.25 g, of the well-preserved weights; the punch-marked lead weights give 3.56-4.13 g, Tab. 6.13)', 'yes'), (24.0, 24.0, 'Pedersen 2008 p. 146', 'yes')],
         'petrie_gezer': [(174.9, 174.9, 'Kletter 1998 (the Judahite shekel, 11.33 g; 4 shekels = 5 Egyptian qedet, pp. 119-121)', 'partly'),
                          (140.0, 150.0, 'Petrie 1926 p. 13 (the qedet of 140-150 grains); at Gezer "the qedet greatly preponderate in every period" (p. 21)', 'partly')],      # both standards are checked
         'rib_roman_weights': [(325.5, 327.45, 'Frere & Tomlin 1991, RIB II 2412', 'no')],
         'agora_lead_weights': [(882.0, 924.0, 'Lang & Crosby 1964 pp. 3-4: the Solonian weight stater of 105 coin didrachms, for a drachm of 4.2-4.4 g (later standards: 1203 and 1308 g)', 'partly')],
         'bronze_rings_ribs': [(185.5, 195.5, 'Kuijpers & Popa 2021 pp. 4-5, 9: heavy ribs 185.5 g, rings 195.5 g (a perceptual standard proposed, by a similarity index)', 'yes')]}
UNITS['two_hn'] = _SH + UNITS['harappa']
TOL = .02                                               # the agreement tolerance: the narrowest line width
_RATIOS = np.unique(np.r_[np.array(SETS['core']), 1/np.array(SETS['core'])])


def match(name, u, tol=TOL, units=None):
    """the documented-unit check: (agrees?, text). u agrees when it lies within tol of a documented value (or range) times a line of the
    core set or its reciprocal; None for a record without a single documented unit"""
    best = None
    for lo, hi, src, circ in (UNITS.get(name, []) if units is None else units):
        for c in _RATIOS:
            v = u/c; e = 0.0 if lo <= v <= hi else (np.log(v/hi) if v > hi else np.log(v/lo))
            if best is None or abs(e) < abs(best[0]): best = (e, c, lo, hi)
    if best is None: return None, 'a mixture: no single documented unit'
    e, c, lo, hi = best; d = ('%g' % lo) if lo == hi else ('%g-%g' % (lo, hi))
    return abs(e) <= tol, '%s x %s (%+.1f %%)%s' % (d, Fraction(c).limit_denominator(200), 100*e, '' if abs(e) <= tol else ', not matched')


# the inscribed weights (Ialongo et al. 2021, Dataset S01, the column `inscription`: the number of units inscribed): mass / inscribed
INSCRIBED_GROUPS = {'Mesopotamia MBA (all)': dict(system='Mesopotamia', phase='MBA'),
                    'Mesopotamia MBA without Ur and Nippur': dict(system='Mesopotamia', phase='MBA', site_not=('Ur', 'Nippur')),
                    'Ur rows': dict(system='Mesopotamia', phase='MBA', site=('Ur',)), 'Nippur rows': dict(system='Mesopotamia', phase='MBA', site=('Nippur',)),
                    'Diyala (Tell Asmar, Khafajah)': dict(system='Mesopotamia', phase='EBA', site=('Tell Asmar', 'Khafajeh')),
                    'Aegean EBA': dict(system='Aegean-Anatolia', phase='EBA'), 'Aegean LBA': dict(system='Aegean-Anatolia', phase='LBA')}


def inscribed():
    """per group: the number of inscribed weights and the unit they imply (mass / inscribed units): median and quartiles"""
    import pandas as pd
    from .data import HERE
    t = pd.read_csv(os.path.join(HERE, 'sources', 'ialongo_hermann_rahmstorf_2021_pnas_sd01_balance_weights.csv'))
    t = t[t['inscription'].notna() & (t['inscription'] > 0)]; out = {}
    for g, q in INSCRIBED_GROUPS.items():
        s = t[(t['system'] == q['system']) & (t['phase'] == q['phase'])]
        if 'site' in q: s = s[s['site'].isin(q['site'])]
        if 'site_not' in q: s = s[~s['site'].isin(q['site_not'])]
        v = (s['mass_g']/s['inscription']).values
        out[g] = dict(n=int(len(v)), median=float(np.median(v)), q25=float(np.percentile(v, 25)), q75=float(np.percentile(v, 75)))
    return out
