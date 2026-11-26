"""THE RECORDS FROM THEIR SOURCE TABLES.

A record is its source table as published, filtered only by that table's own object-level fields (condition;
identification as a weight / doubtful; period or region where the table has such a column and the record is defined by it),
plus the record's floor (records.json `lo`, read as mass > lo).  Compiled datasets (PNAS Dataset S01) are the source table, their
groups as released.  This script builds the records below from their parsed source tables, in the table's own row order, and asserts
the counts (rows / rows above the floor).  The other records are written by their own parsers (ur: hafford_ur_pipeline;
stone_circles_A: barnatt_moir_pipeline; europe: sources/ialongo_lago_2024_european_balance_weights.py; petrie_gezer:
petrie_pipeline) or taken as the source tables give them (meso_mba, meso_mba_rest, meso_eba_diyala, aegean_eba, aegean_lba,
harappa: Dataset S01; agora_lead_weights, bronze_rings_ribs: their parses in sources/<record>/; erechtheion); the counts
of europe and agora_lead_weights are checked here.  Run from the package root:
    python symmetros/datasets/build_records.py"""
import os, numpy as np, pandas as pd
D = os.path.dirname(os.path.abspath(__file__))
P = lambda *a: os.path.join(D, *a)
S01 = P('sources', 'ialongo_hermann_rahmstorf_2021_pnas_sd01_balance_weights.csv')
LO = 0.5                                     # the floor of every record written here (records.json lo)


def write(name, mass, group=None, n=None, n_read=None):
    mass = np.asarray(mass, float); assert len(mass) == n and (mass > LO).sum() == n_read, (name, len(mass), (mass > LO).sum())
    t = pd.DataFrame({'mass': mass}) if group is None else pd.DataFrame({'mass': mass, 'group': list(group)})
    t.to_csv(P('records', name + '.csv'), index=False); print('%-20s %4d rows, %4d read' % (name, n, n_read)); return mass


def nippur():
    """Hafford 2013, Open Context register (299 rows).  Identification: `Has type [Label]` = weight (251).  Condition: the free-text
    `Condition` says broken with a loss or a missing part (18 out); the two repaired whole pieces ("broken and glued", "broken, pieces
    preserved") stay.  No period cut (the record is the site); pierced pieces, eggs and spheres catalogued as weights stay."""
    s = pd.read_csv(P('sources', 'hafford_nippur_balance_pan_weights_opencontext.csv')); assert len(s) == 299
    w = s[s['Has type [Label]'] == 'weight']; assert len(w) == 251
    c = w['Condition'].fillna('').str.strip()
    broken = c.str.contains('broken', case=False) & ~c.isin(['broken and glued', 'broken, pieces preserved'])
    assert c.str.contains('broken', case=False).sum() == 20 and broken.sum() == 18
    m = write('nippur', w['Weight (g)'][~broken].values, n=233, n_read=233); assert (m < 100).sum() == 202
    return m


def two_hn(nip):
    """CONSTRUCTED: the union of the two records, every Indus Valley weight (S01) and every Nippur weight (the record nippur), no
    subsampling and no mass limit; column group = source."""
    i = pd.read_csv(S01); ind = i[i.system == 'Indus Valley'].mass_g.values
    assert len(ind) == 408 and len(nip) == 233
    write('two_hn', np.r_[ind, nip], ['Indus']*len(ind) + ['Nippur']*len(nip), n=641, n_read=641)


def ebla():
    """S01, Mesopotamia EBA as released, the site 'Ebla EBA' (73); S01 has no condition or identification column; group = site"""
    s = pd.read_csv(S01); eba = s[(s.system == 'Mesopotamia') & (s.phase == 'EBA')]; ebla = eba[eba.site == 'Ebla EBA']
    write('meso_eba_ebla', ebla.mass_g.values, ebla.site.values, n=73, n_read=73)


def inset_weights():
    """Hadley et al. 2025, ADS catalogue (392 rows): every row with a mass (340); the catalogue has no condition or identification
    field, and its scope is Britain and Ireland, so no region cut"""
    c = pd.read_csv(P('sources', 'hadley_etal_2025_inset_lead_weights_catalogue_ads.csv')); assert len(c) == 392
    write('inset_weights', c['Weight (g)'].dropna().values, n=340, n_read=340)


def kaupang():
    """Pedersen 2008, Appendix 1 (414 rows): `site` = Kaupang (the 4 Huseby rows out); `uncertain` = X out (his column for doubtful
    weights); every `change` grade (Little/Some/Much: corrosion and damage, no 'complete' value); with a mass"""
    k = pd.read_csv(P('sources', 'pedersen_2008_kaupang_weights_parsed.csv')); assert len(k) == 414
    keep = (k.site == 'Kaupang') & (k.uncertain.fillna('') != 'X') & k.mass_g.notna()
    assert ((k.site == 'Kaupang') & (k.uncertain == 'X') & k.mass_g.notna()).sum() == 32
    write('kaupang', k.mass_g[keep].values, n=376, n_read=375)


def rib_roman_weights():
    """RIB II 2412.5-119, online item pages (115 entries; parsed in sources/rib_roman_weights/rib_roman_weights.csv: the 104 with a
    mass stated in `Dimensions`, the 'c.' estimates and unweighed entries left out, see its README).  The item-page field `Condition`:
    out where it states loss or breakage (2412.17 loss of one-fifth, 2412.93 rim broken away, 2412.102 iron loop missing)"""
    r = pd.read_csv(P('sources', 'rib_roman_weights', 'rib_roman_weights.csv')); assert len(r) == 104
    out = {'RIB II 2412.17': 'loss', 'RIB II 2412.93': 'broken away', 'RIB II 2412.102': 'missing'}
    for rib, word in out.items(): assert word in r.condition[r.rib == rib].item(), rib
    write('rib_roman_weights', r.mass[~r.rib.isin(list(out))].values, n=101, n_read=101)


def unchanged():
    """the records written elsewhere: their counts"""
    for name, n, nr in (('europe', 611, 598), ('agora_lead_weights', 50, 50)):
        m = pd.read_csv(P('records', name + '.csv')).mass.astype(float); assert len(m) == n and (m > LO).sum() == nr, name
        print('%-20s %4d rows, %4d read (checked)' % (name, n, nr))


if __name__ == '__main__':
    two_hn(nippur()); ebla(); inset_weights(); kaupang(); rib_roman_weights(); unchanged()
