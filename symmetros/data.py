"""The records: symmetros/datasets/records.json (range, unit of measurement, source per record) and symmetros/datasets/records/<name>.csv (a column
`mass`, and `group` where the publication gives the find spot or source).  Set SYMMETROS_DATA to read them from elsewhere.

    names()          every record
    load(name)       the record's values within its declared range, sorted (what the test reads); load(name, group): one group of it
    table(name)      the same objects as a DataFrame (mass, group), sorted by mass
    meta(name)       the record's entry in records.json
    mixture(a, b, rep)   objects of two records mixed: a constructed record whose two systems are known"""
import os, json, zlib, numpy as np
HERE = os.environ.get('SYMMETROS_DATA', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'datasets'))


def names(): return list(json.load(open(os.path.join(HERE, 'records.json'))))


def meta(name): return json.load(open(os.path.join(HERE, 'records.json')))[name]


def table(name):
    import pandas as pd
    m = meta(name); t = pd.read_csv(os.path.join(HERE, 'records', name + '.csv')); t['mass'] = t['mass'].astype(float)
    lo, hi = m['lo'] or 0, m['hi'] or t['mass'].max()*1.001
    t = t[(t['mass'] > lo) & (t['mass'] < hi)]
    if 'group' not in t: t['group'] = ''
    return t[['mass', 'group']].sort_values('mass', kind='stable').reset_index(drop=True)


def load(name, group=None):
    """the record's values within its declared range, sorted; group: only the objects of that group (a site, where the record has groups)"""
    t = table(name); return np.sort((t if group is None else t[t['group'].astype(str) == str(group)])['mass'].values)


def mixture(a, b, rep, n=150):
    """A CONSTRUCTED record: n objects of record a and n of record b, each drawn at random without replacement (a fixed function of
    the two names and rep), sorted.  Real objects, a known composition: two records of different standards give a record of two
    systems, two records of one standard a record of one"""
    rng = np.random.default_rng([zlib.crc32(('%s+%s' % (a, b)).encode()), int(rep)]); xa, xb = load(a), load(b)
    return np.sort(np.concatenate([rng.choice(xa, min(n, len(xa)), replace=False), rng.choice(xb, min(n, len(xb)), replace=False)]))

