"""The European record: the balance weights of Ialongo & Lago 2024, Supplementary Data 2 (= the database of
Ialongo 2025, Zenodo doi:10.5281/zenodo.13903718), with the condition, type, set and reconstruction of every object read from
the catalogue of Ialongo 2025 (chapter 5, pp. 73-137), whose numbers 1-714 are the row order of the database.
The rule (the authors' own selection): every balance weight with a mass in the database column 'Mass (complete
and reconstructed objects)' (611).  Writes data/sources/ialongo_lago_2024_european_balance_weights.csv (all 714 rows, the decision and its reason) and
data/records/europe.csv (columns mass, group = find site by the book's site number; the kept rows in catalogue order).  The rule is stated in
data/sources/ialongo_lago_2024_european_balance_weights.md.  Run from the package root:
    python data/sources/ialongo_lago_2024_european_balance_weights.py [--sd2 XLSX] [--book PDF]
Needs pdftotext (poppler)."""
import argparse, re, subprocess, collections
import pandas as pd

D = 'data/'
LIT = '/mnt/g/My Drive/workspaces/github/quantum_detection/literature/'
ap = argparse.ArgumentParser()
ap.add_argument('--sd2', default=D + 'external/ialongo_lago_2024/41562_2024_1926_MOESM4_ESM.xlsx')
ap.add_argument('--book', default=LIT + 'Ialongo_2025_WeightsAndBalancesBronzeAgeEurope_book.pdf')
a = ap.parse_args()
MASS = 'Mass (complete and reconstructed objects)'
PRINTED = -9                                   # printed page = pdf page - 9 (pdf 82 = p. 73)

# --- the catalogue, pdf pages 83-146 -----------------------------------------------------------------------------------
pages = subprocess.run(['pdftotext', '-f', '1', '-l', '146', a.book, '-'], capture_output=True, text=True, check=True).stdout.split('\f')
SKIP = ('S Fig', 'X Fig', 'W Fig', 'Weight and Value', 'Weight ', 'and Value', 'https://doi.org/10.5771', 'Open Access',
        '- https://www.nomos', '• Vol. 4', 'am 25.04.2025', 'Nicola Ialongo', '5 Typological catalogue')
text, pos_page = '', []
for pi in range(82, 146):
    for l in pages[pi].split('\n'):
        s = l.strip()
        if not s or s.startswith(SKIP) or re.fullmatch(r'\d{1,3}', s): continue
        if len(s) < 70 and re.search(r'vs\.? chronology\.?$', s): continue      # figure-caption tails
        if text.endswith('-') and not text.endswith(' -') and not re.match(r'\d{1,3}\.\s', s): text = text[:-1] + s
        else: text += '\n' + s
        pos_page.append((len(text), pi + 1))
heads = [(m.start(), m.group(1).title()) for m in re.finditer(r'\n5\.\d+\.\s+([A-Z][A-Z \-]+)\n', text)]
flat = re.sub(r'\s+', ' ', text)
varh = [(int(m.group(2)), int(m.group(3) or m.group(2)), m.group(1).strip().rstrip(':')) for m in re.finditer(
    r'((?:Sub-variant \d\.[A-Z]|Variant \d(?: or \d)?):[^():]{1,70}?|Unclassified objects)\s*\(cat\. no\. (\d+)(?:-(\d+))?\)', flat)]
ms = [(int(m.group(1)), m.start(), m.end()) for m in
      re.finditer(r'\n(\d{1,3})\.\s+(?=[A-ZÀ-Žā-ž“"\'Ā-ſ][^\[]{0,160}\[(?:site no\.|n/a))', text)]
COND = r'(Complete|Fragmented|Slightly chipped|Shapeless|Integrity cannot be determined|Worn|Overweight)'
# the headings 5.7 (double cone), 5.6 (cone) and 5.8 (octahedron) are printed together before entries 263-267 (p. 101-102);
# assigned by the site numbers each section lists: cone site 105 (Migennes), double cone 190/205, octahedron 192/202
TYPE_FIX = {263: 'Cone', 264: 'Double Cone', 265: 'Double Cone', 266: 'Octahedron', 267: 'Octahedron'}
cat = {}
for k, (n, s0, s1) in enumerate(ms):
    assert n not in cat and 1 <= n <= 714, n
    e = text[s1: ms[k + 1][1] if k + 1 < len(ms) else len(text)]
    cut = re.search(r'\n(5\.\d+\.\s+[A-Z]{3,}|(?:Sub-variant|Variant) [^\n]*\(cat\. no\.)', e)
    body = re.sub(r'\s+', ' ', e[:cut.start()] if cut else e).strip()
    r = dict(cat_no=n, book_pdf_page=next(p for L, p in pos_page if L >= s0))
    r['book_page'] = r['book_pdf_page'] + PRINTED
    r['type'] = [h for p, h in heads if p < s0][-1]
    if n in TYPE_FIX: r['type'] = TYPE_FIX[n]
    vv = [h for lo, hi, h in varh if lo <= n <= hi and not h.startswith('Sub-variant')]
    sv = [h for lo, hi, h in varh if lo <= n <= hi and h.startswith('Sub-variant')]
    r['variant'], r['subvariant'] = (vv[-1] if vv else ''), (sv[-1] if sv else '')
    m = re.match(r'(.*?)\s*\[(?:site no\.\s*(\d+)|n/a),\s*([^\]]*)\]', body)
    r['site_book'], r['site_no'], r['context_book'] = m.group(1), m.group(2) or '', m.group(3).strip()
    m = re.search(r'(Phase\s+[\d\-–/ ?]+?|Undetermined chronology)\s*\(([^)]*)\)', body)
    r['phase_book'] = m.group(1).replace('Phase', '').strip() if m else ''
    r['period_book'] = m.group(2).strip() if m else ''
    m = re.search(r'(?:Possibly part|Part) of a set of ([^(]*)\(cat\. no\.\s*([^)]*)\)', body)
    r['set'] = (m.group(1).strip() + ': ' + re.sub(r'\s+', '', m.group(2))) if m else ''
    b2 = re.sub(r'(\d),(\d{3})', r'\1\2', body)
    m = re.search(r'Mass:\s*(n/a|[\d.]+\s*g)(?:\s*\(([\d.]+)\s*g\))?', b2)
    r['mass_book_g'] = None if m.group(1) == 'n/a' else float(m.group(1).rstrip('g ').rstrip('.'))
    r['mass_preserved_g'] = float(m.group(2)) if m.group(2) else None     # "(in round brackets: original mass if reconstructed)"
    pre = body[:body.index('Mass:')]
    seg = re.split(r'\s[-–]\s', pre)[-1].strip().rstrip('. ')
    sent = [x.strip() for x in re.split(r'\.\s+', seg) if x.strip()]
    r['material'] = sent[-1] if sent else ''
    st = [x for x in sent[:-1] if re.search(COND, x)]
    r['condition_book'] = re.sub(r'^.*?(?=' + COND + ')', '', st[-1]) if st else ''
    r['remark_book'] = '. '.join(x for x in sent[:-1] if not re.search(COND + r'|^(Part|Possibly part) of a set|^Associations', x))
    r['entry_book'] = body
    cat[n] = r
assert sorted(cat) == list(range(1, 715)), 'catalogue entries missing'

# --- Supplementary Data 2 ---------------------------------------------------------------------------------------------
sd = pd.read_excel(a.sd2)
assert len(sd) == 714
# weights made from a cut piece of pin: the piece is the weight (cylinder V2 'Pin fragments', 277-278, p. 104; the sphendonoid
# V2 'intentionally fragmented pin shaft', 315, p. 109); their masses are complete for the object as used
PIN_PIECES = {277, 278, 315}
rows = []
for i, s in sd.iterrows():
    r = cat[i + 1]
    m = None if pd.isna(s[MASS]) else float(s[MASS])
    assert (m is None) == (r['mass_book_g'] is None) and (m is None or abs(m - r['mass_book_g']) < 0.006), (i + 1, m, r['mass_book_g'])
    c = r['condition_book']
    if s['type'] != 'weight': cls = 'balance beam'
    elif 'reconstructed' in c: cls = 'reconstructed (3D)'
    elif c.startswith('Fragmented') and r['mass_preserved_g'] is not None: cls = 'reconstructed (preserved mass stated)'
    elif i + 1 in PIN_PIECES: cls = 'complete (a pin piece as the weight)'
    elif c.startswith('Fragmented'): cls = 'fragmented'
    elif c.startswith(('Complete', 'Slightly chipped')): cls = 'complete'
    elif c.startswith('Shapeless'): cls = 'complete (shapeless)'
    else: cls = 'undetermined'
    reason = ''
    if s['type'] != 'weight': reason = 'balance beam'
    elif m is None: reason = 'no mass (complete or reconstructed) in the database'
    # the authors' own selection: every weight with a mass in the database column 'Mass (complete and
    # reconstructed objects)', i.e. the objects Ialongo counts as complete or reconstructed (book type summaries,
    # 'objects with known mass (complete/reconstructed)'; p. 53).  The condition class is kept as information only.
    rows.append(dict(cat_no=i + 1, kind=s['type'], site=s['site'], country=s['Country'], lat=s['Y_decimal'], lon=s['X_decimal'],
                     site_type=s['site_ type_graph_02'], phase_nhb=s['Phase'], order_of_magnitude=s['order of magnitude'],
                     mass_g=m, condition=cls, mass_printed_g=r['mass_book_g'], decision='exclude' if reason else 'keep', reason=reason, **{k: v for k, v in r.items() if k not in ('cat_no', 'mass_book_g')}))
t = pd.DataFrame(rows)

# --- the PNAS 2021 Europe group (Dataset S01): which objects are in the book -------------------------------------------
p = pd.read_csv(D + 'sources/ialongo_hermann_rahmstorf_2021_pnas_sd01_balance_weights.csv'); p = p[p.system == 'Europe']
pool = collections.defaultdict(list)
for i, r in t[t.mass_g.notna()].iterrows(): pool[round(r.mass_g, 2)].append(i)
t['in_pnas2021'] = False; unmatched = []
key = lambda x: re.sub(r'[^a-z]', '', str(x).lower().replace('ß', 'ss'))
for _, r in p.iterrows():
    c = pool[round(r.mass_g, 2)]
    j = [i for i in c if key(str(r.site).split(',')[0])[:5] in key(t.at[i, 'site'] + t.at[i, 'site_book'])]
    if j: t.at[j[0], 'in_pnas2021'] = True; c.remove(j[0])
    else: unmatched.append((r.site, r.mass_g))
cols = ['cat_no', 'kind', 'type', 'variant', 'subvariant', 'site', 'site_book', 'site_no', 'country', 'lat', 'lon', 'site_type', 'context_book',
        'phase_nhb', 'phase_book', 'period_book', 'order_of_magnitude', 'condition', 'condition_book', 'remark_book', 'material',
        'mass_g', 'mass_printed_g', 'mass_preserved_g', 'set', 'in_pnas2021', 'decision', 'reason', 'book_page', 'book_pdf_page', 'entry_book']
cols.remove('entry_book')                     # the CC BY-SA catalogue text is not written (see the .md, Licence)
t[cols].to_csv(D + 'sources/ialongo_lago_2024_european_balance_weights.csv', index=False)
k = t[t.decision == 'keep']
# group = the find site (the book's site number; its first-catalogued name), objects of unknown provenance by their name
first = t.drop_duplicates('site_no').set_index('site_no').site_book
grp = [first[sn] if sn else sb for sn, sb in zip(k.site_no, k.site_book)]
pd.DataFrame({'mass': k.mass_g, 'group': grp}).to_csv(D + 'records/europe.csv', index=False)
print('rows', len(t), '| weights', (t.kind == 'weight').sum(), '| with mass', t.mass_g.notna().sum(), '| kept', len(k),
      '| kept >= 0.5 g', (k.mass_g >= 0.5).sum())
print(t[t.mass_g.notna()].groupby(['condition', 'decision']).size().to_string())
print('kept by order of magnitude:', k.order_of_magnitude.value_counts().to_dict())
print('PNAS 222: matched', t.in_pnas2021.sum(), '| of them kept', (t.in_pnas2021 & (t.decision == 'keep')).sum(),
      '| not in the book at the PNAS mass', len(unmatched), unmatched)
print('PNAS rows excluded here:', t[t.in_pnas2021 & (t.decision != 'keep')][['cat_no', 'site', 'mass_g', 'reason']].values.tolist())
