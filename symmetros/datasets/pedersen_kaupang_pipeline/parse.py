"""Parse Appendix 1 of Pedersen 2008 ("Weights and balances", in Skre (ed.), Means of Exchange, Kaupang Excavation Project 2,
pp. 119-195): the weights from the settlements of Kaupang and Huseby, printed pp. 180-191 (PDF pages 182-193) as six spreads,
the left page (museum no. .. change) and the right page (decoration .. main context) of each spread carrying the same rows.
414 rows: 410 Kaupang (408 with a weight) and 4 Huseby (see data/sources/README.md).

    python parse.py <Skre_ed_2008_MeansOfExchange_Kaupang2.pdf> <data dir>

writes <data>/sources/pedersen_2008_kaupang_weights_parsed.csv (every row, every column); the record kaupang is built from it by
data/build_records.py.

The PDF is born digital (embedded fonts, no OCR).  Left pages: pdftotext -layout, one row per line, matched on
material .. type [sub-type] [X] [X] [weight] change; an X is assigned to Uncertain or Irregular by its distance to the header
words.  Right pages: pdfplumber words, joined to the left rows by their vertical position; a wrapped context joins its row.
Three right-page cells where the print runs two cells together are set in FIX_RIGHT (read off the page images).
"""
import csv, re, subprocess, sys
import pdfplumber
import pandas as pd

MATS = ['Copper alloy/ iron', 'Copper alloy', 'Lead']
TYPES = ['Rectangular prism', 'Oblate spheroid', 'Cubo-octahedral', 'Cylindrical', 'Biconical', 'Conical', 'Segmented', 'Other']
ROW = re.compile(r'^(?P<pre>.*?)\s{2,}(?P<mat>' + '|'.join(re.escape(m) for m in MATS) + r')\s{2,}(?P<rest>.*?)\s*'
                 r'(?P<chg>(Little|Some|Much)\??)\s*$')
RIGHT = ['decoration', 'L_cm', 'W_cm', 'Ht_cm', 'diam_cm', 'diam_base_cm', 'diam_top_cm', 'context', 'main_context']
FIX_RIGHT = {   # print runs the cells together; read off the page images
    'C52516/365': dict(decoration='None', context='AL4360/ G1000198', main_context='SP I-III?'),   # context set left of its column
    'C52517/2168': dict(decoration='Gilt mount of copper alloy', L_cm='Max: 2.6'),                 # "alloyMax: 2.6"
    'C52517/2734': dict(decoration='Lost mount of copper alloy?', L_cm='1.64'),                    # "alloy?1.64"
}
PAGES = range(180, 191, 2)          # printed left-page numbers; PDF page index = printed + 1 (0-based)


def left_rows(pdf_path):
    rows, site, section = [], None, None
    for lp in PAGES:
        L = subprocess.run(['pdftotext', '-layout', '-f', str(lp + 2), '-l', str(lp + 2), pdf_path, '-'],
                           capture_output=True, text=True, check=True).stdout.split('\n')
        hdr = next(l for l in L if l.strip().startswith('Museum no.'))
        cU, cI = hdr.index('Uncertain'), hdr.index('Irregular')
        for l in L:
            s = l.strip()
            if s == 'KAUPANG:': site = 'Kaupang'
            if s == 'HUSEBY:': site, section = 'Huseby', ''
            if re.match(r'^\d{4}-\d{2,4}:$', s): section = s[:-1]
            m = ROW.match(l)
            if not m: continue
            rest, off = m.group('rest'), m.start('rest')
            mm = re.search(r'(\d+(?:\.\d+)?)$', rest)
            body = rest[:mm.start()] if mm else rest
            unc = irr = ''
            for xm in re.finditer(r'(?<!\S)X(?!\S)', body):
                c = off + xm.start()
                if abs(c - cU) <= abs(c - cI): unc = 'X'
                else: irr = 'X'
            body = re.sub(r'(?<!\S)X(?!\S)', '', body).strip()
            typ = next(t for t in TYPES if body.startswith(t))
            sub = body[len(typ):].strip()
            if sub.startswith('?'): typ, sub = typ + '?', sub[1:].strip()
            j = []
            for c in (re.split(r'\s{2,}', m.group('pre').strip()) if m.group('pre').strip() else []):
                if j and j[-1].endswith('/'): j[-1] += ' ' + c
                else: j.append(c)
            museum = intr = ''
            if section == '1956-74' and len(j) == 1 and not j[0].startswith('C5'): intr = j[0]   # Blindheim's catalogue no.
            elif len(j) == 1: museum = j[0]
            elif len(j) == 2 and re.match(r'^[a-z]\d*$', j[1]): museum = ' '.join(j)            # C52003 c1 ...
            else: museum, intr = ' '.join(j[:-1]), j[-1]
            rows.append(dict(page=lp, site=site, section=section, museum=re.sub(r'/\s+', '/', museum), intrasis=intr,
                             material=m.group('mat'), type=typ, subtype=sub, uncertain=unc, irregular=irr,
                             mass_g=mm.group(1) if mm else '', change=m.group('chg')))
    return rows


def _lines(page):
    ws = sorted(page.extract_words(x_tolerance=1), key=lambda w: (round(w['top']), w['x0'])); L = []
    for w in ws:
        if L and abs(L[-1][0] - w['top']) < 2.5: L[-1][1].append(w)
        else: L.append([w['top'], [w]])
    return L


def add_right(pdf_path, rows):
    pdf = pdfplumber.open(pdf_path)
    for lp in PAGES:
        LL = [l for l in _lines(pdf.pages[lp + 1]) if re.match(r'^(Little|Some|Much)\??$', l[1][-1]['text'])]
        prow = [r for r in rows if r['page'] == lp]
        assert len(LL) == len(prow) and all(l[1][-1]['text'] == r['change'] for l, r in zip(LL, prow)), lp
        ys = [l[0] for l in LL]
        RL = _lines(pdf.pages[lp + 2]); hdr = next(l for l in RL if l[1][0]['text'] == 'Decoration'); hw = hdr[1]
        xs, i = [], 0
        for s in ['Decoration', 'L', 'W', 'Ht', 'Diam', 'Diam', 'Diam', 'Context', 'Main']:
            while hw[i]['text'] != s: i += 1
            xs.append((hw[i]['x0'], hw[i]['x1'])); i += 1
        hx1 = [x[1] for x in xs]
        hx1[5] = next(w['x1'] for w in hw if w['text'] == 'base'); hx1[6] = next(w['x1'] for w in hw if w['text'] == 'top')
        assign = {k: [] for k in range(len(prow))}
        for l in RL:
            if l[0] <= hdr[0] + 5 or any(w['text'] in ('pedersen', 'p') for w in l[1][:4]) and l[0] > ys[-1] + 14: continue
            k = min(range(len(ys)), key=lambda k: abs(ys[k] - l[0]))
            if abs(ys[k] - l[0]) > 3:                       # a wrapped cell: belongs to the row above
                k = max(k for k in range(len(ys)) if ys[k] < l[0]); assert l[0] - ys[k] < 14
            assign[k].append(l)
        for k, r in enumerate(prow):
            cells = {}
            for l in assign[k]:
                g = []
                for w in l[1]:
                    t = w['text']; num = bool(re.match(r'^[\d.,-]+$', t))
                    if w['x0'] >= xs[7][0] - 3: g.append([8 if w['x0'] >= xs[8][0] - 3 else 7, t, w])
                    elif num and g and g[-1][0] == 'pre' and w['x0'] - g[-1][2]['x1'] < 8: g[-1] = ['num', g[-1][1] + ' ' + t, w]
                    elif num and g and g[-1][0] == 'num' and g[-1][1].endswith(' x'): g[-1] = ['num', g[-1][1] + ' ' + t, w]
                    elif t == 'x' and g and g[-1][0] == 'num' and w['x0'] - g[-1][2]['x1'] < 8: g[-1] = ['num', g[-1][1] + ' x', w]
                    elif t in ('Max:', 'Max.', 'Base:', 'Ca.'): g.append(['pre', t, w])
                    elif num: g.append(['num', t, w])
                    else: g.append([0, t, w])
                for c, t, w in g:
                    if c == 'num': c = 1 + min(range(6), key=lambda i: abs(hx1[i + 1] - w['x1']))
                    cells.setdefault(0 if c == 'pre' else c, []).append(t)
            r.update({RIGHT[c]: ' '.join(cells.get(c, [])) for c in range(9)})
            r.update(FIX_RIGHT.get(r['museum'], {}))
    return rows


def main(pdf_path, data):
    rows = add_right(pdf_path, left_rows(pdf_path))
    t = pd.DataFrame(rows)
    assert len(t) == 414 and (t.site == 'Kaupang').sum() == 410 and (t.site == 'Huseby').sum() == 4
    t.to_csv(f'{data}/sources/pedersen_2008_kaupang_weights_parsed.csv', index=False)
    k = t[(t.site == 'Kaupang') & (t.mass_g != '')]
    print(len(t), 'rows;', len(k), 'Kaupang weights with a weight')


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
