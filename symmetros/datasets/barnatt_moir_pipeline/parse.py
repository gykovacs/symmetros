"""Parse the appendix of Barnatt & Moir 1984 (Stone circles and megalithic mathematics, PPS 50, 197-216; appendix pp. 213-216
= PDF pages 18-21): every row, all eight columns (every row checked against the page images, see
data/sources/README.md).

    python parse.py <Barnatt_Moir_1984_StoneCirclesMegalithicMathematics.pdf> <out.csv> [<records/stone_circles_A.csv>]

The appendix columns (p. 213): 1 index number (after Thom), 2 site, 3 shape as proposed by Thom (C circle, CA/CB/CD flattened
types A/B/D, CE ellipse, CI/CII egg types I/II, CP complex, SP special; 'X/Y' two shapes), 4 megalithic-yard analysis
(A accepted = five or more undisturbed uprights, B borderline = three or four, R rejected, '—' not considered), 5 geometry
analysis (A/R), 6 criterion for rejection, 7 diameter in feet from Thom 1955, 8 diameter in feet from Thom 1967 (MSB).
Barnatt & Moir give no diameters of their own: both diameter columns are Thom's.

The PDF's text layer is an OCR of the print. Words are placed into the columns by their x position (pdfplumber), one row per
index number; the OCR slips listed in FIX were read off the page images (pdftoppm -r 220), and every row was compared with the
images. Derived columns: `shape_msb` = the first shape of column 3 (the shape Thom gave with the diameter; with this rule the
counts of Barnatt & Moir's Table 2, p. 201, are reproduced exactly, see check()), `circle` = shape_msb is C, `in_msb` = column 8
present, `in_1955` = column 7 present, `in_msb_star` = in_msb and not (column 7 = column 8) (the MSB* set of p. 201).

The record `records/stone_circles_A.csv` = column 8 (Thom 1967), in tenths of a foot, of the class A circles of MSB: the 54
diameters of Barnatt & Moir's 'Circles, 5 or more uprights (Class A)', MSB column of Table 2, on which they test q = 5.44 ft
(phi = 1.52). Appendix order.
"""
import csv, re, sys

# x ranges (pt, relative to the left edge of each half page) of the appendix columns
COLS = [('code', 0, 70), ('site', 70, 165), ('shape', 165, 188), ('my_class', 188, 200), ('geometry', 200, 212),
        ('rejection', 212, 224), ('diam_1955_ft', 224, 247), ('diam_msb_ft', 247, 300)]
PAGES = {17: (410, 660), 18: (40, 660), 19: (70, 660), 20: (70, 300)}     # 0-based PDF page: (top, bottom) of the table

# index numbers as printed (the OCR reads 1 as i/I/l, 9 as g, 5 as s ...), by appendix order
CODES = """D1/2 D1/3 D1/4 D1/7 D1/8 D1/9 D2/1 D2/2 L1/1 L1/2 L1/3 L1/6A L1/6B L1/6C L1/6D L1/6E L1/7 L1/9 L1/10 L1/12
L1/13 L1/14 L1/16 L2/2 L2/10a L2/10b L2/11 L2/12a L2/12b L2/13a L2/13b L2/14 L3/1 L3/4 L5/1a L5/1b L6/3 L6/4 S1/1a S1/1b
S1/1c S1/2 S1/3 S1/4 S1/5 S1/6 S1/7 S1/8 S1/10 S1/11 S1/12 S1/13 S1/14 S1/16 S1/17 S2/1a S2/1b S2/2 S2/3 S2/4a S2/4b S2/5
S2/7 S2/8 S3/1a S3/1b S3/1c S4/1 S4/2 S4/3 S5/1a S5/1b S5/1c S5/1d S5/2a S5/2b S5/2c S5/2d S5/2e S5/2f S5/2g S5/2h S5/3a
S5/3b S5/3c S5/4a S5/4b S5/4c
S5/4d S5/4e S5/4f S5/5 S5/6 S6/1 A1/2a A1/2b A2/5 A2/8a A2/8b A2/12 A7/22 A8/6 A9/2 B1/1 B1/5 B1/6 B1/7 B1/8a B1/8b B1/9
B1/10 B1/11 B1/13 B1/16 B1/18 B1/23a B1/23b B1/24 B1/26a B1/26b B1/26c B1/27 B2/1 B2/2 B2/3 B2/4a B2/4b B2/4c B2/5 B2/6
B2/7 B2/8 B2/11 B2/14a B2/14b B2/16a
B2/16b B2/17 B2/18 B3/1a B3/1b B3/3 B3/4a B3/4b B3/7 B4/1a B4/1b B4/2 B4/4 B5/1 B6/1a B6/1b B6/2a B6/2b B7/1a B7/1b B7/1c
B7/2a B7/2b B7/4a B7/4b B7/5 B7/6 B7/10a B7/10b B7/12a B7/12b B7/13 B7/14 B7/15a B7/15b B7/16a B7/16b B7/17 B7/18a B7/18b
B7/19a B7/19b G3/7 G4/1 G4/3 G4/9 G4/12 G4/14
G6/1 G6/2 G7/2 G7/3 G7/4a G7/4b G7/5 G7/6 G8/2 G8/7 G9/10 G9/11 G9/15 H1/1a H1/1b H1/2 H1/3a H1/3b H1/4 H3/11 H3/17 H3/18
H4/1 H4/2 H6/5 H7/9 M1/9a M1/9b M2/14a M2/14b M4/2 N1/5 N1/13 N2/2 N2/3a N2/3b O1/1 P1/3 P1/4 P1/5 P1/7 P1/10 P1/13 P1/14a
P1/14b P1/16 P1/19a P1/19b
P1/19c P1/20 P2/1 P2/2 P2/3 P2/4 P2/6 P2/8a P2/8b P2/9 P2/14 P3/2 P7/1 Z3/1 Z3/2 Z3/3 W2/1a W2/1b
W4/1 W5/1 W5/2 W6/1 W6/2 W8/3 W9/2 W9/4 W9/5 W11/2a W11/2b W11/2c W11/3 W11/4a W11/4b W11/5 W13/1""".split()

SITE = {"Chapel 0' Sink": "Chapel o' Sink", 'Ypnder Bognie': 'Yonder Bognie', 'Fives tanes': 'Fivestanes',
        'RingofBrodgar': 'Ring of Brodgar', 'Moncriefie House': 'Moncrieffe House', 'Mountain SW': 'Trecastle Mountain SW'}
SHAPE = {'CH': 'CII', 'CL': 'CI', 'GE': 'CE', 'OE': 'CE', 'CI/CN': 'CI/CII'}
REJ = {'DI': 'D1', 'AI': 'A1', '°3': 'D3', 'M': 'A4'}
# read off the page images where the OCR is wrong or lost a cell: code -> {column: value as printed}
FIX = {'L1/2': {'diam_msb_ft': '113.4'}, 'L1/6A': {'diam_msb_ft': '71'}, 'L1/6B': {'diam_1955_ft': '51.7'},
       'L2/14': {'diam_1955_ft': '145.9'}, 'L3/1': {'diam_1955_ft': '31.5', 'diam_msb_ft': '31.5'},
       'S1/1a': {'diam_msb_ft': '113.7'}, 'S1/7': {'diam_msb_ft': '150.7'}, 'S1/12': {'diam_msb_ft': '113'},
       'S1/13': {'geometry': 'A'}, 'S2/1a': {'diam_1955_ft': '104.5'}, 'S2/7': {'shape': 'C/CE'},
       'S4/1': {'diam_1955_ft': '29.7'}, 'S4/2': {'diam_1955_ft': '91.1'}, 'S5/2h': {'diam_msb_ft': '129.7'},
       'S6/1': {'diam_1955_ft': '103.6'}, 'A1/2a': {'diam_1955_ft': '14.0'}, 'A1/2b': {'diam_1955_ft': '65.1'},
       'A2/8a': {'diam_1955_ft': '11.2'}, 'B1/23a': {'diam_msb_ft': '57.0'}, 'B3/7': {'diam_msb_ft': '56.4'},
       'B7/15b': {'diam_msb_ft': '119.9'}, 'G7/5': {'diam_1955_ft': '130.9', 'diam_msb_ft': '131'},
       'G8/7': {'diam_msb_ft': '19'}, 'H1/3b': {'diam_1955_ft': '55.0'}, 'H3/18': {'diam_1955_ft': '139.0', 'diam_msb_ft': '139'},
       'H4/2': {'diam_1955_ft': '87.4'}, 'M1/9b': {'diam_msb_ft': '15'}, 'N1/5': {'diam_msb_ft': '157.5'},
       'P1/4': {'diam_msb_ft': '15.4'}, 'P1/10': {'diam_msb_ft': '15'}, 'P1/14b': {'diam_msb_ft': '31.4'},
       'P2/3': {'diam_msb_ft': '28.0'}, 'W4/1': {'diam_msb_ft': '116'}, 'W11/2b': {'site': 'Trecastle Mountain SW'}}
FIELDS = ['page', 'code', 'site', 'shape', 'my_class', 'geometry', 'rejection', 'diam_1955_ft', 'diam_msb_ft',
          'shape_msb', 'circle', 'in_1955', 'in_msb', 'in_msb_star']


def words(pdf):
    import pdfplumber
    doc = pdfplumber.open(pdf)
    for p, (t0, t1) in PAGES.items():
        ws = [w for w in doc.pages[p].extract_words() if t0 < w['top'] < t1]
        for off in (0, 249):
            yield p, off, [w for w in ws if (w['x0'] < 285) == (off == 0)]


def rows(pdf):
    for p, off, ws in words(pdf):
        lines = []
        for w in sorted(ws, key=lambda w: (w['top'], w['x0'])):
            if lines and abs(w['top'] - lines[-1][0]) <= 3: lines[-1][1].append(w)
            else: lines.append([w['top'], [w]])
        rs = []
        for top, ln in lines:
            if any(70 <= w['x0'] - off < 165 for w in ln): rs.append([top, ln])      # a row has a site name
            elif rs and top - rs[-1][0] < 12: rs[-1][1].extend(ln)                     # a subscript or a value set low
        for top, ln in rs:
            ln = sorted(ln, key=lambda w: w['x0'])
            r = {k: ' '.join(w['text'] for w in ln if a <= w['x0'] - off < b) for k, a, b in COLS}
            r['page'] = p + 196                                                       # printed page
            if r['site'].startswith(('10. J. Barnatt', 'MEGALITHIC')) or not r['site']: continue
            yield r


def num(s):
    s = s.replace('-', '.').replace('O', '0').replace('o', '0').replace('I', '1').replace('i', '1').rstrip('.').strip()
    return s


def clean(raw):
    out = []
    raw = list(raw)
    assert len(raw) == len(CODES), (len(raw), len(CODES))
    for r, code in zip(raw, CODES):
        r = dict(r, code=code, **FIX.get(code, {}))
        r['site'] = SITE.get(r['site'], r['site'])
        sh = r['shape'].upper(); r['shape'] = SHAPE.get(sh, sh)
        r['my_class'] = {'': '—', '-': '—'}.get(r['my_class'], r['my_class'])
        r['geometry'] = r['geometry'].lstrip('-')
        r['rejection'] = REJ.get(r['rejection'], r['rejection'])
        for k in ('diam_1955_ft', 'diam_msb_ft'):
            r[k] = num(r[k])
            if r[k]: float(r[k])
        r['shape_msb'] = r['shape'].split('/')[0].rstrip('?')
        r['circle'] = int(r['shape_msb'] == 'C')
        r['in_1955'], r['in_msb'] = int(bool(r['diam_1955_ft'])), int(bool(r['diam_msb_ft']))
        r['in_msb_star'] = int(r['in_msb'] and not (r['in_1955'] and float(r['diam_1955_ft']) == float(r['diam_msb_ft'])))
        out.append(r)
    return out


def check(rs):
    """Barnatt & Moir, Table 2 (p. 201): N per set; Table 1 (p. 200): 267 sites considered"""
    def n(cls, circ, col):
        return sum(1 for r in rs if r['my_class'] == cls and (circ is None or r['circle'] == circ) and r[col])
    got = {'1955': (n('A', 1, 'in_1955'), n('A', 0, 'in_1955'), n('B', None, 'in_1955')),
           'MSB*': (n('A', 1, 'in_msb_star'), n('A', 0, 'in_msb_star'), n('B', None, 'in_msb_star')),
           'MSB': (n('A', 1, 'in_msb'), n('A', 0, 'in_msb'), n('B', None, 'in_msb'))}
    want = {'1955': (19, 9, 8), 'MSB*': (40, 21, 26), 'MSB': (54, 27, 30)}
    print('rows', len(rs), '(Table 1: 267 sites considered)')
    for k in want: print('%-5s A circles, A non-circular, B: %s  (Table 2: %s)' % (k, got[k], want[k]))
    assert got == want and len(rs) == 267


def main(pdf, out, rec=None):
    rs = clean(rows(pdf)); check(rs)
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, FIELDS); w.writeheader(); w.writerows({k: r[k] for k in FIELDS} for r in rs)
    if rec:
        sel = [r for r in rs if r['my_class'] == 'A' and r['circle'] and r['in_msb']]
        with open(rec, 'w', newline='') as f:
            f.write('mass\n'); f.writelines('%.1f\n' % round(float(r['diam_msb_ft']) * 10, 1) for r in sel)
        print('record', rec, len(sel))


if __name__ == '__main__':
    main(*sys.argv[1:])
