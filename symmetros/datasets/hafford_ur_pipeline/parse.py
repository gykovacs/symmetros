"""Parse the appendix of Hafford 2012 (Akkadica 133, 21-65; pp. 55-65 = PDF pages 35-45): the unbroken balance pan weights
from Ur, one row per object, 328 rows (every page checked against the scan, see data/sources/README.md).

    python parse.py <Hafford_2012_BalancePanWeightsUr.pdf> <out.csv> [<records/ur.csv>]

The PDF's text layer is an OCR of the printed tables; pdftotext -layout keeps one table row per line. Each row is matched on
its Type | Mass | Unit | Resultant shekel core; the text after it splits (two or more spaces) into provenance, material and
condition by vocabulary. A provenance wrapped onto two lines in the print is joined. The OCR slips listed in FIX below were
read off the page images. Hafford's own arithmetic in the shekel column is kept as printed (e.g. 0.14 g x 60 = 8.40, printed 8.20).
"""
import csv, re, subprocess, sys

CORE = re.compile(r'^(?P<pre>\S.*?)\s+(?P<type>[a-z][a-z/]*\??)\s+(?P<mass>\d[\d.]*)\s+(?P<unit>\d+/\d+|\d+ \d+|\d+(?:\.\d+)?)'
                  r'\s+(?P<shek><?\d+(?:\.\d+)?)(?P<rest>.*)$')
COND = {'pr', 'Pr', 'ch', 'fl', 'pr ch', 'pr fl', 'prfl', 'pierced', 'grooved'}
MATERIAL = re.compile(r'^(basalt|calcite|chalcedony|clay|diabase|diorite|dolerite|dolomite|gabbro|gneiss|granite|hematite|'
                      r'limestone|marble|porphyry|serpentine|shell|steatite)\??$')
FIX_MUSEUM = {'Bl 5732': 'B15732', 'Bl 6227': 'B16227', 'IM 4822 Id': 'IM 48221d', '92-4-2491': '92-4-249l', 'IM48221f': 'IM 48221f'}
FIX_FIELD = {'U1515L9': 'U15151.9', 'U14003.ll?': 'U14003.11?', 'UI 642 IF??': 'U16421F??', 'UI 62390': 'U16239O',
             'UI 62290': 'U16229O', 'U13O35B': 'U13035B', 'U15O5': 'U1505', '1 859 Muqayyar': '1859 Muqayyar'}
FIX_UNIT = {'1 8': '1/8', '16': '1/6', '1 5': '1/5'}
FIX_MASS = {('1929 10-17 464', '60'): '6.00'}     # printed '60' (2/3 shekel at 9.00, between 5.88 and 6.09 in the sorted table)
FIX_PROV = {'TTB room 1 5': 'TTB room 15', 'ZT 3 1 Ziggurat': 'ZT 31 Ziggurat', 'FH 3 1 surface level?': 'FH 31 surface level?',
            'FH31': 'FH 31', 'CLWG. 16 (LG 170)?': 'CLW G.16 (LG 170)?'}


def field_no(f):
    f = FIX_FIELD.get(f, f)
    f = re.sub(r'^UI ?(?=\d)', 'U1', f); f = re.sub(r'^U (?=\d)', 'U', f); f = re.sub(r'(?<=\d)\. (?=\d)', '.', f)
    return f


def provenance(p):
    p = FIX_PROV.get(p, p)
    p = re.sub(r'^(AH|EH|CLW)G\.', r'\1 G.', p); p = re.sub(r'(G\.\d+)\(', r'\1 (', p)
    return p


def parse(lines):
    rows, wrap = [], None
    for line in lines:
        s = line.rstrip(); t = s.strip()
        if not t: continue
        m = CORE.match(t)
        if not m:
            indent = len(s) - len(s.lstrip())
            if indent > 40 and not re.fullmatch(r'\d+', t) and 'Akkadica' not in t and 'Hafford' not in t and 'Resultant' not in t:
                wrap = t                                         # first line of a provenance wrapped in its cell
            continue
        pre = re.split(r'\s{2,}', m['pre'].strip()); museum = FIX_MUSEUM.get(pre[0], pre[0]); field = field_no(pre[1]) if len(pre) > 1 else ''
        prov, mat, cond = [], '', ''
        for tok in re.split(r'\s{2,}', m['rest'].strip()):
            if not tok: continue
            if tok in COND: cond = {'Pr': 'pr', 'prfl': 'pr fl'}.get(tok, tok)
            elif MATERIAL.match(tok): mat = tok
            else: prov.append(tok)
        prov = ' '.join(prov)
        if wrap: prov = wrap + ' ' + prov; wrap = None
        mass = FIX_MASS.get((museum, m['mass']), m['mass'])
        rows.append(dict(museum=museum, field=field, type=m['type'], mass_g=str(float(mass)), unit=FIX_UNIT.get(m['unit'], m['unit']),
                         shekel=str(float(m['shek'].lstrip('<'))), rest=' | '.join([provenance(prov), mat, cond])))
    return rows


if __name__ == '__main__':
    txt = subprocess.run(['pdftotext', '-layout', '-f', '35', '-l', '45', sys.argv[1], '-'], capture_output=True, text=True, check=True).stdout
    rows = parse(txt.split('\n'))
    with open(sys.argv[2], 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    if len(sys.argv) > 3:                                        # the record: the mass column as written, all rows (records.json lo cuts)
        with open(sys.argv[3], 'w', newline='') as f:
            f.write('mass\n' + ''.join(r['mass_g'] + '\n' for r in rows))
    print(len(rows), 'rows')
