"""the other registers of Petrie 1926: layouts, OCR and parse with each register's own checksum.
  metal (scan pages 103-106, plates XLIII-XLVI, UCL metal and late weights 4746-5414): NO | FORM | NOW | CH | ORIGINAL | X | UNIT | DETAIL
  gezer (page 109, plate XLIX, weights from Gezer): P | GRNS | X | UNIT, several blocks, standards as sub-headers
  bm    (pages 110-119, plates L-LIII, British Museum): REGISTER | M | GRS | CH | ORIGINAL | X | UNIT | MINA | PL | DETAIL
checksums: ORIGINAL (or GRNS) / X = UNIT to 0.1 grain along the sorted register (the unit's integer part carried, re-anchored by every full value and,
in the BM register, by MINA = 12 x UNIT); for the corroded registers NOW must lie within ORIGINAL +- (CH + 1) and X's notation is decoded from Petrie's
own arithmetic (a pattern such as '3N' or '2U' is accepted when it maps to one multiple in >= 80 % of the rows that read without it).
usage: python registers.py ocr LAYOUT P0 P1 | python registers.py parse LAYOUT"""
import cv2, numpy as np, sys, os, json, re, multiprocessing as mp
from fractions import Fraction
from structure import binarise, vertical_rules, text_rows
from ocr import tess, pad, read_numeric_cell
from dots import find_dot
from edges import edge_flag
from glyphs import read_cell as glyph_read
from parse import multiples, grains_candidates, hits_for, choose, GRAIN, WINDOW

LAYOUTS = {
    'metal': dict(pattern=(84, 133, 50, 123, 49, 95), left=90, cells=dict(no=(0, 1), form=(1, 2), now=(2, 3), ch=(3, 4), orig=(4, 5), x=(5, 6), unit=(6, 7)), strip=(2, 7), grains='orig', free_x=True),
    'gezer': dict(pattern=(175, 93), left=61, cells=dict(p=(0, 1), grs=(1, 2), x=(2, 3), unit=(3, 4)), strip=(1, 4), grains='grs', free_x=True, right_range=(120, 185), tol=0.2),
    'bm': dict(pattern=(48, 165, 77, 147, 77, 96, 122, 73), left=295, cells=dict(now=(2, 3), ch=(3, 4), orig=(4, 5), x=(5, 6), unit=(6, 7), mina=(7, 8)), strip=(2, 8), grains='orig', free_x=True),
}

def blocks_for(xs, L, tol=None):
    """blocks = runs of rules whose spacings follow the layout's pattern; one spurious rule between two true ones may be skipped"""
    tol = L.get('tol', 0.35) if tol is None else tol; pat = L['pattern']; k = len(pat); out = []; i = 0
    while i < len(xs):
        seq = [xs[i]]; j = i; ok = True
        for step in pat:
            cands = [c for c in (j + 1, j + 2) if c < len(xs) and abs((xs[c] - xs[j]) - step) <= tol * step]
            nxt = min(cands, key=lambda c: abs((xs[c] - xs[j]) - step)) if cands else None
            if nxt is None: ok = False; break
            seq.append(xs[nxt]); j = nxt
        if ok:
            left = xs[i - 1] if i > 0 and xs[i] - xs[i - 1] < L['left'] * 1.3 else xs[i] - L['left']
            nxt = xs[j + 1] if j + 1 < len(xs) else None; rr = L.get('right_range', (0, 320))
            right = nxt if nxt is not None and rr[0] <= nxt - xs[j] <= rr[1] else xs[j] + rr[1] * 0.8
            out.append((left,) + tuple(seq) + (int(right),)); i = j + 1
        else: i += 1
    return out

def page_layout(page, L):
    im = cv2.imread('pg-%03d.pgm' % page, 0); b = binarise(im); xs = vertical_rules(b); bl = blocks_for(xs, L)
    if L is LAYOUTS['gezer']:                               # the fifth block of plate XLIX has no rule between P and GRNS: the P digit takes the usual 61 px
        bl = [(blk[1], blk[1] + 61) + blk[2:] if blk[2] - blk[1] < 160 and blk[1] - blk[0] == 61 else blk for blk in bl][:5]      # the sixth table is Troy (another layout), not read
    k = cv2.getStructuringElement(cv2.MORPH_RECT, (1, 120)); v = cv2.morphologyEx(b, cv2.MORPH_OPEN, k); ys = np.where(v.sum(1) > 0)[0]
    kh = cv2.getStructuringElement(cv2.MORPH_RECT, (400, 1)); h = cv2.morphologyEx(b, cv2.MORPH_OPEN, kh)
    clean = b.copy(); clean[cv2.dilate(v, np.ones((3, 9), np.uint8)) > 0] = 0; clean[cv2.dilate(h, np.ones((7, 3), np.uint8)) > 0] = 0
    if len(ys) == 0: return im, b, clean, [], 0, 0
    return im, b, clean, bl, int(ys[0]), int(ys[-1])

def do_block(args):
    page, bi, layout = args; L = LAYOUTS[layout]; im, braw, b, bl, y0, y1 = page_layout(page, L); blk = bl[bi]
    gw = im.copy(); gw[(braw > 0) & (b == 0)] = 255                                  # the grey page with the rules painted out
    s0, s1 = L['strip']; rows = text_rows(b, blk[s0] + 4, blk[s1] - 4, y0, y1); out = []
    for ri, (ya, yb) in enumerate(rows):
        rec = dict(page=page, block=bi, row=ri, y=int(ya), h=int(yb - ya), layout=layout); ys, ye = max(0, ya - 5), yb + 5
        for name, (a, c) in L['cells'].items():
            xs, xe = blk[a] + 5, blk[c] - 5; binc = b[ys:ye, xs:xe]; g = gw[ys:ye, xs:xe]
            cell = read_numeric_cell(g, binc, '0123456789/' if name == 'x' else '0123456789')
            gs, gd, gc = glyph_read(binc); cell['glyph'] = gs; cell['glyph_dots'] = gd; cell['glyph_conf'] = gc
            if gs and gc >= 0.5: cell['cands'] = sorted(set(cell['cands']) | {gs})
            cell['edge'] = edge_flag(braw, blk[a] + 4, blk[c], ys, ye)
            if name in ('grs', 'orig', 'now', 'ch', 'unit'): cell['dot2'] = find_dot(g)[0]
            if name == 'x': cell['free'] = tess(pad(255 - binc), None, 7); cell['free2'] = tess(pad(g), 'ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789/', 7)
            rec[name] = cell
        out.append(rec)
    return out

# ---------------------------------------------------------------- parse
NICE = sorted(set([Fraction(1, d) for d in (2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24)] + [Fraction(2, 3), Fraction(3, 4), Fraction(3, 2)] +
                  [Fraction(k) for k in (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 16, 18, 20, 24, 25, 30, 32, 36, 40, 48, 50, 60, 64, 72, 80, 90, 100, 120, 125, 144, 150, 160, 200, 240, 250, 300, 360, 400, 480, 500, 600, 720, 800, 1000, 1200, 1500, 2000, 2400, 2500, 3000, 4000, 5000, 6000, 8000, 10000)]))

def xpattern(cell):
    """Petrie's notation in the X cell, normalised: digits and letters of the letter-whitelist reading"""
    s = (cell.get('free2') or '').upper().replace(' ', '').replace('|', '').replace(']', '').replace('.', '').replace(',', '')
    return s

def values(cell, places=None):
    """{value: placement} of a numeric cell's readings; where a decimal dot was found (the column-profile finder, else the glyph reader's) its place is binding"""
    if places is None:
        d = cell.get('dot2'); d = cell.get('glyph_dots') if d is None else d; places = (0, 1) if d is None or d > 1 else (d,)
    out = {}
    for s in cell.get('cands', []):
        d = re.sub(r'\D', '', s or '')
        if not d or len(d) > 7 or '?' in s: continue
        for k in places: out[int(d) / 10 ** k] = k
    return out

def unit_cands(cell, lo, hi, u_prev, mina=None):
    out = set(); wlo, whi = (lo, hi) if u_prev is None else (max(lo, u_prev - WINDOW[0]), min(hi, u_prev + WINDOW[1]))
    for s in cell.get('cands', []):
        d = re.sub(r'\D', '', s or '')
        if not d or '?' in s: continue
        if len(d) >= 3 and lo <= int(d) / 10 <= hi: out.add(int(d) / 10)
        if len(d) == 3 and lo <= int(d) <= hi and cell.get('dot2') == 0: out.add(float(int(d)))          # a whole unit with a trailing dot, '134.'
        if u_prev is not None and cell.get('ncomp', 0) < 3:                                                # three or more glyphs: a full value was written, no decimal fallback
            dec = int(d[-1]); n = int(np.floor(wlo))
            while n + dec / 10 <= whi + 1e-9:
                if n + dec / 10 >= wlo - 1e-9: out.add(round(n + dec / 10, 1))
                n += 1
    if mina:                                                                     # the BM register: MINA = 12 x unit (the ungia) or 50 / 60 x (the shekel)
        for s in mina.get('cands', []):
            d = re.sub(r'\D', '', s or '')
            if not d or '?' in s or len(d) < 4: continue
            for k in (12, 50, 60):
                u = int(d) / k
                if lo <= u <= hi: out.update({round(u, 1), round(u - 0.05, 1), round(u + 0.05, 1)})
    return out

def nice_multiples(g, u):
    return [m for m in NICE if abs(g / float(m) - u) <= 0.05 / float(m) + 0.06]

def parse_layout(rows, lo, hi, decode_x=True):
    rows = sorted(rows, key=lambda r: (r['page'], r['block'], r['row'])); L = LAYOUTS[rows[0]['layout']]; gkey = L['grains']
    # pass A: rows that read with the unit and the grains alone (the multiple inferred as a nice number) -> decode X's notation
    table = {}
    u_prev = None
    prelim = []
    for r in rows:
        U = unit_cands(r['unit'], lo, hi, u_prev, r.get('mina')); G = values(r[gkey]); hits = []
        for g, k in G.items():
            for u in U:
                for m in nice_multiples(g, u): hits.append((g, m, u, k))
        ms = set(h[1] for h in hits); prelim.append(hits)
        if len(ms) == 1: u_prev = hits[0][2]; pat = xpattern(r['x']); table.setdefault(pat, []).append(hits[0][1])
    decoded = {}
    for pat, ms in table.items():
        if not pat or len(ms) < 3 or pat.isdigit(): continue                       # digits are literal; only Petrie's letters (U, N, L, S, M) are decoded
        top = max(set(ms), key=ms.count)
        if ms.count(top) >= 0.6 * len(ms): decoded[pat] = top
    # pass B: the rows accepted, the running unit followed through the accepted rows
    out = []; u_prev = None; m_prev = None; hmed = float(np.median([r['h'] for r in rows])); prev_page = None
    for r in rows:
        if r['page'] != prev_page: u_prev = None; m_prev = None; prev_page = r['page']          # every plate starts its own run of standards
        if r['h'] > 1.6 * hmed:                                                        # two lines of lettering in one row box: not read
            out.append(dict(page=r['page'], block=r['block'], row=r['row'], layout=r['layout'], ok=False, why='merged rows')); continue
        U = unit_cands(r['unit'], lo, hi, u_prev, r.get('mina')); G = values(r[gkey]); hits = []; ditto = ''
        if r['unit'].get('ncomp', 0) == 0 and u_prev is not None and not (r.get('mina') and r['mina'].get('ncomp', 0)): U = {u_prev}; ditto = ' u-ditto'     # a blank cell repeats the line above
        for g, k in G.items():
            for u in U:
                for m in nice_multiples(g, u): hits.append((g, m, u, k))
        rec = dict(page=r['page'], block=r['block'], row=r['row'], layout=r['layout'], x_raw=xpattern(r['x']) + '|' + '|'.join(r['x']['cands']), unit_raw='|'.join(r['unit']['cands']), grs_raw='|'.join(r[gkey]['cands']), ok=False)
        if 'no' in r: rec['no_raw'] = '|'.join(r['no']['cands']); rec['numbered'] = r['no'].get('ncomp', 0) > 0
        if 'p' in r: rec['p_raw'] = '|'.join(r['p']['cands'])
        M = multiples(r['x'], r['x'].get('free'))                                      # digits (width-tested) and fractions
        gl = r['x'].get('glyph', '')                                                    # the glyph reader's string with one component per digit
        if gl.isdigit() and int(gl) > 0 and r['x'].get('glyph_conf', 0) >= 0.5 and len(gl) == len(r['x'].get('shapes') or []): M.setdefault(Fraction(int(gl)), len(gl))
        pat = xpattern(r['x'])
        if pat in decoded: M = {decoded[pat]: 0}
        if r['x'].get('ncomp', 0) == 0 and m_prev is not None and not M: M = {m_prev: 0}; ditto += ' x-ditto'
        hits_x = [h for h in hits if h[1] in M]
        if r['x'].get('edge') and r[gkey].get('edge') and any(m.denominator == 1 for m in M): hits_x = []; rec['why'] = 'cut at the rule'
        ch = choose([(h[0], h[1], h[2], h[3]) for h in hits_x], r[gkey].get('dot2'))
        if ch is None and hits_x and 'now' in r and r['now'].get('dot2') is not None:        # the present mass, with its own dot, fixes the magnitude of ORIGINAL
            N = values(r['now']); hn = [h for h in hits_x if any(0.7 <= nv / h[0] <= 1.4 for nv in N)]; ch = choose(hn, r[gkey].get('dot2')) if hn else None
        if ch is None:
            rec.setdefault('why', 'no match' if not hits else ('x undecoded' if not hits_x else 'ambiguous')); out.append(rec); continue
        g, m, u, note = ch; u_prev = u; m_prev = m
        rec.update(grains=g, multiple=str(m), unit=u, how=(note or 'unit') + ditto)
        if 'now' in r:                                                                   # the corroded registers: NOW within ORIGINAL +- (CH + 1)
            N = values(r['now']); C = values(r['ch'], (0, 1)); C[0.0] = 0
            if any(re.search(r'^[o0•.]$', s.strip()) for s in r['ch'].get('cands', [])): C[0.0] = 0
            nows = set()
            for nv in N:
                if not (0.7 * g <= nv <= 1.4 * g): continue
                for cv in C:
                    if cv <= 0.3 * g and abs(nv - g) <= cv + 1.0: nows.add(nv)
            if len(nows) == 1: rec.update(now=nows.pop(), ok=True); rec['grams'] = rec['now'] * GRAIN; rec['grams_original'] = g * GRAIN
            elif len(nows) > 1 and max(nows) / min(nows) < 1.005: rec.update(now=float(np.median(list(nows))), ok=True); rec['grams'] = rec['now'] * GRAIN; rec['grams_original'] = g * GRAIN
            else: rec['why'] = 'NOW unread' if not N else 'NOW outside ORIGINAL +- CH'
        else: rec.update(ok=True, grams=g * GRAIN)
        out.append(rec)
    return out, decoded

if __name__ == '__main__':
    mode, layout = sys.argv[1], sys.argv[2]
    if mode == 'ocr':
        p0, p1 = int(sys.argv[3]), int(sys.argv[4]); tasks = []
        for page in range(p0, p1 + 1):
            im, braw, b, bl, y0, y1 = page_layout(page, LAYOUTS[layout]); print(page, len(bl), 'blocks', bl, flush=True)
            for bi in range(len(bl)): tasks.append((page, bi, layout))
        with mp.Pool(min(16, len(tasks))) as pool, open('ocr_%s.jsonl' % layout, 'w') as f:
            for recs in pool.imap(do_block, tasks):
                for r in recs: f.write(json.dumps(r) + '\n')
                f.flush(); print(recs[0]['page'], recs[0]['block'], len(recs), flush=True)
    else:
        import pandas as pd
        rows = [json.loads(l) for l in open('ocr_%s.jsonl' % layout)]; lo, hi = (100, 260) if layout == 'gezer' else (100, 520)
        out, decoded = parse_layout(rows, lo, hi); df = pd.DataFrame(out); df.to_csv('ocr_%s_parsed.csv' % layout, index=False)
        print('decoded X notation:', {k: str(v) for k, v in decoded.items()})
        print('rows', len(df), 'ok', int(df.ok.sum())); print(df.groupby('page').ok.agg(['size', 'sum']))
        print(df[~df.ok].why.value_counts())
