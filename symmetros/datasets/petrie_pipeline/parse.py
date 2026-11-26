"""parse the OCR'd cells of the registers with the checksum grains / multiple = unit (Petrie's own arithmetic, unit to 0.1 grain, the register sorted by unit).
Each row: candidate grains values (the digit strings read, decimal point where the mid-dot was seen, else at 0 or 1 place), candidate multiples (the X column),
candidate units (the UNIT column: the full value at integer changes, elsewhere the changing decimal, which fixes the value given the running unit).
Pass 1 accepts a row when exactly one (grains, multiple) reproduces a unit candidate within the running window; pass 2 takes the rows whose unit cell
was unreadable and accepts a unique (grains, multiple) whose quotient lies between the accepted neighbours' units (the register is sorted)."""
import json, re, sys, numpy as np, pandas as pd
from fractions import Fraction

FRAC_WORDS = {'va': Fraction(1, 4), 'ya': Fraction(1, 4), '/a': Fraction(1, 4), '/4': Fraction(1, 4), '/2': Fraction(1, 2), 'v2': Fraction(1, 2), '/3': Fraction(1, 3), '/8': Fraction(1, 8), '/5': Fraction(1, 5), '/6': Fraction(1, 6), '/10': Fraction(1, 10), '/12': Fraction(1, 12), '/16': Fraction(1, 16), '/20': Fraction(1, 20)}
GRAIN = 0.06479891; WINDOW = (0.1, 1.5)          # the unit may fall below the running unit by 0.1 (rounding) and rise by 1.5 between consecutive rows

DIGIT_W = {'1': 0.31, '6': 0.63, '7': 0.63, '9': 0.63}      # digit width in units of the lettering height (Petrie's hand, calibrated on plate XXVII); others 0.78

def width_fits(s, cell, tol=0.35):
    """does the digit string s fit the ink width of the cell? (the sum of the digit components' widths against the string's predicted width;
    a multiple read with a zero too many or too few shifts the mass tenfold through the checksum, and the width is what tells 20 from 200)"""
    shapes = cell.get('shapes') or []
    if not shapes: return False
    h = max(hh for w, hh in shapes); meas = sum(w for w, hh in shapes if hh >= 0.4 * h); pred = sum(DIGIT_W.get(ch, 0.78) for ch in s) * h
    return abs(meas - pred) <= tol * h

def multiples(cell, free):
    """candidate multiples from the X cell: whole numbers whose digit string fits the cell's ink width; fractions from any reading"""
    out = {}
    for s in cell.get('cands', []):
        if not s or '?' in s: continue
        t = s.lower().replace('|', '').replace(']', '').replace(' ', '').replace('.', '').replace(',', '').replace('(', '').replace("'", '').replace('°', '').rstrip('/')
        if re.fullmatch(r'\d+', t) and int(t) > 0 and width_fits(t, cell): out.setdefault(Fraction(int(t)), len(t))
        elif re.fullmatch(r'\d+/\d+', t):
            a, b = t.split('/')
            if int(a) and int(b): out.setdefault(Fraction(int(a), int(b)), len(t))
    for s in list(cell.get('cands', [])) + [free or '']:
        t = (s or '').lower().replace(' ', '')
        for w, f in FRAC_WORDS.items():
            if w in t: out.setdefault(f, 2)
    return out

def grains_candidates(cell):
    """{value: placement}; the decimal point at 0 or 1 place (Petrie writes at most one decimal); the placement is used against the dot found in the cell"""
    out = {}
    for s in cell.get('cands', []):
        d = re.sub(r'\D', '', s or '')
        if not d or len(d) > 7 or '?' in s or int(d) == 0: continue
        for k in (0, 1): out[int(d) / 10 ** k] = k
    return out

def unit_candidates(cell, lo, hi, u_prev):
    """full values (digits/10 in range) and every value in the window with the decimal read"""
    out = set(); wlo, whi = (lo, hi) if u_prev is None else (max(lo, u_prev - WINDOW[0]), min(hi, u_prev + WINDOW[1]))
    for s in cell.get('cands', []):
        d = re.sub(r'\D', '', s or '')
        if not d or '?' in s: continue
        if len(d) >= 3 and lo <= int(d) / 10 <= hi: out.add(int(d) / 10)
        dec = int(d[-1]); n = int(np.floor(wlo))
        while n + dec / 10 <= whi + 1e-9:
            if n + dec / 10 >= wlo - 1e-9: out.add(round(n + dec / 10, 1))
            n += 1
    return out

def hits_for(G, M, U, ulo=None, uhi=None):
    """(g, m, u, placement) for every candidate pair that reproduces a unit candidate (or falls in the neighbours' interval)"""
    hits = []
    for g, k in G.items():
        for m in M:
            q = g / float(m); tol = 0.05 / float(m) + 0.06
            if U is not None: us = [u for u in U if abs(q - u) <= tol]
            else: us = [round(q, 1)] if ulo - tol <= q <= uhi + tol else []
            for u in us: hits.append((g, m, u, k))
    return hits

def choose(hits, dot):
    """the unique (grains, multiple) among the hits; two different pairs passing the checksum (a tenth of the mass with a tenth of the multiple) are
    resolved by the dot found in the grains cell when exactly one pair's decimal placement agrees with it, else the row is rejected as ambiguous;
    hits differing only in the last grain are the same reading"""
    if not hits: return None
    def same(hs):
        gs = sorted(set(h[0] for h in hs)); ms = set(h[1] for h in hs)
        if len(ms) == 1 and gs[-1] / gs[0] < 1.001: return hs[0][0] if len(gs) == 1 else float(np.median(gs)), hs[0][1], hs[0][2], 'last digit' if len(gs) > 1 else ''
        return None
    r = same(hits)
    if r: return r
    if dot is not None:
        hd = [h for h in hits if h[3] == dot]; r = same(hd) if hd else None
        if r: return r[0], r[1], r[2], (r[3] + ' by dot').strip()
    return None

def plate_range(rows):
    """the plate's unit range: the densest cluster of grains / multiple over all candidate pairs, +-15 %"""
    vals = []
    for r in rows:
        G = grains_candidates(r['grs']); M = multiples(r['x'], r.get('x_free'))
        vals += [g / float(m) for g in G for m in M]
    if len(vals) < 10: return None
    lv = np.log(np.array(vals)); bins = np.arange(lv.min(), lv.max() + 0.03, 0.03); h, e = np.histogram(lv, bins); k = np.argmax(np.convolve(h, np.ones(3), 'same'))
    c = np.exp(e[k] + 0.015); return c / 1.15, c * 1.15

def parse(rows):
    rows = sorted(rows, key=lambda r: (r['page'], r['block'], r['row'])); out = []; ranges = {}
    for page in sorted(set(r['page'] for r in rows)): ranges[page] = plate_range([r for r in rows if r['page'] == page])
    u_prev = None; m_prev = None; prev_page = None
    for r in rows:
        rng = ranges[r['page']]; rec = dict(page=r['page'], block=r['block'], row=r['row'], y=r['y'], no_raw='|'.join(r['no']['cands']), grs_raw='|'.join(r['grs']['cands']) + ('' if r['grs']['dots'] is None else ' d%d' % r['grs']['dots']), x_raw='|'.join(r['x']['cands'] + [r.get('x_free', '')]), unit_raw='|'.join(r['unit']['cands']), ok=False)
        if rng is None: rec['why'] = 'no range'; out.append(rec); continue
        if r['page'] != prev_page and u_prev is not None and not (rng[0] <= u_prev <= rng[1]): u_prev = None; m_prev = None        # a new standard
        prev_page = r['page']
        G = grains_candidates(r['grs']); M = multiples(r['x'], r.get('x_free')); U = unit_candidates(r['unit'], rng[0], rng[1], u_prev)
        if r['x'].get('edge') and r['grs'].get('edge') and any(m.denominator == 1 for m in M): M = {}; rec['why'] = 'cut at the rule'   # both numbers may have lost their last digit
        ditto = ''
        if r['x'].get('ncomp', 0) == 0 and m_prev is not None: M = {m_prev: 0}; ditto += ' x-ditto'            # blank cell = repetition of the line above (Petrie's convention)
        if r['unit'].get('ncomp', 0) == 0 and u_prev is not None: U = {u_prev}; ditto += ' u-ditto'
        rec['numbered'] = r['no'].get('ncomp', 0) > 0
        if not G: rec['why'] = 'no grains'
        elif not M: rec['why'] = rec.get('why', 'no multiple')
        elif not U: rec['why'] = 'no unit'
        else:
            hits = hits_for(G, M, U); ch = choose(hits, r['grs'].get('dot2'))
            if ch: g, m, u, note = ch; rec.update(grains=g, multiple=str(m), unit=u, grams=g * GRAIN, how='unit' + (' ' + note if note else '') + ditto, ok=True); u_prev = u; m_prev = m
            else: rec['why'] = 'no match' if not hits else 'ambiguous: ' + '; '.join('%g/%s=%g' % h[:3] for h in hits[:4])
        out.append(rec)
    # pass 2: the rows without a unit reading, between accepted neighbours
    for i, rec in enumerate(out):
        if rec['ok'] or rec.get('why') not in ('no unit', 'no match'): continue
        above = next((o for o in reversed(out[:i]) if o['ok'] and o['page'] == rec['page']), None); below = next((o for o in out[i + 1:] if o['ok'] and o['page'] == rec['page']), None)
        if above is None or below is None or below['unit'] - above['unit'] > 1.0 or below['unit'] < above['unit']: continue
        r = rows[i]; G = grains_candidates(r['grs']); M = multiples(r['x'], r.get('x_free'))
        if not G or not M: continue
        if r['x'].get('edge') and r['grs'].get('edge') and any(m.denominator == 1 for m in M): continue
        hits = hits_for(G, M, None, above['unit'], below['unit']); ch = choose(hits, r['grs'].get('dot2'))
        if ch: g, m, u, note = ch; rec.update(grains=g, multiple=str(m), unit=u, grams=g * GRAIN, how='interval' + (' ' + note if note else ''), ok=True, why='')
    return out, ranges

if __name__ == '__main__':
    path = sys.argv[1]; rows = [json.loads(l) for l in open(path)]; out, ranges = parse(rows); df = pd.DataFrame(out)
    for page in sorted(ranges): d = df[df.page == page]; print(page, 'range %s' % (None if ranges[page] is None else '%.0f-%.0f' % ranges[page]), 'rows', len(d), 'ok', int(d.ok.sum()), 'by', d[d.ok].how.str.split(' ').str[0].value_counts().to_dict())
    df.to_csv(path.replace('.jsonl', '_parsed.csv'), index=False)
    print(df[~df.ok].why.str.split(':').str[0].value_counts())
