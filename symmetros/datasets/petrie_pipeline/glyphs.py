"""a digit reader trained on Petrie's own hand: the glyphs of the checksum-validated stone-register rows (grains and multiple cells whose component
count equals the accepted digit count) labelled by the accepted values; k-nearest-neighbours on 24 x 24 normalised glyphs.
python glyphs.py build  -> glyphs.npz (the training set) and a cross-validated accuracy"""
import cv2, numpy as np, json, re, sys, os
from structure import page_structure, text_rows
from ocr import components

SIZE = 24

def normalise(binc, c):
    x, y, w, h, a = c; g = binc[y:y + h, x:x + w]; s = max(w, h); canvas = np.zeros((s, s), np.uint8); canvas[(s - h) // 2:(s - h) // 2 + h, (s - w) // 2:(s - w) // 2 + w] = g
    v = cv2.resize(canvas, (SIZE, SIZE), interpolation=cv2.INTER_AREA).astype(np.float32) / 255.0
    return np.concatenate([v.ravel(), [w / max(h, 1)]])                                      # the aspect ratio as a feature (the 1 is narrow)

def digit_components(binc):
    """the digit components of a cell (specks, dots and hairlines dropped), left to right"""
    comps = components(binc); H = binc.shape[0]
    comps = [c for c in comps if not (c[3] >= 0.9 * H and c[2] <= 10)]
    if not comps: return []
    hs = np.array([c[3] for c in comps]); hmed = np.median(hs[hs >= 0.5 * hs.max()])
    return [c for c in comps if c[3] >= 0.45 * hmed and c[4] >= 15]

def build():
    import pandas as pd
    X = []; Y = []
    for jl, csv in (('ocr_87_87.jsonl', 'ocr_87_87_parsed.csv'), ('ocr_88_102.jsonl', 'ocr_88_102_parsed.csv')):
        rows = {(r['page'], r['block'], r['row']): r for r in map(json.loads, open(jl))}; df = pd.read_csv(csv); df = df[df.ok]; cache = {}
        for _, a in df.iterrows():
            r = rows[(a.page, a.block, a.row)]
            if a.page not in cache:
                im = cv2.imread('pg-%03d.pgm' % a.page, 0); b, bl, y0, y1 = page_structure(im); cache[a.page] = (b, bl, y0, y1, {})
            b, bl, y0, y1, rc = cache[a.page]; blk = bl[int(a.block)]
            if a.block not in rc: rc[a.block] = text_rows(b, blk[3] + 4, blk[6] - 4, y0, y1)
            ya, yb = rc[a.block][int(a.row)]; ys, ye = max(0, ya - 5), yb + 5
            for name, (p, q), label in (('grs', (3, 4), ('%g' % a.grains).replace('.', '')), ('x', (4, 5), a.multiple if '/' not in str(a.multiple) else None)):
                if label is None or 'last digit' in str(a.how): continue
                binc = b[ys:ye, blk[p] + 4:blk[q] - 4]; comps = digit_components(binc)
                if len(comps) != len(label): continue
                for c, ch in zip(comps, label): X.append(normalise(binc, c)); Y.append(int(ch))
    X = np.array(X, np.float32); Y = np.array(Y); np.savez('glyphs.npz', X=X, Y=Y); print('glyphs', len(Y), np.bincount(Y))
    from sklearn.neighbors import KNeighborsClassifier
    from sklearn.model_selection import cross_val_score
    print('5-fold accuracy', cross_val_score(KNeighborsClassifier(5, weights='distance'), X, Y, cv=5).mean())

_model = None
def model():
    global _model
    if _model is None:
        from sklearn.neighbors import KNeighborsClassifier
        d = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'glyphs.npz')); _model = KNeighborsClassifier(5, weights='distance').fit(d['X'], d['Y'])
    return _model

def read_cell(binc):
    """the cell's digits by the glyph reader: (digit string, decimal places from the small components, confidence = min posterior)"""
    comps = digit_components(binc)
    if not comps: return '', None, 0.0
    m = model(); F = np.array([normalise(binc, c) for c in comps]); P = m.predict_proba(F); s = ''.join(str(int(k)) for k in P.argmax(1)); conf = float(P.max(1).min())
    # the dot: a small component after a digit at mid height
    allc = components(binc); hmed = np.median([c[3] for c in comps]); x1 = max(c[0] + c[2] for c in comps); dots = None
    for c in allc:
        if c in comps or c[3] > 0.4 * hmed or c[2] > 0.6 * hmed or c[4] < 5: continue
        cy = c[1] + c[3] / 2; top = min(cc[1] for cc in comps)
        if top + 0.2 * hmed <= cy <= top + 0.85 * hmed and c[0] > comps[0][0]: dots = sum(1 for cc in comps if cc[0] + cc[2] / 2 > c[0] + c[2] / 2)
    return s, dots, conf

if __name__ == '__main__':
    if sys.argv[1] == 'build': build()
