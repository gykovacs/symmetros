"""table structure of a Petrie register page: the vertical rules (three blocks of seven columns) and the text rows of each block"""
import cv2, numpy as np, sys

def binarise(im): return cv2.adaptiveThreshold(im, 255, cv2.ADAPTIVE_THRESH_GAUSSIAN_C, cv2.THRESH_BINARY_INV, 51, 25)

def vertical_rules(b, klen=120, thr=1200):
    k = cv2.getStructuringElement(cv2.MORPH_RECT, (1, klen)); v = cv2.morphologyEx(b, cv2.MORPH_OPEN, k)
    prof = np.convolve(v.sum(0) / 255., np.ones(9), 'same'); xs = np.where(prof > thr)[0]
    if len(xs) == 0: return []
    groups = np.split(xs, np.where(np.diff(xs) > 10)[0] + 1); return [int(g.mean()) for g in groups]

PATTERN = (195, 100, 120, 77, 97)      # MAT|FORM, FORM|GRS, GRS|X, X|UNIT, UNIT|DETAIL spacings from the NO|MAT rule, at 400 dpi

def blocks(xs, tol=0.25):
    """blocks = runs of six rules (NO|MAT .. UNIT|DETAIL) whose spacings follow PATTERN; returns 8-tuples of x: left edge, the six rules, right end"""
    out = []; i = 0
    while i < len(xs):
        ok = i + 5 < len(xs) and all(abs((xs[i + j + 1] - xs[i + j]) - PATTERN[j]) <= tol * PATTERN[j] for j in range(5))
        if ok:
            left = xs[i - 1] if i > 0 and xs[i] - xs[i - 1] < 130 else xs[i] - 100
            right = xs[i + 6] if i + 6 < len(xs) and xs[i + 6] - xs[i + 5] < 300 else xs[i + 5] + 250
            out.append((left,) + tuple(xs[i:i + 6]) + (right,)); i += 6
        else: i += 1
    return out

def text_rows(b, x0, x1, y0, y1, min_gap=5, min_h=14):
    strip = b[y0:y1, x0:x1]; prof = (strip > 0).sum(1); ys = np.where(prof > 2)[0]
    if len(ys) == 0: return []
    groups = np.split(ys, np.where(np.diff(ys) > min_gap)[0] + 1)
    return [(y0 + int(g[0]), y0 + int(g[-1])) for g in groups if g[-1] - g[0] >= min_h]

def page_structure(im):
    """binary image with the rules removed, the blocks, the table's vertical extent"""
    b = binarise(im); xs = vertical_rules(b); bl = blocks(xs)
    k = cv2.getStructuringElement(cv2.MORPH_RECT, (1, 120)); v = cv2.morphologyEx(b, cv2.MORPH_OPEN, k)
    ys = np.where(v.sum(1) > 0)[0]; y0, y1 = int(ys[0]), int(ys[-1])
    kh = cv2.getStructuringElement(cv2.MORPH_RECT, (400, 1)); h = cv2.morphologyEx(b, cv2.MORPH_OPEN, kh)
    clean = b.copy(); clean[cv2.dilate(v, np.ones((3, 9), np.uint8)) > 0] = 0; clean[cv2.dilate(h, np.ones((7, 3), np.uint8)) > 0] = 0
    return clean, bl, y0, y1

if __name__ == '__main__':
    for p in map(int, sys.argv[1:]):
        im = cv2.imread('pg-%03d.pgm' % p, 0); b, bl, y0, y1 = page_structure(im); print(p, 'rules', vertical_rules(b)); print('  blocks', bl, 'y', y0, y1)
        vis = cv2.cvtColor(im, cv2.COLOR_GRAY2BGR)
        for blk in bl:
            for x in blk: cv2.line(vis, (x, y0), (x, y1), (0, 0, 255), 3)
            rows = text_rows(b, blk[3] + 4, blk[6] - 4, y0, y1); print('  block rows', len(rows))
            for a, c in rows: cv2.rectangle(vis, (blk[0] - 100, a), (blk[7], c), (255, 0, 0), 2)
        cv2.imwrite('vis-%03d.png' % p, cv2.resize(vis, None, fx=0.4, fy=0.4, interpolation=cv2.INTER_AREA))
