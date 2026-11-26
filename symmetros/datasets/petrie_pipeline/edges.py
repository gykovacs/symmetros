"""augment the OCR records with the dot of the grains cell (dots.find_dot) and an edge flag per numeric cell: ink reaching the right rule
(a digit merged with the rule or cut by the cell margin drops the last digit — with the multiple cut alike the checksum passes at a tenth of the mass)"""
import cv2, numpy as np, json, sys
from structure import page_structure, text_rows, binarise
from dots import find_dot

def edge_flag(braw, x0, x1, ya, yb, hair=10):
    """does ink of the cell reach the rule at x1? components of the raw binary over [x0, x1 + 6]: a component containing the rule wider than a hairline,
    or a component ending within 3 px of the rule"""
    c = braw[ya:yb, x0:x1 + 6]; W = c.shape[1]; n, lab, st, _ = cv2.connectedComponentsWithStats(c, 8)
    for i in range(1, n):
        x, y, w, h, a = st[i]
        if a < 15: continue
        if x + w >= W - 5 and not (w <= hair and h >= 0.85 * c.shape[0]): return True
        if x + w >= W - 6 and w > hair + 6: return True
    return False

if __name__ == '__main__':
    path = sys.argv[1]; rows = [json.loads(l) for l in open(path)]; cache = {}; out = []
    for r in rows:
        p = r['page']
        if p not in cache:
            im = cv2.imread('pg-%03d.pgm' % p, 0); b, bl, y0, y1 = page_structure(im); cache[p] = (im, b, bl, y0, y1, binarise(im), {})
        im, b, bl, y0, y1, braw, rowsc = cache[p]; blk = bl[r['block']]
        if r['block'] not in rowsc: rowsc[r['block']] = text_rows(b, blk[3] + 4, blk[6] - 4, y0, y1)
        ya, yb = rowsc[r['block']][r['row']]; ys, ye = max(0, ya - 5), yb + 5
        r['grs']['edge'] = edge_flag(braw, blk[3] + 4, blk[4], ys, ye); r['x']['edge'] = edge_flag(braw, blk[4] + 4, blk[5], ys, ye); r['unit']['edge'] = edge_flag(braw, blk[5] + 4, blk[6], ys, ye)
        r['grs']['dot2'] = find_dot(im[ys:ye, blk[3] + 4:blk[4] - 4])[0]
        out.append(r)
    with open(path, 'w') as f:
        for r in out: f.write(json.dumps(r) + '\n')
    print(len(out), 'rows; x edge', sum(r['x']['edge'] for r in out), 'grs edge', sum(r['grs']['edge'] for r in out), 'dot2 found', sum(r['grs']['dot2'] is not None for r in out))
