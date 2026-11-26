"""contact sheet of parsed rows for eye verification: the row's cells NO..UNIT from the scan beside the parsed values.  usage: python sheet.py parsed.csv N seed [ok|bad]"""
import cv2, numpy as np, pandas as pd, sys
from structure import page_structure, text_rows
df = pd.read_csv(sys.argv[1]); n = int(sys.argv[2]); seed = int(sys.argv[3]); which = sys.argv[4] if len(sys.argv) > 4 else 'ok'
d = df[df.ok] if which == 'ok' else df[~df.ok]; d = d.sample(min(n, len(d)), random_state=seed).sort_values(['page', 'block', 'row'])
tiles = []; cache = {}
for _, r in d.iterrows():
    if r.page not in cache:
        im = cv2.imread('pg-%03d.pgm' % r.page, 0); b, bl, y0, y1 = page_structure(im); cache[r.page] = (im, b, bl, y0, y1)
    im, b, bl, y0, y1 = cache[r.page]; blk = bl[int(r.block)]; rows = text_rows(b, blk[3] + 4, blk[6] - 4, y0, y1); ya, yb = rows[int(r.row)]
    crop = im[max(0, ya - 8):yb + 8, blk[0]:blk[6] + 2]; crop = cv2.resize(crop, None, fx=0.9, fy=0.9, interpolation=cv2.INTER_AREA)
    label = np.full((crop.shape[0], 520), 255, np.uint8)
    txt = ('%g / %s = %g  [%s]' % (r.grains, r.multiple, r.unit, r.how)) if r.ok else ('%s | %s | %s : %s' % (r.grs_raw, r.x_raw, r.unit_raw, str(r.why)[:30]))
    cv2.putText(label, txt, (5, crop.shape[0] // 2 + 8), cv2.FONT_HERSHEY_SIMPLEX, 0.6, 0, 1, cv2.LINE_AA)
    cv2.putText(label, 'p%d b%d r%d' % (r.page, r.block, r.row), (5, 16), cv2.FONT_HERSHEY_SIMPLEX, 0.4, 128, 1, cv2.LINE_AA)
    tiles.append(np.hstack([crop, label]))
w = max(t.shape[1] for t in tiles); canvas = np.vstack([cv2.copyMakeBorder(t, 0, 4, 0, w - t.shape[1], cv2.BORDER_CONSTANT, value=200) for t in tiles])
cv2.imwrite('sheet_%s_%d.png' % (which, seed), canvas); print('sheet_%s_%d.png' % (which, seed), canvas.shape)
