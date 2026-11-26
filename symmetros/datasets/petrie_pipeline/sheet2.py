"""contact sheet for the other registers: python sheet2.py LAYOUT N seed"""
import cv2, numpy as np, pandas as pd, sys
from registers import page_layout, LAYOUTS
from structure import text_rows
layout = sys.argv[1]; n = int(sys.argv[2]); seed = int(sys.argv[3]); L = LAYOUTS[layout]; s0, s1 = L['strip']
df = pd.read_csv('ocr_%s_parsed.csv' % layout); d = df[df.ok].sample(min(n, int(df.ok.sum())), random_state=seed).sort_values(['page', 'block', 'row'])
tiles = []; cache = {}
for _, r in d.iterrows():
    if r.page not in cache: cache[r.page] = page_layout(int(r.page), L)
    im, braw, b, bl, y0, y1 = cache[r.page]; blk = bl[int(r.block)]; rows = text_rows(b, blk[s0] + 4, blk[s1] - 4, y0, y1); ya, yb = rows[int(r.row)]
    crop = im[max(0, ya - 8):yb + 8, blk[0]:blk[-2] + 2]; crop = cv2.resize(crop, None, fx=0.8, fy=0.8, interpolation=cv2.INTER_AREA)
    label = np.full((crop.shape[0], 560), 255, np.uint8)
    txt = '%g / %s = %g' % (r.grains, r.multiple, r.unit) + (('  now %g' % r.now) if 'now' in d.columns and not np.isnan(r.get('now', np.nan)) else '') + '  [%s]' % r.how
    cv2.putText(label, txt, (5, crop.shape[0] // 2 + 8), cv2.FONT_HERSHEY_SIMPLEX, 0.55, 0, 1, cv2.LINE_AA)
    cv2.putText(label, 'p%d b%d r%d' % (r.page, r.block, r.row), (5, 14), cv2.FONT_HERSHEY_SIMPLEX, 0.4, 128, 1, cv2.LINE_AA)
    tiles.append(np.hstack([crop, label]))
w = max(t.shape[1] for t in tiles); canvas = np.vstack([cv2.copyMakeBorder(t, 0, 4, 0, w - t.shape[1], cv2.BORDER_CONSTANT, value=200) for t in tiles])
cv2.imwrite('sheet_%s_%d.png' % (layout, seed), canvas); print('sheet_%s_%d.png' % (layout, seed), canvas.shape)
