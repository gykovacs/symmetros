"""OCR of the numeric cells of the Petrie stone-weight registers.
Each cell is taken from the binary page with the rules removed; its connected components are split into digits and the mid-dot (the decimal point,
a small component); the digits are read three ways (the whole cell at psm 7 and 8, each component alone at psm 10) and every reading is kept as a
candidate; the dot's place gives the decimal point. Raw strings to JSON lines.   usage: python ocr.py 87 102   (page range, inclusive)"""
import cv2, numpy as np, sys, os, json, re, subprocess, tempfile, multiprocessing as mp
LOOKALIKE = str.maketrans({'l': '1', 'I': '1', '|': '1', '!': '1', 'O': '0', 'o': '0', 'S': '5', 'B': '8', 'Z': '2'})
from structure import page_structure, text_rows

COLS = {'no': (0, 1), 'form': (2, 3), 'grs': (3, 4), 'x': (4, 5), 'unit': (5, 6)}

def tess(img, white, psm=7):
    with tempfile.NamedTemporaryFile(suffix='.png', delete=False, dir=os.environ.get('TMPDIR', '/tmp')) as f: path = f.name
    cv2.imwrite(path, img); cmd = ['tesseract', path, '-', '--psm', str(psm), '--oem', '1']
    if white: cmd += ['-c', 'tessedit_char_whitelist=' + white]
    try: out = subprocess.run(cmd, capture_output=True, text=True, timeout=60).stdout.strip()
    finally: os.unlink(path)
    return out.replace('\n', ' ').strip()

def pad(img, scale=2.0):
    img = cv2.resize(img, None, fx=scale, fy=scale, interpolation=cv2.INTER_CUBIC)
    return cv2.copyMakeBorder(img, 30, 30, 40, 40, cv2.BORDER_CONSTANT, value=255)

def components(binc):
    """components of a binary cell crop (ink = 255): list of (x0, y0, w, h, area); merged when x-ranges overlap (a digit drawn in two strokes)"""
    n, lab, st, _ = cv2.connectedComponentsWithStats(binc, 8); comps = [tuple(int(v) for v in st[i]) for i in range(1, n) if st[i][4] >= 6]
    comps.sort(key=lambda c: c[0]); merged = []
    for c in comps:
        if merged:
            m = merged[-1]; ov = min(m[0] + m[2], c[0] + c[2]) - max(m[0], c[0])
            if ov > 0.5 * min(m[2], c[2]):
                x0 = min(m[0], c[0]); y0 = min(m[1], c[1]); x1 = max(m[0] + m[2], c[0] + c[2]); y1 = max(m[1] + m[3], c[1] + c[3]); merged[-1] = (x0, y0, x1 - x0, y1 - y0, m[4] + c[4]); continue
        merged.append(c)
    return merged

def read_numeric_cell(gray, binc, digits_white='0123456789'):
    """candidate digit strings and the dot position of a numeric cell"""
    comps = components(binc)
    if not comps: return dict(cands=[], dots=None, ncomp=0)
    H = binc.shape[0]; comps = [c for c in comps if not (c[3] >= 0.9 * H and c[2] <= 10)]          # rule remnants: full-height hairlines
    if not comps: return dict(cands=[], dots=None, ncomp=0)
    hs = np.array([c[3] for c in comps]); hmed = np.median(hs[hs >= 0.5 * hs.max()]) if len(hs) else 0
    digits = [c for c in comps if c[3] >= 0.45 * hmed and c[4] >= 15]; dots = [c for c in comps if c not in digits and c[3] < 0.4 * hmed and c[2] < 0.6 * hmed]
    if not digits: return dict(cands=[], dots=None, ncomp=len(comps))
    x0 = min(c[0] for c in digits); x1 = max(c[0] + c[2] for c in digits); y0 = min(c[1] for c in digits); y1 = max(c[1] + c[3] for c in digits)
    # the dot: a small component between digits or after the last; its place = digits to its right
    dot_right = None
    for d in dots:
        cx = d[0] + d[2] / 2
        if cx > x0 - 2 and cx < x1 + 0.8 * hmed: dot_right = sum(1 for c in digits if c[0] + c[2] / 2 > cx)
    # the digits-only image (dots and specks removed), on white
    mask = np.zeros_like(binc)
    for c in digits: mask[c[1]:c[1] + c[3], c[0]:c[0] + c[2]] = binc[c[1]:c[1] + c[3], c[0]:c[0] + c[2]]
    img = 255 - mask[max(0, y0 - 3):y1 + 3, max(0, x0 - 3):x1 + 3]
    cands = set()
    for psm in (7, 8):
        s = tess(pad(img), digits_white, psm).replace(' ', '')
        if s: cands.add(s)
    for psm in (7, 8):                                                                   # the grey cell as scanned
        s = tess(pad(gray), digits_white, psm).replace(' ', '')
        if s: cands.add(s)
    s = tess(pad(gray, 3.0), digits_white, 7).replace(' ', '')
    if s: cands.add(s)
    _, otsu = cv2.threshold(gray, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU); s = tess(pad(otsu), digits_white, 7).replace(' ', '')
    if s: cands.add(s)
    if digits_white == '0123456789':                                                     # unwhitelisted readings: thin 1s come back as l, I, |; map the look-alikes
        for psm in (7, 8):
            s = tess(pad(gray), None, psm); t = re.sub(r'[^0-9]', '', s.translate(LOOKALIKE))
            if t and len(re.sub(r'[^0-9lI|!OoSBZ.\s]', '', s)) >= 0.7 * len(s.strip()): cands.add(t)
    if len(digits) == 1 and digits[0][2] < 0.35 * digits[0][3]: cands.add('1')                 # a lone upright stroke
    return dict(cands=sorted(cands), dots=dot_right, ncomp=len(digits), shapes=[(c[2], c[3]) for c in digits])

def do_block(args):
    page, bi, blk, y0, y1 = args; im = cv2.imread('pg-%03d.pgm' % page, 0); b, _, _, _ = page_structure(im)
    rows = text_rows(b, blk[3] + 4, blk[6] - 4, y0, y1); out = []
    for ri, (ya, yb) in enumerate(rows):
        rec = dict(page=page, block=bi, row=ri, y=int(ya), h=int(yb - ya)); pa = 5
        for name, (a, c) in COLS.items():
            ys, ye, xs, xe = max(0, ya - pa), yb + pa, blk[a] + 4, blk[c] - 4; binc = b[ys:ye, xs:xe]; g = im[ys:ye, xs:xe]
            if name == 'x':
                rec['x'] = read_numeric_cell(g, binc, '0123456789/'); rec['x_free'] = tess(pad(255 - binc), None, 7)
            else: rec[name] = read_numeric_cell(g, binc)
        out.append(rec)
    return out

if __name__ == '__main__':
    p0, p1 = int(sys.argv[1]), int(sys.argv[2]); tasks = []
    for page in range(p0, p1 + 1):
        im = cv2.imread('pg-%03d.pgm' % page, 0); b, bl, y0, y1 = page_structure(im)
        for bi, blk in enumerate(bl): tasks.append((page, bi, blk, y0, y1))
        print(page, len(bl), 'blocks', flush=True)
    with mp.Pool(min(16, len(tasks))) as pool, open('ocr_%d_%d.jsonl' % (p0, p1), 'w') as f:
        for recs in pool.imap(do_block, tasks):
            for r in recs: f.write(json.dumps(r) + '\n')
            f.flush(); print(recs[0]['page'], recs[0]['block'], len(recs), flush=True)
