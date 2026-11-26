"""the decimal dot of a hand-lettered number: Petrie's mid-dot is a small blob or dash at mid height, often touching the neighbouring digits"""
import cv2, numpy as np

def find_dot(gray, hair=10):
    """returns (digits to the right of the dot: 0 = trailing dot, 1 = one decimal, None = no dot found, the dot's column run)
    columns whose ink is a short mid-height span (<= 11 px) form the candidates; a run of 3..14 such columns bounded by taller ink or blank"""
    _, bw = cv2.threshold(gray, 0, 255, cv2.THRESH_BINARY_INV + cv2.THRESH_OTSU); H, W = bw.shape
    n, lab, st, _ = cv2.connectedComponentsWithStats(bw, 8)
    for i in range(1, n):
        x, y, w, h, a = st[i]
        if (h >= 0.85 * H and w <= hair) or a < 4 or (w <= hair and (x <= 1 or x + w >= W - 1)): bw[lab == i] = 0   # hairlines, specks, rule edges
    ys = np.where(bw.max(1) > 0)[0]
    if len(ys) == 0: return None, None
    ytop, ybot = ys[0], ys[-1]; hd = ybot - ytop
    if hd < 14: return None, None
    span = np.zeros(W, int); cen = np.zeros(W); ink = np.zeros(W, bool)
    for x in range(W):
        r = np.where(bw[:, x] > 0)[0]
        if len(r): ink[x] = True; span[x] = r[-1] - r[0] + 1; cen[x] = (r[-1] + r[0]) / 2
    thin = ink & (span <= 11) & (cen >= ytop + 0.3 * hd) & (cen <= ytop + 0.8 * hd)
    xs = np.where(thin)[0]
    if len(xs) == 0: return None, None
    runs = np.split(xs, np.where(np.diff(xs) > 1)[0] + 1); cands = []
    for run in runs:
        w = run[-1] - run[0] + 1
        if not (5 <= w <= 14) or run[-1] >= W - 3: continue
        # the dot must be a local blob: the span inside the run should be at least 3 px somewhere, and the run must not be the continuation of a crossbar
        if span[run].max() < 3: continue
        left_ink = ink[:run[0]].sum(); right = np.where(ink[run[-1] + 1:])[0]; right_ext = (right.max() + 1) if len(right) else 0
        if left_ink < 8: continue                                                                # nothing to the left: not a decimal point
        cands.append((run[0], run[-1], right_ext))
    if not cands: return None, None
    # the rightmost candidate whose right extent fits a trailing dot or one decimal
    for x0, x1, right_ext in sorted(cands, reverse=True):
        if right_ext <= 6: return 0, (x0, x1)
        if 8 <= right_ext <= 36: return 1, (x0, x1)
    return None, None
