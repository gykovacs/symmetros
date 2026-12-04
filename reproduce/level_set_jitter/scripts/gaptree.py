"""HIERARCHICAL PATTERN JITTER (prototype, 2026-11-23; outside the package).

Pattern jitter holds every run of the linkage length L rigid and moves the runs.  The hierarchical form keeps the record's whole
single-linkage hierarchy at the lengths L*2^k (k any integer): two neighbouring objects are joined at length t exactly when the gap
between them is at most t, so keeping every membership at every L*2^k is keeping, for every gap between neighbours (on log mass),
its bracket (L*2^k, L*2^(k+1)]; ties (gap 0) stay ties.  Variants of the copies (all with L the only parameter):

  'iid'   every gap drawn afresh, uniformly in its bracket, the first object held: copies independent, exact for any statistic
          (H0: given the brackets, the gaps are independent and uniform in them).
  'ends'  as 'iid' but both ends held: the gaps conditioned on their sum (exact by a Metropolis chain on pairs of gaps, each pair
          moved jointly keeping its sum and both brackets; serial copies as Besag-Clifford).
"""
import numpy as np

L0 = np.log(1.02)
TIE = 1e-9                                                               # gaps below this (log scale) are ties (floating-point rounding of equal written values)


def brackets(y, L=L0):
    g = np.diff(y); pos = g > 1e-12
    k = np.full(g.shape, -10**6, int); k[pos] = np.ceil(np.log2(g[pos]/L) - 1e-12).astype(int) - 1     # g in (L 2^k, L 2^(k+1)]
    lo = np.where(pos, L*2.0**k, 0.0); hi = np.where(pos, 2*lo, 0.0)
    return g, lo, hi


def copies_iid(y, B, rng, L=L0):
    g, lo, hi = brackets(y, L)
    G = lo + (hi - lo)*rng.random((B, len(g)))
    return np.hstack([np.full((B, 1), y[0]), y[0] + np.cumsum(G, 1)])


def _sweep(G, lo, hi, rng, idx):
    """one pass of pair moves on the free gaps idx: pick pairs (i, j), keep G_i + G_j, draw G_i uniformly on the allowed interval"""
    m = len(idx)
    if m < 2: return
    perm = rng.permutation(idx); a, b = perm[:m//2], perm[m//2:2*(m//2)]
    s = G[a] + G[b]; l = np.maximum(lo[a], s - hi[b]); h = np.minimum(hi[a], s - lo[b])
    ga = l + (h - l)*rng.random(len(a)); G[a] = ga; G[b] = s - ga


def tree(y, L=L0):
    """the single-linkage tree at the lengths L*2^k: a node is (start, end) of a block of sorted objects, its children the blocks left
    when the gaps above half its length are cut; a leaf a tie group (or a block whose gaps are all zero).  Returned as nested lists:
    leaf = int (size); node = (children, gaps between them)"""
    g = np.diff(y)
    def build(a, b, t):                                                   # objects a..b-1, every gap inside at most t
        if b - a == 1 or not np.any(g[a:b - 1] > TIE): return int(b - a)
        while True:
            cut = np.where(g[a:b - 1] > t/2)[0]
            if len(cut): break
            t /= 2
        edges = [a] + list(a + cut + 1) + [b]
        return ([build(edges[i], edges[i + 1], t/2) for i in range(len(edges) - 1)], g[a + cut].copy(), t)      # t: the node's length (its children cut above t/2)
    t = L
    while g.max() > t: t *= 2
    return build(0, len(y), t)


def copies_perm(y, B, rng, L=L0):
    """every node's children laid in a uniformly random order, with its separating gaps in a uniformly random order: every membership
    at every length L*2^k kept, every gap value kept (so both ends), independent copies"""
    T = tree(y, L); out = np.empty((B, len(y)))
    def lay(node):
        if isinstance(node, int): return np.zeros(node)
        ch, gp = node[0], node[1]; o = rng.permutation(len(ch)); gs = rng.permutation(gp); parts = []; pos = 0.0
        for i, c in enumerate(o):
            seg = lay(ch[c]); parts.append(pos + seg); pos = pos + seg[-1] + (gs[i] if i < len(gs) else 0.0)
        return np.concatenate(parts)
    for b in range(B): out[b] = y[0] + lay(T)
    return out


def copies_ends(y, B, rng, L=L0, burn=20, step=5):
    """both ends held: a reversible chain of pair moves (each a Gibbs draw of one gap given the pair's sum); the record is the start and
    serial copies are drawn as Besag-Clifford (a forward run to a hub, then independent forward runs from the hub)"""
    g, lo, hi = brackets(y, L); idx = np.where(hi > 0)[0]
    def run(G, k):
        G = G.copy()
        for _ in range(k): _sweep(G, lo, hi, rng, idx)
        return G
    H = run(g, burn); out = np.empty((B, len(y)))
    for b in range(B):
        Gb = run(H, burn); out[b] = np.concatenate([[y[0]], y[0] + np.cumsum(Gb)])
    return out


def _size(node): return node if isinstance(node, int) else sum(_size(c) for c in node[0])


def copies_mode(y, B, rng, L=L0, mode='mirror'):
    # 'hyb': nodes whose children are separated by gaps above L (the runs of pattern jitter) permuted, every node below rotated/reflected
    """'mirror': every node keeps or reverses its children (and gaps) with probability 1/2;  'size': children of the same size class
    (floor log2 of the object count) exchange places, the separating gaps permuted.  Both a uniform draw on a group acting on the record:
    independent copies, exact for any statistic; every membership at every length L*2^k and every gap value kept"""
    T = tree(y, L); out = np.empty((B, len(y)))
    sizes = {}
    def cls(node):
        k = id(node)
        if k not in sizes: sizes[k] = np.array([int(np.log2(_size(c))) for c in node[0]])
        return sizes[k]
    def lay(node):
        if isinstance(node, int): return np.zeros(node)
        ch, gp, t = node; m = len(ch)
        if mode == 'mirror' or (mode == 'hybm' and t/2 < L*(1 - 1e-9)):
            if rng.random() < .5: o = np.arange(m); gs = gp
            else: o = np.arange(m)[::-1]; gs = gp[::-1]
        elif mode in ('hyb', 'hybm') and t/2 >= L*(1 - 1e-9):                       # above the linkage: the runs permuted freely (pattern jitter's level)
            o = rng.permutation(m); gs = rng.permutation(gp)
        elif mode in ('dih', 'hyb'):                                               # rotate the children (gaps in their slots), then reflect
            o = np.roll(np.arange(m), int(rng.integers(m))); gs = gp
            if rng.random() < .5: o = o[::-1]; gs = gp[::-1]
        else:
            c = cls(node); o = np.arange(m)
            for v in np.unique(c):
                w = np.where(c == v)[0]
                if len(w) > 1: o[w] = rng.permutation(w)
            gs = rng.permutation(gp)
        parts = []; pos = 0.0
        for i, j in enumerate(o):
            seg = lay(ch[j]); parts.append(pos + seg); pos = pos + seg[-1] + (gs[i] if i < len(gs) else 0.0)
        return np.concatenate(parts)
    for b in range(B): out[b] = y[0] + lay(T)
    return out


def dendrogram(y):
    """the record's single-linkage dendrogram, read off the gaps: a segment is cut at its largest gap (all gaps equal to it, to 1e-12),
    recursively, down to tie groups (gaps below TIE).  Nested lists as in tree(): leaf = int, node = (children, gaps between them)"""
    g = np.diff(y)
    def build(a, b):
        if b - a == 1: return 1
        seg = g[a:b - 1]; m = seg.max()
        if m <= TIE: return int(b - a)
        cut = np.where(seg >= m*(1 - 1e-12))[0]; edges = [a] + list(a + cut + 1) + [b]
        return ([build(edges[i], edges[i + 1]) for i in range(len(edges) - 1)], seg[cut].copy())
    import sys; sys.setrecursionlimit(max(10000, 4*len(y)))
    return build(0, len(y))


def copies_swap(y, B, rng, span=None):
    """every node of the dendrogram kept or reversed with probability 1/2 (for two children: swapped): every merge height kept exactly,
    a uniform draw on a group, independent copies, exact for any statistic; no parameter"""
    T = dendrogram(y); out = np.empty((B, len(y)))
    def width(node): return 0.0 if isinstance(node, int) else sum(width(c) for c in node[0]) + float(np.sum(node[1]))
    W = {}
    def lay(node):
        if isinstance(node, int): return np.zeros(node)
        ch, gp = node; m = len(ch)
        if span is not None and id(node) not in W: W[id(node)] = width(node)
        if (span is not None and W[id(node)] > span) or rng.random() < .5: o = range(m); gs = gp       # (a node wider than span held)
        else: o = range(m - 1, -1, -1); gs = gp[::-1]
        parts = []; pos = 0.0
        for i, j in enumerate(o):
            seg = lay(ch[j]); parts.append(pos + seg); pos = pos + seg[-1] + (gs[i] if i < len(gs) else 0.0)
        return np.concatenate(parts)
    for b in range(B): out[b] = y[0] + lay(T)
    return out


def reltree(y, ratio=2.0):
    """RELATIVE BANDS: a segment is cut at every gap within a factor `ratio` of its own largest gap (no global ladder, no L); the blocks
    between are its children, recursively, down to tie groups.  A node's largest gap and its children depend only on the gaps inside it,
    which every move below keeps, so the tree is the same for the record and every copy."""
    g = np.diff(y)
    def build(a, b):
        if b - a == 1: return 1
        seg = g[a:b - 1]; m = seg.max()
        if m <= TIE: return int(b - a)
        cut = np.where(seg > m/ratio)[0]; edges = [a] + list(a + cut + 1) + [b]
        return ([build(edges[i], edges[i + 1]) for i in range(len(edges) - 1)], seg[cut].copy())
    import sys; sys.setrecursionlimit(max(10000, 4*len(y)))
    return build(0, len(y))


def copies_rel(y, B, rng, move='mirror', ratio=2.0):
    T = reltree(y, ratio); out = np.empty((B, len(y)))
    def lay(node):
        if isinstance(node, int): return np.zeros(node)
        ch, gp = node; m = len(ch); o = np.arange(m); gs = gp
        if move == 'dih': o = np.roll(o, int(rng.integers(m)))
        if rng.random() < .5: o = o[::-1]; gs = gp[::-1]
        parts = []; pos = 0.0
        for i, j in enumerate(o):
            seg = lay(ch[j]); parts.append(pos + seg); pos = pos + seg[-1] + (gs[i] if i < len(gs) else 0.0)
        return np.concatenate(parts)
    for b in range(B): out[b] = y[0] + lay(T)
    return out


def _fixed_tree(y, L=L0):
    T = tree(y, L)
    def strip(n): return n if isinstance(n, int) else ([strip(c) for c in n[0]], n[1])
    return strip(T)


def copies_grid(y, B, rng, which='fixed', move='mirror'):
    """THE GRID OF SEAM-FREE FORMS.  Tree: 'fixed' (bands L*2^k) or 'rel' (cut at the gaps within a factor 2 of a segment's own largest
    gap).  Move at every node, independently: 'mirror' (keep or reverse the children, gaps with them), 'gaps' (the separating gaps
    permuted, the children's order kept: every block keeps its neighbours), 'both' (gaps permuted, then keep or reverse).  Each a
    uniform draw on a group that keeps the tree: independent copies, exact for any statistic."""
    T = _fixed_tree(y) if which == 'fixed' else reltree(y)
    out = np.empty((B, len(y)))
    def lay(node):
        if isinstance(node, int): return np.zeros(node)
        ch, gp = node; m = len(ch); o = np.arange(m); gs = gp
        if move in ('gaps', 'both'): gs = rng.permutation(gp)
        if move in ('mirror', 'both') and rng.random() < .5: o = o[::-1]; gs = gs[::-1]
        parts = []; pos = 0.0
        for i, j in enumerate(o):
            seg = lay(ch[j]); parts.append(pos + seg); pos = pos + seg[-1] + (gs[i] if i < len(gs) else 0.0)
        return np.concatenate(parts)
    for b in range(B): out[b] = y[0] + lay(T)
    return out


def copies_slide(y, B, rng, k=10, mirror=True, L=L0):
    """MIRROR AND SLIDE on the fixed-band tree.  Slide: an interior child of a node moves between its neighbours, its two separating
    gaps keeping their sum and both staying in the node's band (t/2, t] (a Gibbs draw, uniform on the allowed range): the tree is kept.
    A sweep slides the odd interior children of every node, then the even ones (non-overlapping Gibbs updates: reversible).  Copies:
    Besag-Clifford serial (k sweeps from the record to a hub, k sweeps from the hub to each copy); the mirror flags drawn fresh for every
    copy (independent of the gaps, uniform).  Exact for any statistic."""
    T = tree(y, L); nodes = []
    def collect(n):
        if isinstance(n, int): return
        nodes.append(n)
        for c in n[0]: collect(c)
    collect(T)
    G0 = [n[1].copy() for n in nodes]; LO = [n[2]/2 for n in nodes]; HI = [n[2] for n in nodes]
    def sweep(G):
        for par in (0, 1):
            for j, g in enumerate(G):
                m = len(g)
                if m < 2: continue
                i = np.arange(1 + par, m, 2)                              # the child between gaps i-1 and i
                if not len(i): continue
                a, b = g[i - 1], g[i]; s = a + b; lo = np.maximum(LO[j]*(1 + 1e-12), s - HI[j]); hi = np.minimum(HI[j], s - LO[j]*(1 + 1e-12))
                na = lo + (hi - lo)*rng.random(len(i)); g[i - 1] = na; g[i] = s - na
    def run(G, n):
        G = [g.copy() for g in G]
        for _ in range(n): sweep(G)
        return G
    H = run(G0, k); out = np.empty((B, len(y)))
    for b in range(B):
        Gb = run(H, k); idx = {id(n): j for j, n in enumerate(nodes)}
        def lay(node):
            if isinstance(node, int): return np.zeros(node)
            ch = node[0]; gp = Gb[idx[id(node)]]; m = len(ch); o = np.arange(m); gs = gp
            if mirror and rng.random() < .5: o = o[::-1]; gs = gp[::-1]
            parts = []; pos = 0.0
            for ii, jj in enumerate(o):
                seg = lay(ch[jj]); parts.append(pos + seg); pos = pos + seg[-1] + (gs[ii] if ii < len(gs) else 0.0)
            return np.concatenate(parts)
        out[b] = y[0] + lay(T)
    return out


import numba


@numba.njit(cache=True)
def _rank_sweeps(G, start, nodeof, LO, HI, pairs, nsteps, seed):
    """random-scan Gibbs on gap pairs (p, p+1) of one node: their sum kept, both in the node's band, and the order of the node's gaps
    (by value, then position) unchanged.  G flat gaps; start[j] the first gap of node j; nodeof[p] its node; pairs: the first gap of
    every movable pair.  Reversible for the uniform law on the allowed set."""
    np.random.seed(seed)
    for _ in range(nsteps):
        p = pairs[np.random.randint(len(pairs))]; q = p + 1; j = nodeof[p]; a0 = G[p]; b0 = G[q]; s = a0 + b0
        lo = max(LO[j], s - HI[j]); hi = min(HI[j], s - LO[j])
        for r in range(start[j], start[j + 1]):
            if r == p or r == q: continue
            g = G[r]
            if g < a0 or (g == a0 and r < p): lo = max(lo, g)
            else: hi = min(hi, g)
            if g < b0 or (g == b0 and r < q): hi = min(hi, s - g)
            else: lo = max(lo, s - g)
        if a0 < b0 or (a0 == b0 and p < q): hi = min(hi, s/2)
        else: lo = max(lo, s/2)
        if hi > lo:
            a = lo + (hi - lo)*np.random.random(); G[p] = a; G[q] = s - a


def copies_rankslide(y, B, rng, k=10, mirror=True, L=L0):
    """MIRROR AND RANK-KEEPING SLIDE on the fixed-band tree: as copies_slide, but a slide must keep the order of the node's gaps (the
    gradient of a pile kept as an order, only the magnitudes move).  Besag-Clifford serial, k sweeps; mirror flags fresh per copy."""
    T = tree(y, L); nodes = []
    def collect(n):
        if isinstance(n, int): return
        nodes.append(n)
        for c in n[0]: collect(c)
    collect(T)
    sizes = np.array([len(n[1]) for n in nodes]); start = np.concatenate([[0], np.cumsum(sizes)]).astype(np.int64)
    G0 = np.concatenate([n[1] for n in nodes]).astype(float); nodeof = np.repeat(np.arange(len(nodes)), sizes).astype(np.int64)
    LO = np.array([n[2]/2 for n in nodes])*(1 + 1e-12); HI = np.array([n[2] for n in nodes])
    pairs = np.array([p for j in range(len(nodes)) for p in range(start[j], start[j + 1] - 1)], dtype=np.int64)
    nst = k*max(len(pairs), 1)
    def run(G):
        G = G.copy()
        if len(pairs): _rank_sweeps(G, start, nodeof, LO, HI, pairs, nst, int(rng.integers(2**31)))
        return G
    H = run(G0); out = np.empty((B, len(y))); idx = {id(n): j for j, n in enumerate(nodes)}
    for b in range(B):
        Gb = run(H)
        def lay(node):
            if isinstance(node, int): return np.zeros(node)
            j = idx[id(node)]; ch = node[0]; gp = Gb[start[j]:start[j + 1]]; m = len(ch); o = np.arange(m); gs = gp
            if mirror and rng.random() < .5: o = o[::-1]; gs = gp[::-1]
            parts = []; pos = 0.0
            for ii, jj in enumerate(o):
                seg = lay(ch[jj]); parts.append(pos + seg); pos = pos + seg[-1] + (gs[ii] if ii < len(gs) else 0.0)
            return np.concatenate(parts)
        out[b] = y[0] + lay(T)
    return out
