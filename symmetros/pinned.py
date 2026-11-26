"""THE PINNED NULL: the level-set null with some level sets held in place (used by the further-system step, systems.py).

The tree of level sets is that of null.py (bins of cfg.bin_width; a level set at height h is a maximal run of bins with count >= h,
its children the runs at h + 1 inside it; held as in the first test (cfg.rigid_above = -6, declared: the root and the
spines on held ground, a held parent touching an end keeping its free children off the end bins; rule 0: an only child held exactly
when its parent is, the end level sets held).  In
addition a given set of nodes is held: a held node keeps its place, and its free siblings keep their order and stay at least one empty
bin from it, inside the room it leaves them.  The held set must be closed upward (a held node's parent is held), which holds when it
is made of whole chains from a bin's top level set down to the bottom.

A STATE is the vector of node starts and the labelled object positions.  step() makes one move of the kernel from any state: every
free child is placed uniformly among the placements that keep the order, >= 1 empty bin between siblings, inside the room its parent
and its held siblings leave, with its centre in its cell of a grid of cfg.grid_cell octaves starting at the parent's start (cfg.cell_fixed,
declared; False: the grid's offset drawn per state and parent); every object goes with the level set at its height in its bin (heights a fresh uniform permutation within the bin) and keeps
its in-bin offset.  The move is symmetric on labelled configurations (a mixture over cell offsets and permutations of symmetric
moves), checked by enumeration (tests/test_pinned.py).

    tree(cnt, hold)                 the tree with the nodes `hold` held: a, b, h (height), held, cl, ch (the room of each child), ...
    start(y, cfg, hold, mask)       -> (state arguments for step, the tree): from a configuration
    step(pos, S, *args, seed, only) one move of every row: (new positions, new node starts); only[row] = -1: every free level set is
                                    re-placed; = a node id: a LOCAL move, only that node's free children are re-placed (the node chosen
                                    independently of the state, e.g. uniformly among parents(T): a mixture of symmetric moves)
    parents(T)                      the nodes with a free child
"""
import numpy as np, numba as nb


def tree(cnt, hold=(), rule=-6):
    """flat arrays of the tree of the count profile cnt with the node ids `hold` held (ids in the order of this function: breadth
    first, children left to right; the ids do not depend on `hold`).  rule = -6 (declared, null.rigidify): held are the root
    and the spines on held ground, then the nodes `hold`; every held parent touching an end keeps its free children off the end bins.
    rule = 0: an only child held exactly when its parent is."""
    nbins = len(cnt); A = [0]; Bn = [nbins - 1]; H = [0]; HELD = [1]; kids = [[]]; SA = [0]; SB = [nbins - 1]; order = [0]; head = 0
    while head < len(order):
        v = order[head]; head += 1; a, b, j = A[v], Bn[v], H[v]; jn = j + 1
        occ = np.flatnonzero(cnt[a:b + 1] >= jn) + a; runs = []
        if len(occ):
            br = np.flatnonzero(np.diff(occ) > 1); st = np.r_[0, br + 1]; en = np.r_[br, len(occ) - 1]; runs = [(int(occ[s]), int(occ[e])) for s, e in zip(st, en)]
        ch = []
        for (c0, c1) in runs:
            A.append(c0); Bn.append(c1); H.append(jn); HELD.append(0); kids.append([]); SA.append(c0); SB.append(c1); ch.append(len(A) - 1); order.append(len(A) - 1)
        kids[v] = ch
        if not ch: continue
        if len(ch) == 1: HELD[ch[0]] = HELD[v]; continue          # an only child is held exactly when its parent is
        sa, sb = a, b
        if HELD[v] and (a == 0 or b == nbins - 1):
            first, last = ch[0], ch[-1]
            if A[first] == 0: HELD[first] = 1; sa = Bn[first] + 2
            elif a == 0: sa = 1
            if Bn[last] == nbins - 1: HELD[last] = 1; sb = A[last] - 2
            elif b == nbins - 1: sb = nbins - 2
        SA[v] = sa; SB[v] = sb
    m = len(A); CL = [0]*m; CH = [0]*m
    if rule == -6:                                                     # the declared rule (as null.rigidify, K = -6)
        HELD = [0]*m; HELD[0] = 1
        for v in order:
            for c in kids[v]: HELD[c] = 1 if (HELD[v] and (A[c] == 0 or Bn[c] == nbins - 1)) else 0
        for v in hold: HELD[int(v)] = 1
        for v in range(m):
            SA[v], SB[v] = A[v], Bn[v]
            if not HELD[v] or not kids[v]: continue
            first, last = kids[v][0], kids[v][-1]
            if A[v] == 0: SA[v] = Bn[first] + 2 if A[first] == 0 else 1
            if Bn[v] == nbins - 1: SB[v] = A[last] - 2 if Bn[last] == nbins - 1 else nbins - 2
    elif rule != 0: raise ValueError('rule must be 0 or -6')
    for v in hold: HELD[int(v)] = 1
    for v in range(m):                                                # per child: the room its held siblings leave it (record coordinates)
        lo_ = SA[v]
        for c in kids[v]:
            CL[c] = lo_
            if HELD[c]: lo_ = Bn[c] + 2
        hi_ = SB[v]
        for c in reversed(kids[v]):
            CH[c] = hi_
            if HELD[c]: hi_ = A[c] - 2
    kptr = np.zeros(m + 1, np.int64); kl = []; par = np.zeros(m, np.int64); aptr = np.zeros(m + 1, np.int64)
    for v in range(m):
        kptr[v + 1] = kptr[v] + len(kids[v]); kl += kids[v]
        for c in kids[v]: par[c] = v
    for c in range(1, m): aptr[c + 1] = aptr[c] + (Bn[par[c]] - A[par[c]] + 1)       # per child: one flag per start inside its parent (all allowed; a mask may forbid some)
    return dict(a=np.array(A, np.int64), b=np.array(Bn, np.int64), h=np.array(H, np.int64), held=np.array(HELD, np.int64), cl=np.array(CL, np.int64), ch=np.array(CH, np.int64),
                kptr=kptr, kids=np.array(kl, np.int64), par=par, aptr=aptr, al=np.ones(int(aptr[m]), np.int64), nbins=nbins)


def parents(T): return np.array([v for v in range(len(T['a'])) if any(not T['held'][c] for c in T['kids'][T['kptr'][v]:T['kptr'][v + 1]])], np.int64)


def bins_of(y, lo, nb, tau): return np.clip(np.floor((y - lo)/tau).astype(np.int64), 0, nb - 1)


def start(y, cfg, hold=(), mask=None):
    """the arguments of step() for the configuration y with the nodes `hold` held; mask(T, bins, cnt) may clear flags of T['al'] in place"""
    lo = float(y.min()); tau = cfg.tau; nb = int(np.floor((y.max() - lo)/tau)) + 1; b = bins_of(y, lo, nb, tau); cnt = np.bincount(b, minlength=nb); T = tree(cnt, hold, cfg.rigid_above)
    if mask is not None: mask(T, b, cnt)
    args = (T['a'], T['b'] - T['a'], T['h'], T['held'], T['cl'], T['ch'], np.zeros(len(T['a']), np.int64), T['kptr'], T['kids'], T['par'], T['aptr'], T['al'], nb, cfg.grid_cell*np.log(2.0)/tau, bool(cfg.cell_fixed), lo, tau)
    return args, T


@nb.njit(cache=True)
def step(pos, S, A0, w, Hh, HELD, CL0, CH0, GP, kptr, kids, par, aptr, AL, nbins, G, fixed, lo, tau, seed, only):
    np.random.seed(seed); R, m = S.shape; n = pos.shape[1]; newS = np.empty_like(S); newpos = np.empty_like(pos)
    A = np.empty(m, np.int64); Bn = np.empty(m, np.int64); CL = np.empty(m, np.int64); CH = np.empty(m, np.int64); start = np.empty(m, np.int64)
    mk = 0                                                              # the most children of a node: F's rows (row i < the free children of one node;
    for v in range(m):                                                  # the rows beyond are never touched)
        if kptr[v + 1] - kptr[v] > mk: mk = kptr[v + 1] - kptr[v]
    fr = np.empty(m + 1, np.int64); L = np.empty(m + 1, np.int64); Rr = np.empty(m + 1, np.int64); F = np.zeros((mk + 1, nbins + 2)); CF = np.zeros(nbins + 3)
    maxh = 0
    for v in range(m):
        if Hh[v] > maxh: maxh = Hh[v]
    at = np.empty((nbins, maxh + 2), np.int64); bins = np.empty(n, np.int64); cntb = np.empty(nbins + 1, np.int64); order = np.empty(n, np.int64); fill = np.empty(nbins, np.int64)
    for e in range(R):
        for v in range(m): A[v] = S[e, v]; Bn[v] = S[e, v] + w[v]
        CL[0] = 0; CH[0] = nbins - 1
        for v in range(1, m): dp = S[e, par[v]] - A0[par[v]]; CL[v] = CL0[v] + dp; CH[v] = CH0[v] + dp
        start[0] = A[0]
        for v in range(m):
            a = A[v]; d = start[v] - a; k0 = kptr[v]; k1 = kptr[v + 1]; nf = 0; g = GP[v]
            for t in range(k0, k1):
                c = kids[t]
                if HELD[c] or (only[e] >= 0 and v != only[e]): start[c] = A[c] + d          # held, or (a local move) not a child of the node being re-placed
                else: fr[nf] = c; nf += 1
            if nf == 0: continue
            ph = 0.0 if fixed else np.random.random()*G                # fixed cells (declared): the grid starts at the parent's start
            for i in range(nf):
                c = fr[i]; ww = Bn[c] - A[c] + 1; h = 0.5*(ww - 1); rc = A[c] - a
                k = np.floor((rc + h - ph)/G)
                lr = int(np.ceil(k*G + ph - h))
                while np.floor((lr + h - ph)/G) < k: lr += 1
                while np.floor((lr - 1 + h - ph)/G) == k: lr -= 1
                hr = int(np.floor((k + 1)*G + ph - h))
                while np.floor((hr + h - ph)/G) > k: hr -= 1
                while np.floor((hr + 1 + h - ph)/G) == k: hr += 1
                lo_ = a + lr; hi_ = a + hr
                if lo_ < CL[c]: lo_ = CL[c]
                if hi_ > CH[c] - ww + 1: hi_ = CH[c] - ww + 1
                L[i] = lo_; Rr[i] = hi_
            c = fr[0]
            for p in range(L[0], Rr[0] + 1): F[0, p - L[0]] = 1.0 if AL[aptr[c] + p - a] else 0.0
            for i in range(1, nf):
                c = fr[i]; wp = Bn[fr[i - 1]] - A[fr[i - 1]] + 1; n0 = Rr[i - 1] - L[i - 1] + 1; CF[0] = 0.0
                for j in range(max(n0, 0)): CF[j + 1] = CF[j] + F[i - 1, j]
                mx = 0.0
                for p in range(L[i], Rr[i] + 1):
                    q = p - wp - 1 - g - L[i - 1] + 1
                    if q < 0: q = 0
                    if q > n0: q = n0
                    f = CF[q] if AL[aptr[c] + p - a] else 0.0
                    F[i, p - L[i]] = f
                    if f > mx: mx = f
                if mx > 0:
                    for p in range(L[i], Rr[i] + 1): F[i, p - L[i]] /= mx
            lim = Rr[nf - 1]
            for i in range(nf - 1, -1, -1):
                if lim > Rr[i]: lim = Rr[i]
                tot = 0.0
                for p in range(L[i], lim + 1): tot += F[i, p - L[i]]
                u = np.random.random()*tot; acc = 0.0; pick = -1
                for p in range(L[i], lim + 1):
                    acc += F[i, p - L[i]]
                    if acc >= u and F[i, p - L[i]] > 0: pick = p; break
                if pick < 0: pick = A[fr[i]]
                start[fr[i]] = pick + d
                if i > 0: lim = pick - (Bn[fr[i - 1]] - A[fr[i - 1]] + 1) - 1 - g
        for v in range(m): newS[e, v] = start[v]
        # the objects: with the level set at a random height of their bin
        for k in range(nbins):
            cntb[k] = 0
            for hh in range(maxh + 2): at[k, hh] = -1
        cntb[nbins] = 0
        for v in range(1, m):
            for k in range(A[v], Bn[v] + 1): at[k, Hh[v]] = v
        for i in range(n):
            b = int(np.floor((pos[e, i] - lo)/tau))
            if b < 0: b = 0
            if b > nbins - 1: b = nbins - 1
            bins[i] = b; cntb[b + 1] += 1
        for k in range(nbins): cntb[k + 1] += cntb[k]
        for k in range(nbins): fill[k] = cntb[k]
        for i in range(n): order[fill[bins[i]]] = i; fill[bins[i]] += 1
        for k in range(nbins):
            s0 = cntb[k]; Lk = cntb[k + 1] - s0
            if Lk == 0: continue
            perm = np.random.permutation(Lk)
            for t in range(Lk):
                i = order[s0 + t]; v = at[k, perm[t] + 1]; newpos[e, i] = lo + (start[v] + (k - A[v]) + ((pos[e, i] - lo)/tau - k))*tau
    return newpos, newS
