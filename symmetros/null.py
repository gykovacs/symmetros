"""THE NULL: level-set jitter, the level-set gas in fixed cells (docs/null.md).

Every level set moves except the root and the
spines (level sets touching the first or the last bin, on held ground); a moving level set is re-placed inside its parent, order kept,
>= 1 empty bin between neighbours, its CENTRE in its cell of a FIXED half-octave grid anchored at the parent's start (the bottom: the
record's minimum), never re-drawn (cfg.cell_fixed); a held parent touching an end keeps its free children off the end bins (rigidify,
K = -6).

The latent histogram, in bins of cfg.bin_width (2 %) anchored at the latent minimum, is read as level sets piled on each other: a run at
height h is a maximal stretch of bins with count >= h, its children the runs at h + 1 inside it.  A copy shifts every free level set
horizontally: each run's free children are placed uniformly among the placements that keep their order, >= 1 bin apart, inside the run's
stretch, with each child's centre in its cell of a fixed grid of cfg.grid_cell octaves anchored at the run's start (rigidify decides which
level sets are held: the root and the spines).  Every object moves with the level set at its height in its bin (heights a uniformly
random permutation within the bin, fresh per draw) and keeps its within-bin offset.  The kernel is symmetric on labelled configurations,
so with the copies drawn serially (one chain of moves through the record, the record at a uniformly random position, cfg.serial_step
moves between recorded copies; Besag & Clifford 1989) or from a hub (cfg.sampling 'parallel') the record and its copies are exchangeable
under H0 (tests/test_null.py; tests/test_exact_enumeration.py checks it by enumeration).

    copies(y, cfg, B, rng)    B copies of the latent configuration y (cfg.sampling); returns (C, info)
    tree(cnt)                 the tree of level sets of a count profile;  log2cell_cells(T, G)  the null cell's size in bits"""
import numpy as np, numba as nb


def tree(cnt):
    """flat arrays of the tree: per node a, b (bins), held, the stretch [sa, sb] of its free children; children in CSR (kptr, kids)"""
    nbins = len(cnt); A = [0]; Bn = [nbins - 1]; H = [0]; HELD = [1]; kids = [[]]; SA = [0]; SB = [nbins - 1]; order = [0]; head = 0
    while head < len(order):
        v = order[head]; head += 1; a, b, j = A[v], Bn[v], H[v]; jn = j + 1; runs = []; i = a
        while i <= b:
            if cnt[i] >= jn:
                k = i
                while k + 1 <= b and cnt[k + 1] >= jn: k += 1
                runs.append((i, k)); i = k + 1
            else: i += 1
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
    m = len(A); kptr = np.zeros(m + 1, np.int64); kl = []
    for v in range(m): kptr[v + 1] = kptr[v] + len(kids[v]); kl += kids[v]
    return dict(a=np.array(A, np.int64), b=np.array(Bn, np.int64), held=np.array(HELD, np.int64), sa=np.array(SA, np.int64), sb=np.array(SB, np.int64), kptr=kptr, kids=np.array(kl, np.int64), nbins=nbins)


def log2cell_cells(T, G, noff=16, start=False, fixed=False):
    """log2 of the cells class (the number of placements: order kept, >= 1 bin apart, inside the stretch, every free child's centre in its
    cell), the mean over noff evenly spaced grid offsets; the same interval rule as _cells (compiled)"""
    Gn = np.asarray(T['Gn'], float) if 'Gn' in T else np.full(len(T['a']), float(G))
    return _log2cell_cells(T['a'], T['b'], T['held'], T['sa'], T['sb'], T['kptr'], T['kids'], Gn, 1 if fixed else int(noff), bool(start), bool(fixed))


@nb.njit(cache=True)
def _log2cell_cells(A, Bn, HELD, SA, SB, kp, kd, Gn, noff, start=False, fixed=False):
    tot = 0.0; m = A.shape[0]; nb_max = 1
    for v in range(m): nb_max = max(nb_max, Bn[v] - A[v] + 3)
    Ls = np.empty(nb_max + kd.shape[0] + 2, np.int64); Rs = np.empty_like(Ls); Ws = np.empty_like(Ls)
    for o in range(noff):
        for v in range(m):
            nf = 0; a = A[v]; G = Gn[v]; ph = 0.0 if fixed else (o + .5)/noff*G
            for t in range(kp[v], kp[v + 1]):
                c = kd[t]
                if HELD[c]: continue
                w = Bn[c] - A[c] + 1; h = 0.0 if start else .5*(w - 1); rc = A[c] - a; k = np.floor((rc + h - ph)/G)
                lr = int(np.ceil(k*G + ph - h))
                while np.floor((lr + h - ph)/G) < k: lr += 1
                while np.floor((lr - 1 + h - ph)/G) == k: lr -= 1
                hr = int(np.floor((k + 1)*G + ph - h))
                while np.floor((hr + h - ph)/G) > k: hr -= 1
                while np.floor((hr + 1 + h - ph)/G) == k: hr += 1
                Ls[nf] = max(a + lr, SA[v]); Rs[nf] = min(a + hr, SB[v] - w + 1); Ws[nf] = w; nf += 1
            if nf == 0: continue
            f = np.ones(Rs[0] - Ls[0] + 1); logs = 0.0
            for i in range(1, nf):
                Lp = Ls[i - 1]; Rp = Rs[i - 1]; wp = Ws[i - 1]; Li = Ls[i]; Ri = Rs[i]
                cf = np.zeros(f.shape[0] + 1)
                for t in range(f.shape[0]): cf[t + 1] = cf[t] + f[t]
                g = np.empty(max(Ri - Li + 1, 0)); mx = 0.0
                for t in range(Li, Ri + 1):
                    q = t - wp - 1 - Lp + 1
                    if q < 0: q = 0
                    if q > Rp - Lp + 1: q = Rp - Lp + 1
                    g[t - Li] = cf[q]
                    if cf[q] > mx: mx = cf[q]
                f = g
                if mx > 0:
                    f = f/mx; logs += np.log2(mx)
            s = f.sum() if f.shape[0] > 0 else 0.0
            tot += logs + np.log2(max(s, 1e-300))
    return tot/noff


@nb.njit(cache=True)
def _bounds(A, Bn, SA, SB, fr, nf, a, v, G, ph, by_start, L, R):
    """the rooms L[i]..R[i] (start positions in the current state's frame, before the parent's displacement is added) of the free
    children fr[:nf] of node v: inside the stretch [SA, SB], each centre (or start, by_start) in its cell of G bins anchored at the parent's
    start plus ph"""
    for i in range(nf):
        c = fr[i]; w = Bn[c] - A[c] + 1; h = 0.0 if by_start else 0.5*(w - 1); rc = A[c] - a
        k = np.floor((rc + h - ph)/G)
        lr = int(np.ceil(k*G + ph - h))
        while np.floor((lr + h - ph)/G) < k: lr += 1
        while np.floor((lr - 1 + h - ph)/G) == k: lr -= 1
        hr = int(np.floor((k + 1)*G + ph - h))
        while np.floor((hr + h - ph)/G) > k: hr -= 1
        while np.floor((hr + 1 + h - ph)/G) == k: hr += 1
        lo_ = a + lr; hi_ = a + hr
        if lo_ < SA[v]: lo_ = SA[v]
        if hi_ > SB[v] - w + 1: hi_ = SB[v] - w + 1
        L[i] = lo_; R[i] = hi_


@nb.njit(cache=True)
def _forward(A, Bn, fr, nf, L, R, F, CF):
    """forward counts F[i, p - L[i]] (rescaled per child) of the joint placements (order kept, >= 1 bin apart); returns the log of the
    number of joint placements (-inf if none)"""
    for i in range(nf):
        if R[i] < L[i]: return -np.inf
    logc = 0.0
    for p in range(L[0], R[0] + 1): F[0, p - L[0]] = 1.0
    for i in range(1, nf):
        wp = Bn[fr[i - 1]] - A[fr[i - 1]] + 1; n0 = R[i - 1] - L[i - 1] + 1; CF[0] = 0.0
        for j in range(n0): CF[j + 1] = CF[j] + F[i - 1, j]
        mx = 0.0
        for p in range(L[i], R[i] + 1):
            q = p - wp - 1 - L[i - 1] + 1
            if q < 0: q = 0
            if q > n0: q = n0
            F[i, p - L[i]] = CF[q]
            if CF[q] > mx: mx = CF[q]
        if mx <= 0: return -np.inf
        for p in range(L[i], R[i] + 1): F[i, p - L[i]] /= mx
        logc += np.log(mx)
    tot = 0.0
    for p in range(L[nf - 1], R[nf - 1] + 1): tot += F[nf - 1, p - L[nf - 1]]
    if tot <= 0: return -np.inf
    return logc + np.log(tot)


@nb.njit(cache=True)
def _cells(A, Bn, HELD, SA, SB, kptr, kids, nbins, ncopies, seed, G, fixed=True, by_start=False):
    """CELL-CONFINED COMPOSITIONS: at every run, its free children placed uniformly among the placements that keep their order, >= 1 bin
    between neighbours, inside the run's stretch, each child's centre (or start, by_start) in its cell of G bins anchored at the run's start
    (fixed, declared; else plus an offset drawn per copy and run).  Uniform by a forward count (dynamic
    programme over the children in order) and a backward draw."""
    np.random.seed(seed); m = A.shape[0]; out = np.empty((ncopies, nbins), np.int64); start = np.empty(m, np.int64)
    fr = np.empty(nbins + 2, np.int64); L = np.empty(nbins + 2, np.int64); R = np.empty(nbins + 2, np.int64)
    cs_ = np.empty(nbins + 2, np.int64); ce_ = np.empty(nbins + 2, np.int64)
    F = np.zeros((nbins + 2, nbins + 2)); CF = np.zeros(nbins + 3)
    for e in range(ncopies):
        start[0] = 0
        for v in range(m):
            a = A[v]; b = Bn[v]; d = start[v] - a; k0 = kptr[v]; k1 = kptr[v + 1]; nf = 0
            for t in range(k0, k1):
                c = kids[t]
                if HELD[c]: start[c] = A[c] + d                  # held: stays with its parent
                else: fr[nf] = c; nf += 1
            if nf > 0:
                ph = 0.0 if fixed else np.random.random()*G
                _bounds(A, Bn, SA, SB, fr, nf, a, v, G, ph, by_start, L, R)
                if _forward(A, Bn, fr, nf, L, R, F, CF) == -np.inf:     # unreachable: the current placement always satisfies its own rules
                    raise ValueError('a run has no allowed placement')
                lim = R[nf - 1]
                for i in range(nf - 1, -1, -1):
                    if lim > R[i]: lim = R[i]
                    tot = 0.0
                    for p in range(L[i], lim + 1): tot += F[i, p - L[i]]
                    u = np.random.random()*tot; acc = 0.0; pick = L[i]
                    for p in range(L[i], lim + 1):
                        acc += F[i, p - L[i]]
                        if acc >= u and F[i, p - L[i]] > 0: pick = p; break
                    start[fr[i]] = pick + d
                    if i > 0: lim = pick - (Bn[fr[i - 1]] - A[fr[i - 1]] + 1) - 1
            nc = k1 - k0
            for i in range(nc): cs_[i] = start[kids[k0 + i]]; ce_[i] = start[kids[k0 + i]] + Bn[kids[k0 + i]] - A[kids[k0 + i]] + 1
            p = a + d; t = 0; q = a; tk = k0
            while q <= b:
                if tk < k1 and q == A[kids[tk]]:
                    q = Bn[kids[tk]] + 1; tk += 1; continue
                while t < nc and p == cs_[t]:
                    p = ce_[t]; t += 1
                out[e, q] = p; p += 1; q += 1
    return out


def _level_index(T, cnt):
    """at[b, h] = the level set (run) at height h containing bin b, h = 1..cnt[b] (unit ladder: a node's cut = its depth; root = 0)"""
    a, b, kp, kd = T['a'], T['b'], T['kptr'], T['kids']; m = len(a); H = np.zeros(m, np.int64); st = [0]
    while st:
        v = st.pop()
        for k in kd[kp[v]:kp[v + 1]]: H[k] = H[v] + 1; st.append(k)
    at = np.full((len(cnt), int(cnt.max()) + 1), -1, np.int64)
    for v in range(1, m): at[a[v]:b[v] + 1, H[v]] = v
    return at


@nb.njit(cache=True)
def _level_dest(P, bins, A, Bn, at, seed):
    """the level transport: per copy, the objects of every bin get heights 1..count (a uniform random permutation); an object at height h
    of bin k moves with the level set v = at[k, h]: to v's start in the copy plus k's offset inside v.  P is the bin placement (every
    level set is a contiguous block in it; its start = the minimum of P over its bins)."""
    np.random.seed(seed)
    nc = P.shape[0]; n = bins.shape[0]; nbins = P.shape[1]; m = A.shape[0]; D = np.empty((nc, n))
    order = np.argsort(bins); starts = np.zeros(nbins + 1, np.int64)
    for i in range(n): starts[bins[i] + 1] += 1
    for k in range(nbins): starts[k + 1] += starts[k]
    st = np.empty(m, np.int64)
    for c in range(nc):
        for v in range(m):
            mn = 1 << 60
            for k in range(A[v], Bn[v] + 1):
                if P[c, k] < mn: mn = P[c, k]
            st[v] = mn
        for k in range(nbins):
            s0 = starts[k]; L = starts[k + 1] - s0
            if L == 0: continue
            perm = np.random.permutation(L)
            for t in range(L):
                i = order[s0 + t]; v = at[k, perm[t] + 1]
                D[c, i] = st[v] + (k - A[v])
    return D


def rigidify(T, K):
    """which level sets are held.  K = -6 (declared): the root and the spines (touching the first or the last bin) on held
    ground; every other level set moves; every held parent touching an end keeps its free children off the end bins.  K = 0: as tree()
    holds them (an only child of a held parent held too).  K = -2: a level set moves iff its parent is immobile and it is not a spine;
    everything on a moving one rides with it.  The held set is a function of the tree alone,
    which the moves preserve, so the test stays exact."""
    if not K: return T
    held = T['held'].copy(); kp, kd = T['kptr'], T['kids']
    if K == -6:                                                  # declared: a level set is held iff it is the root or a spine on held
        nbins = int(T['nbins']); held = np.zeros(len(held), np.int64); held[0] = 1   # ground; every other level set moves (children of moving ones too);
        for v in range(len(held)):                                   # every held parent touching an end keeps its free children off the end bins
            for t in range(kp[v], kp[v + 1]):
                c = kd[t]; spine = T['a'][c] == 0 or T['b'][c] == nbins - 1
                held[c] = 1 if (held[v] and spine) else 0
        sa, sb = T['sa'].copy(), T['sb'].copy()
        for v in range(len(held)):
            if not held[v] or kp[v] == kp[v + 1]: continue
            a, b = T['a'][v], T['b'][v]; first, last = kd[kp[v]], kd[kp[v + 1] - 1]; sa[v], sb[v] = a, b
            if a == 0: sa[v] = T['b'][first] + 2 if T['a'][first] == 0 else 1
            if b == nbins - 1: sb[v] = T['a'][last] - 2 if T['b'][last] == nbins - 1 else nbins - 2
        T = dict(T); T['held'] = held; T['sa'] = sa; T['sb'] = sb; return T
    if K == -2:                                                  # a level set moves iff its parent is immobile and it is not a spine;
        nbins = int(T['nbins']); held = np.ones(len(held), np.int64)    # everything on a moving stack rides with it (held relative to its parent)
        imm = np.zeros(len(held), bool); imm[0] = True               # immobile: fixed in the record's frame (the root, the spines on immobile ground)
        for v in range(len(held)):
            for t in range(kp[v], kp[v + 1]):
                c = kd[t]; spine = T['a'][c] == 0 or T['b'][c] == nbins - 1
                if imm[v] and not spine: held[c] = 0               # free: its whole stack moves
                imm[c] = imm[v] and spine
        sa, sb = T['sa'].copy(), T['sb'].copy()                    # an immobile parent touching an end keeps its free children off the end bins
        for v in range(len(held)):                                 # (for any number of children: a free child must never become a spine)
            if not imm[v] or kp[v] == kp[v + 1]: continue
            a, b = T['a'][v], T['b'][v]; first, last = kd[kp[v]], kd[kp[v + 1] - 1]; sa[v], sb[v] = a, b
            if a == 0: sa[v] = T['b'][first] + 2 if T['a'][first] == 0 else 1
            if b == nbins - 1: sb[v] = T['a'][last] - 2 if T['b'][last] == nbins - 1 else nbins - 2
        T = dict(T); T['held'] = held; T['sa'] = sa; T['sb'] = sb; return T
    raise ValueError('rigid_above must be 0, -2 or -6')


def sample_from(y, lo, nbins, ncopies, seed, cfg):
    """ncopies gas draws from the configuration y (log positions) on the grid anchored at lo"""
    tau = cfg.tau; bins = np.clip(np.floor((y - lo)/tau).astype(np.int64), 0, nbins - 1); cnt = np.bincount(bins, minlength=nbins)
    T = rigidify(tree(cnt), cfg.rigid_above); G = cfg.grid_cell*np.log(2.0)/tau
    P = _cells(T['a'], T['b'], T['held'], T['sa'], T['sb'], T['kptr'], T['kids'], nbins, ncopies, seed, G, bool(cfg.cell_fixed), bool(cfg.cell_start))
    frac = (y - lo)/tau - bins; T['cnt'] = cnt
    D = _level_dest(P, bins.astype(np.int64), T['a'], T['b'], _level_index(T, cnt), np.int64(seed) + 7919)
    return lo + (D + frac[None, :])*tau, T


def copies(y, cfg, B, rng):
    """B copies of the latent configuration y; info: log2cell (the null cell's size in bits), nbins.  cfg.sampling 'serial' (declared;
    Besag & Clifford 1989, serial): one chain of moves through y, y at a uniformly random position r in 0..B (r moves
    back, B - r forward; the moves are symmetric, so a move back is a move forward), the copies the chain's other B states: y and its
    copies are exchangeable under the null, and the p-value (the rank of y among the B + 1) is exact.  'parallel': a hub one move
    from y, every copy one move from the hub (Besag & Clifford 1989, parallel).  The grid (lo, nbins) is the record's throughout"""
    if cfg.null == 'pattern_jitter':
        from . import pattern_jitter; return pattern_jitter.copies(y, cfg, B, rng)
    lo = float(y.min()) - float(cfg.anchor)*cfg.tau; nbins = int(np.floor((y.max() - lo)/cfg.tau)) + 1     # the grid: anchored at the smallest value, shifted down by cfg.anchor bins (0 declared)
    if cfg.sampling == 'parallel':
        hub, T0 = sample_from(y, lo, nbins, 1, int(rng.integers(2**31)), cfg)
        C, T1 = sample_from(hub[0], lo, nbins, B, int(rng.integers(2**31)), cfg)
        return C, dict(log2cell=log2cell_cells(T0, cfg.grid_cell*np.log(2.0)/cfg.tau, start=cfg.cell_start, fixed=cfg.cell_fixed), nbins=nbins)
    r = int(rng.integers(0, B + 1)); out = []; T0 = None
    for k in (r, B - r):
        s = y
        for _ in range(k):
            for _m in range(max(1, int(cfg.serial_step))):
                nxt, T = sample_from(s, lo, nbins, 1, int(rng.integers(2**31)), cfg); s = nxt[0]
                if T0 is None: T0 = T
            out.append(s)
    if T0 is None: _, T0 = sample_from(y, lo, nbins, 1, int(rng.integers(2**31)), cfg)
    return np.vstack(out), dict(log2cell=log2cell_cells(T0, cfg.grid_cell*np.log(2.0)/cfg.tau, start=cfg.cell_start, fixed=cfg.cell_fixed), nbins=nbins, serial_r=r)
