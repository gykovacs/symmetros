"""THE FURTHER STEP'S SELECTION CHECK, FAST (cfg.fast_further).  The same decision as systems.selection(..., key) == key,
bit for bit, computed incrementally.

Blind below the bin, the statistic sees the bin counts only: the objects of a bin holding c objects sit at lo + (b + (j + 1/2)/c) tau,
j = 0..c-1 (profile.even).  Every object's share of N(u, w) (the units whose line has it within w) and of the cell counts behind E
(the units whose line has it within half a cell) is an interval of units, so a configuration's N and cell counts are sums of interval
indicators over its bins, and a proposal's are the current ones less the changed bins' old shares plus their new ones (difference
arrays, integers: exact).  The float steps that follow (E, z, the filter over the units, the sum over the tolerances) are the ones of
profile.profile, on arrays of the same shape: bit for bit the same.  The record's unit grid and the 'inside' mask depend on the
smallest and largest value of the view only: they are taken from the record and the check falls back to systems.selection whenever a state's
differ.  The naming (for the record's unit and tolerance the candidates are fixed) and the claiming rule are computed in a vectorised or
compiled form; where a decision there rests on a float sum whose order differs from systems.selection's (a margin below 1e-9, far above the
rounding error), systems.selection decides.  Any state whose two binnings (pinned.bins_of, profile.even) disagree goes to
systems.selection.  A Selector checks itself on the state it is built from and switches itself off if it disagrees (never seen)."""
import numpy as np, numba as nb
from scipy.ndimage import uniform_filter1d
from . import profile
from .lines import log_lines
from .naming import BASIC, name_unit

MARGIN = 1e-9
BUF0 = 2**20                # the cache of the (bin, count) shares: int32 entries at the start and at most (32 MB)
BUF_MAX = 2**23


@nb.njit(cache=True)
def _bins_counts(y, lo, nbins, tau, bins, cnt):
    """the bins of pinned.bins_of and the counts; False if profile.even's binning (floor + 1e-9, unclipped) differs for any object"""
    for k in range(nbins): cnt[k] = 0
    ok = True
    for i in range(y.shape[0]):
        t = (y[i] - lo)/tau; be = int(np.floor(t + 1e-9)); b = int(np.floor(t))
        if b < 0: b = 0
        if b > nbins - 1: b = nbins - 1
        if be != b: ok = False
        bins[i] = b; cnt[b] += 1
    return ok


@nb.njit(cache=True)
def _ends(cnt, lo, tau):
    """the smallest and largest value of the view (profile.even)"""
    a = 0
    while cnt[a] == 0: a += 1
    b = cnt.shape[0] - 1
    while cnt[b] == 0: b -= 1
    return lo + (a + (0 + .5)/cnt[a])*tau, lo + (b + ((cnt[b] - 1) + .5)/cnt[b])*tau


@nb.njit(cache=True)
def _intervals(b, c, sign, lo, tau, LV, W, q0, st1, qs, G, dA, buf, pos):
    """the shares of bin b holding c objects (the view's values lo + (b + (j + .5)/c) tau): for every object, line and tolerance the
    interval of units of profile.counts (the arithmetic of profile._difference), rows 0..nW-1 of the difference array dA[row, unit];
    for every object and line the interval of units of profile._within (the units whose line has it within half a cell G/2: the same
    comparisons, the boundaries estimated and then stepped exactly), rows nW + line.  pos < 0: added (times sign) to dA; else written
    as pairs of flat indices (where +1, where -1) to buf from pos on; the number written"""
    nq = qs.shape[0]; nL = LV.shape[0]; nW = W.shape[0]; stride = nq + 1; flat = dA.reshape(-1); t = pos
    for j in range(c):
        v = lo + (b + (j + .5)/c)*tau
        for l in range(nL):
            for k in range(nW):
                w = W[k]
                a = int(np.ceil(((v - LV[l] - w) - q0)/st1 - 1e-9)); h = int(np.floor(((v - LV[l] + w) - q0)/st1 + 1e-9))
                a = 0 if a < 0 else (nq if a > nq else a); h = -1 if h < -1 else (nq - 1 if h > nq - 1 else h)
                if h >= a:
                    if pos < 0: flat[k*stride + a] += sign; flat[k*stride + h + 1] -= sign
                    else: buf[t] = k*stride + a; buf[t + 1] = k*stride + h + 1; t += 2
            # first unit with v <= P + G/2 (P = qs[u] + LV[l]) and last unit with not (v < P - G/2) (profile._within's comparisons;
            # qs increasing and the float sums monotone in it)
            u1 = int(np.floor(((v - LV[l] - G/2) - q0)/st1)); u1 = 0 if u1 < 0 else (nq if u1 > nq else u1)
            while u1 > 0 and v <= (qs[u1 - 1] + LV[l]) + G/2: u1 -= 1
            while u1 < nq and not (v <= (qs[u1] + LV[l]) + G/2): u1 += 1
            u2 = int(np.floor(((v - LV[l] + G/2) - q0)/st1)); u2 = -1 if u2 < -1 else (nq - 1 if u2 > nq - 1 else u2)
            while u2 < nq - 1 and not (v < (qs[u2 + 1] + LV[l]) - G/2): u2 += 1
            while u2 >= 0 and v < (qs[u2] + LV[l]) - G/2: u2 -= 1
            if u2 >= u1:
                r = (nW + l)*stride
                if pos < 0: flat[r + u1] += sign; flat[r + u2 + 1] -= sign
                else: buf[t] = r + u1; buf[t + 1] = r + u2 + 1; t += 2
    return t - pos if pos >= 0 else 0


@nb.njit(cache=True)
def _delta(cnt0, cnt, dA, slot, sl, buf, nbuf, lo, tau, LV, W, q0, st1, qs, G):
    """dA (a copy of the base's difference array) moved from the counts cnt0 to cnt, every changed bin's old shares out and its new
    ones in; the shares of a (bin, count) are kept in buf once computed (slot, sl: where and how many; while buf has room).  Returns
    (the number of bins changed, the new fill of buf)"""
    flat = dA.reshape(-1); nL = LV.shape[0]; nW = W.shape[0]; k = 0
    for b in range(cnt.shape[0]):
        if cnt[b] == cnt0[b]: continue
        k += 1
        for side in range(2):
            c = cnt0[b] if side == 0 else cnt[b]; sign = -1 if side == 0 else 1
            if c == 0: continue
            s = slot[b, c]
            if s < 0:
                if nbuf + 2*c*nL*(nW + 1) > buf.shape[0]:
                    _intervals(b, c, sign, lo, tau, LV, W, q0, st1, qs, G, dA, buf, -1); continue
                m = _intervals(b, c, sign, lo, tau, LV, W, q0, st1, qs, G, dA, buf, nbuf); slot[b, c] = nbuf; sl[b, c] = m; s = nbuf; nbuf += m
            for t in range(s, s + sl[b, c], 2): flat[buf[t]] += sign; flat[buf[t + 1]] -= sign
    return k, nbuf


@nb.njit(cache=True)
def _cumsum_rows(d, out):
    """out[r, u] = sum of d[r, :u + 1] (integers)"""
    for r in range(out.shape[0]):
        s = 0
        for u in range(out.shape[1]):
            s += d[r, u]; out[r, u] = s


@nb.njit(cache=True)
def _zfast(Nint, Cint, insideT, G, W, hs, Z, F, margin):
    """the integrated profile in any summation order (Z, and F[tolerance, unit] the filtered z): the unit index of the largest Z and
    the tolerance index of the largest F at it; -1 where the largest is not ahead of the next by the margin (relative): the exact
    float steps decide then.  The rounding error here is below 1e-11 (sums of at most a few thousand terms of size <= 100)"""
    nL, nq = Cint.shape; nW = W.shape[0]; D = np.zeros(nq); Sz = np.empty(nq)
    for l in range(nL):
        for u in range(nq):
            if insideT[l, u]: D[u] += Cint[l, u]/G
    for u in range(nq): Z[u] = 0.0
    for k in range(nW):
        w2 = 2*W[k]
        for u in range(nq):
            E = w2*D[u]; Sz[u] = (Nint[k, u] - E)/np.sqrt(E + 1.0)
        h = hs[k]
        if h == 0:
            for u in range(nq): F[k, u] = Sz[u]
        else:
            m = 2*h + 1; t = 0.0
            for j in range(-h, h + 1): t += Sz[0 if j < 0 else (nq - 1 if j > nq - 1 else j)]
            F[k, 0] = t/m
            for u in range(1, nq):
                a = u + h; b = u - h - 1
                t += Sz[nq - 1 if a > nq - 1 else a] - Sz[0 if b < 0 else b]; F[k, u] = t/m
        for u in range(nq): Z[u] += F[k, u]
    i = 0
    for u in range(1, nq):
        if Z[u] > Z[i]: i = u
    for u in range(nq):
        if u != i and not (Z[i] - Z[u] > margin*(1.0 + np.abs(Z[i]))): return -1, -1
    kh = 0
    for k in range(1, nW):
        if F[k, i] > F[kh, i]: kh = k
    for k in range(nW):
        if k != kh and not (F[kh, i] - F[k, i] > margin*(1.0 + np.abs(F[kh, i]))): return i, -1
    return i, kh


@nb.njit(cache=True)
def _named_fast(cnt, lo, tau, ys, V, Vlo, Vhi, ncl, bw, hh, slot, store, nst, margin):
    """the naming scores (naming.basic_score for every candidate, its lines V grouped by candidate, ncl lines each): the counts within
    hh of the lines exact (the comparisons of basic_score), the Gaussian sums as sums of per-(bin, count) shares; the best candidate,
    or -1 where it is not ahead of the next by the margin (relative)"""
    nV = V.shape[0]; Es = np.zeros(nV)
    for b in range(cnt.shape[0]):
        c = cnt[b]
        if c == 0: continue
        k = slot[b, c]
        if k < 0:
            k = nst; nst += 1; slot[b, c] = k
            for t in range(nV): store[k, t] = 0.0
            for j in range(c):
                v = lo + (b + (j + .5)/c)*tau
                for t in range(nV):
                    z = (V[t] - v)/bw; store[k, t] += np.exp(-.5*z*z)
        for t in range(nV): Es[t] += store[k, t]
    n = ys.shape[0]; nc = ncl.shape[0]; sc = np.empty(nc); pos = 0; rt = bw*np.sqrt(2*np.pi)
    for ci in range(nc):
        if ncl[ci] == 0: sc[ci] = -np.inf; continue
        N = 0; E = 0.0
        for t in range(pos, pos + ncl[ci]):
            a = np.searchsorted(ys, Vlo[t], 'left'); b2 = np.searchsorted(ys, Vhi[t], 'right'); N += b2 - a; E += 2*hh*Es[t]/rt
        sc[ci] = N - E; pos += ncl[ci]
    best = 0
    for ci in range(1, nc):
        if sc[ci] > sc[best]: best = ci
    if not np.isfinite(sc[best]): return -1, nst
    for ci in range(nc):
        if ci != best and not (sc[best] - sc[ci] > margin*(1.0 + np.abs(sc[best]))): return -1, nst
    return best, nst


@nb.njit(cache=True)
def _sorted_view(cnt, lo, tau, out):
    i = 0
    for b in range(cnt.shape[0]):
        c = cnt[b]
        for j in range(c): out[i] = lo + (b + (j + .5)/c)*tau; i += 1


@nb.njit(cache=True)
def _claim(p, yv, bins, cnt, d, L, half, m0, sg, e, tau, first, objs, margin):
    """the claiming rule (systems.claimed) for the pile with tallest bin p: 1 claimed, 0 not, 2 a float margin too small (the original
    decides)"""
    Wp = half + tau/2; allin = True; tot = 0.0; ab = 0.0; lA = np.log(sg*np.sqrt(2*np.pi)); lB = np.log(2*Wp); c = 0
    for t in range(first[p], first[p + 1]):
        dp = d[objs[t]]
        if not (np.abs(dp) <= Wp + tau/2): allin = False
        x = -.5*((dp - m0)/sg)**2 - lA + lB; tot += x; ab += np.abs(x); c += 1
    if allin:
        tol = 0.1*margin*(ab + c*(np.abs(lA) + np.abs(lB)) + 1.0)
        if tot > tol: return 1
        if tot >= -tol: return 2
    m = (cnt[p] + e[p])/2; a = p; cc = p; nbins = cnt.shape[0]
    while a > 0 and cnt[a - 1] >= m: a -= 1
    while cc < nbins - 1 and cnt[cc + 1] >= m: cc += 1
    s = 0.0; k = 0; mx = 0.0
    for t in range(first[a], first[cc + 1]):
        s += yv[objs[t]]; k += 1
        if np.abs(yv[objs[t]]) > mx: mx = np.abs(yv[objs[t]])
    mean = s/k; dist = np.inf
    for j in range(L.shape[0]):
        if np.abs(mean - L[j]) < dist: dist = np.abs(mean - L[j])
    if np.abs(dist - half) <= margin*(1.0 + mx): return 2
    return 1 if dist <= half else 0


@nb.njit(cache=True)
def _peaks(yv, bins, cnt, d, L, half, m0, sg, e, tau, status, margin):
    """systems._pick's peaks: status[p] = -1 (not the tallest bin of a level set above its expectation), else _claim's code"""
    nbins = cnt.shape[0]; n = yv.shape[0]; first = np.zeros(nbins + 1, np.int64); objs = np.empty(n, np.int64); fill = np.empty(nbins, np.int64)
    for i in range(n): first[bins[i] + 1] += 1
    for k in range(nbins): first[k + 1] += first[k]
    for k in range(nbins): fill[k] = first[k]
    for i in range(n): objs[fill[bins[i]]] = i; fill[bins[i]] += 1          # the objects of every bin, in index order
    for k in range(nbins): status[k] = -1
    mc = 0
    for k in range(nbins):
        if cnt[k] > mc: mc = cnt[k]
    for h in range(1, mc + 1):
        k = 0
        while k < nbins:
            if cnt[k] >= h:
                s = k
                while k < nbins and cnt[k] >= h: k += 1
                p = s
                for q in range(s + 1, k):
                    if cnt[q] > cnt[p]: p = q
                if h <= e[p]: continue
                if status[p] == -1: status[p] = _claim(p, yv, bins, cnt, d, L, half, m0, sg, e, tau, first, objs, margin)
            else: k += 1


@nb.njit(cache=True)
def between(y, lo, hi):
    """np.searchsorted(y, hi, 'right') - np.searchsorted(y, lo, 'left') for y sorted and lo, hi [unit, line] arrays non-decreasing
    along the units (profile._masked_profile's counts): one sweep per line, integers, the same comparisons"""
    nq, nL = lo.shape; n = y.shape[0]; out = np.empty((nq, nL), np.int64)
    for l in range(nL):
        a = 0; b = 0
        for u in range(nq):
            while a < n and y[a] < lo[u, l]: a += 1
            while b < n and y[b] <= hi[u, l]: b += 1
            out[u, l] = b - a
    return out


@nb.njit(cache=True)
def masked_counts(y, P, w, kp):
    """N[unit] = the sum over the lines kept (kp[unit, line]) of the objects of the sorted y in [P - w, P + w] (profile._masked_profile's
    np.sum(np.where(kp, np.searchsorted(y, P + w, 'right') - np.searchsorted(y, P - w, 'left'), 0), axis=1)): integers, exact"""
    nq, nL = P.shape; n = y.shape[0]; N = np.zeros(nq, np.int64)
    for l in range(nL):
        a = 0; b = 0
        for u in range(nq):
            lo = P[u, l] - w; hi = P[u, l] + w
            while a < n and y[a] < lo: a += 1
            while b < n and y[b] <= hi: b += 1
            if kp[u, l]: N[u] += b - a
    return N


class Selector:
    """the check 'the state's selection is key' for one record's further step (systems.further).  check(y, S) -> bool, as
    systems.selection(y, S, ...)[0] == key; commit() after a proposal is taken (the incremental base follows the chain)"""

    def __init__(self, y, S, key, lo, nb_, prec, w, hgt, cfg):
        from . import systems
        self.sys = systems; self.key = key; self.lo = float(lo); self.nb = int(nb_); self.prec = prec; self.w = w; self.hgt = hgt; self.cfg = cfg
        self.tau = cfg.tau; self.n = len(y); self.stats = dict(fast=0, fallback=0, z_margin=0, name_margin=0, claim_margin=0, changed=0)
        a, b = profile.limits(cfg); self.W = np.exp(np.linspace(np.log(a), np.log(b), profile.TOLERANCES)); self.G = cfg.grid_cell*np.log(2.0)
        self.LV = log_lines(cfg.lineset); self.bins = np.empty(self.n, np.int64); cnt = np.empty(self.nb, np.int64)
        if not _bins_counts(np.ascontiguousarray(y, float), self.lo, self.nb, self.tau, self.bins, cnt) or key is None: self.on = False; return
        self.ends = _ends(cnt, self.lo, self.tau); ys = np.empty(self.n); _sorted_view(cnt, self.lo, self.tau, ys)
        Y = ys[None, :]; self.qs, self.st = profile.unit_grid(Y, cfg); nq = len(self.qs); self.q0 = self.qs[0]; self.st1 = self.qs[1] - self.qs[0] if nq > 1 else 1.0
        P = self.qs[:, None] + self.LV[None, :]; self.inside = (P > ys[0] - self.G/2) & (P < ys[-1] + self.G/2)
        self.hs = [int(round(w_/self.st)) if cfg.soft else 0 for w_ in self.W]
        self.cnt0 = cnt.copy(); self.dA0 = np.zeros((len(self.W) + len(self.LV), nq + 1), np.int64)
        self.slot = np.full((self.nb, self.n + 1), -1, np.int32); self.sl = np.zeros((self.nb, self.n + 1), np.int32); self.buf = np.empty(BUF0, np.int32); self.nbuf = 0
        self._delta(np.zeros(self.nb, np.int64), cnt, self.dA0)
        self.NC = np.empty((len(self.W) + len(self.LV), nq), np.int64); self.ysort = np.empty(self.n); self.status = np.empty(self.nb, np.int64)
        self.insideT = np.ascontiguousarray(self.inside.T); self.hsa = np.array(self.hs, np.int64); self.Zw = np.empty(nq); self.Fw = np.empty((len(self.W), nq))
        self.pending = None; self._naming_setup(ys)
        self.on = True; got = self.selection_key(y, S); self.on = (got == key)

    # ---------------------------------------------------------------- the naming for the key's unit and tolerance (naming.name_unit)
    def _naming_setup(self, ys):
        cfg = self.cfg; u, half = self.key[1], self.key[2]; self.name_u = None
        # the key holds rounded values; the exact u and half are those of the record's reading: recovered from the grid and W below
        iu = int(np.argmin(np.abs(np.exp(self.qs) - u))); ih = int(np.argmin(np.abs(self.W - half)))
        uu = float(np.exp(self.qs[iu])); hh = float(self.W[ih])
        if round(uu, 10) != u or round(hh, 10) != half: return
        self.iu, self.ih = iu, ih; self.name_u, self.name_w = uu, hh
        LV = self.LV; q = np.log(uu); cand = np.unique(np.r_[q, q + LV, q - LV]); lo_ = ys.min() + np.log(cfg.unit_from); cand = cand[(cand >= lo_) & (cand <= ys.max())]
        bw = cfg.bandwidth*np.log(2.0); V = []; own = []
        for ci, v in enumerate(cand):
            c = v + BASIC; c = c[(c > ys.min() - hh) & (c < ys.max() + hh)]
            V += list(c); own += [ci]*len(c)
        self.cand = cand; self.bw = bw; self.V = np.array(V, float); self.own = np.array(own, np.int64)
        self.ncl = np.bincount(self.own, minlength=len(cand)) if len(V) else np.zeros(len(cand), np.int64)
        self.Vlo = self.V - hh; self.Vhi = self.V + hh
        self.nslot = np.full((self.nb, self.n + 1), -1, np.int64); self.store = np.empty((max(4*self.nb, 64), max(len(self.V), 1))); self.nst = 0

    def _named(self, cnt, ys):
        """naming.name_unit(ys, u, half) for the key's u and half: the candidates' Gaussian sums from per-(bin, count) shares (cached),
        the counts exact; None where the top two scores are within the margin (the original decides)"""
        if not len(self.V): return None
        if self.nst + self.nb > len(self.store): self.store = np.vstack([self.store, np.empty_like(self.store)])
        best, self.nst = _named_fast(cnt, self.lo, self.tau, ys, self.V, self.Vlo, self.Vhi, self.ncl, self.bw, self.name_w, self.nslot, self.store, self.nst, MARGIN)
        return None if best < 0 else float(np.exp(self.cand[best]))

    # ---------------------------------------------------------------- the check
    def _original(self, y, S):
        self.stats['fallback'] += 1; return self.sys.selection(y, S, self.w, self.hgt, self.lo, self.nb, self.prec, self.cfg, self.key)[0]

    def _delta(self, cnt0, cnt, dA):
        if self.nbuf > len(self.buf)//2 and len(self.buf) < BUF_MAX: self.buf = np.concatenate([self.buf, np.empty(len(self.buf), np.int32)])
        k, self.nbuf = _delta(cnt0, cnt, dA, self.slot, self.sl, self.buf, self.nbuf, self.lo, self.tau, self.LV, self.W, self.q0, self.st1, self.qs, self.G); return k

    def _exact_reading(self):
        """the unit index and the tolerance index of the reading from self.Nint, self.Cint: the float steps of profile.profile and
        systems.reading, on arrays of the same shapes (bit for bit)"""
        C = np.ascontiguousarray(self.Cint.T); D = np.zeros((1, len(self.qs))); D[0] = np.sum(np.where(self.inside, C/self.G, 0.0), axis=1)
        Z = np.zeros((1, len(self.qs))); Zc = Z[0:profile.CHUNK]; Fs = []
        for k, w_ in enumerate(self.W):
            N = self.Nint[k].astype(float)[None, :]; E = 2*w_*D; Sz = (N - E)/np.sqrt(E + 1.0); h = self.hs[k]
            F = uniform_filter1d(Sz, 2*h + 1, axis=1, mode='nearest') if h else Sz; Zc += F; Fs.append(F)
        Z = Z/profile.TOLERANCES; i = int(np.argmax(Z[0])); return i, int(np.argmax([F[0, i] for F in Fs]))

    def check(self, y, S):
        self.pending = None
        if not self.on: return self._original(y, S) == self.key
        return self.selection_key(y, S, early=True) == self.key

    def commit(self):
        if self.pending is not None: self.cnt0, self.dA0 = self.pending; self.pending = None

    def selection_key(self, y, S, early=False):
        """the selection key of the state (y, S) as systems.selection computes it (with early: anything but the key once it differs)"""
        cfg = self.cfg; sysm = self.sys; y = np.ascontiguousarray(y, float); cnt = np.empty(self.nb, np.int64)
        if not _bins_counts(y, self.lo, self.nb, self.tau, self.bins, cnt) or _ends(cnt, self.lo, self.tau) != self.ends:
            return self._original(y, S)
        self.stats['fast'] += 1
        dA = self.dA0.copy(); self.stats['changed'] += self._delta(self.cnt0, cnt, dA); self.pending = (cnt, dA)
        _cumsum_rows(dA, self.NC); self.Nint = self.NC[:len(self.W)]; self.Cint = self.NC[len(self.W):]
        i, kh = _zfast(self.Nint, self.Cint, self.insideT, self.G, self.W, self.hsa, self.Zw, self.Fw, MARGIN)
        if i < 0 or kh < 0: self.stats['z_margin'] += 1; i, kh = self._exact_reading()
        u = float(np.exp(self.qs[i]))
        if early and round(u, 10) != self.key[1]: return None
        half = float(self.W[kh])
        if early and round(half, 10) != self.key[2]: return None
        _sorted_view(cnt, self.lo, self.tau, self.ysort); ys = self.ysort
        named = None
        if self.name_u is not None and u == self.name_u and half == self.name_w:
            named = self._named(cnt, ys)
            if named is None: self.stats['name_margin'] += 1
        if named is None: named = float(name_unit(ys, u, half, cfg)[0])
        if early and round(named, 10) != self.key[3]: return None
        # the piles (systems.selection after the reading)
        bins = self.bins; yv = sysm.view(y, self.lo, cfg); L = sysm.lattice(u, named, cfg)
        d = sysm.offsets(yv, L); on = np.abs(d) <= half; m0 = float(np.median(d[on])); sg = max(1.4826*float(np.median(np.abs(d[on] - m0))), self.prec); e = sysm.expectation(cnt.astype(float), self.nb, cfg)
        _peaks(yv, bins, cnt, d, L, half, m0, sg, e, self.tau, self.status, MARGIN); st = self.status
        unsure = np.flatnonzero(st == 2)
        for p in unsure: self.stats['claim_margin'] += 1; st[p] = 1 if sysm.claimed(yv, bins, cnt, int(p), d, L, half, m0, sg, e, self.tau) else 0
        P = np.flatnonzero(st == 1).astype(np.int64)
        if not len(P): return None
        w = self.w; hgt = self.hgt
        ok = (S[:, None] <= P[None, :]) & (P[None, :] <= (S + w)[:, None]) & (cnt[P][None, :] >= hgt[:, None]); ok[0] = False; ids = tuple(np.flatnonzero(ok.any(1)))
        return (ids, round(u, 10), round(half, 10), round(named, 10))
