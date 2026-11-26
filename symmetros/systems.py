"""A FURTHER SYSTEM: THE FIRST SYSTEM
PINNED, THE TEST CONDITIONED ON ITS READING.

WHAT IS TESTED.  Given the first reading (its unit, its tolerance, its named unit and the piles it claims, held in place), the
hypothesis is that the record is a uniform draw from the arrangements of its remaining level sets that give the same first reading.
The p-value is exact for that hypothesis, for any number of moves and any acceptance rate.  It is NOT a test of 'one unit system
against two': a record with one standard can fail the hypothesis and be given a further reading, namely
  - when the standard is kept in two versions further apart than the first reading's tolerance (two places, two periods): these are
    two lattices, and the step reads the second (simulate.two_sites; measured in reproduce/05_systems.py);
  - when piles of the first system are looser than its fitted offsets and stay free: a flank of the first lattice can then be read;
  - when the first test read only narrowly: the step is run only after a first reading, and that event is not part of the class.
The rate of such readings on records with one system is measured (reproduce/05_systems.py), not proven.  A further reading says:
beyond the pinned piles there is alignment that arrangements with the same first reading do not show.

THE SELECTION of a configuration (a function of the configuration and of the record's written precision alone): its reading, and
the piles the reading claims (the claiming rule and the shared lines).
  the reading   the unit of the largest integrated profile, the tolerance at which the profile at that unit peaks, the named unit
                (naming.name_unit); the offset m0 and the scatter sg (median, 1.4826 MAD, not below the written precision) of the
                objects within the tolerance of a line;
  the lines     the lines of the named unit's lattice that are also lines of the unit found's lattice (lattice());
  the piles     the level sets higher than the statistic's local expectation at their tallest bin (the leftmost if several; the
                expectation: the objects within half a cell, per unit length, times the bin) that the reading claims (claimed()):
                either the tallest bin's objects are more likely under offsets N(m0, sg) from their nearest line than spread evenly
                over the line's window, or the centre of the pile's top half (the bins around the tallest reaching halfway from the
                local expectation to the top) lies within the reading's tolerance of a line;
  H             every level set through such a tallest bin, top to bottom.
The selection is (H, unit, tolerance, named unit).  (No pile: the step is not run.)  Every layer of such a bin is held and nothing
can land on it, so the piles' tallest bins, their objects and the number of held layers over every bin follow from H and are the
same in every state with the same selection.

THE NULL AND THE TEST.  The class of the record: the states reachable by moves of the pinned null (pinned.py, H held) whose selection,
computed from scratch, equals the record's: copies in which the first system is read exactly as in the record.  A lazy move: a move of
the pinned null is proposed (with equal chances every free level set re-placed, or only one level set's children); it is taken if
the proposed state has the record's selection, otherwise the state stays.  Both proposals are symmetric, so the lazy move is
symmetric on the class, and so is any fixed number of lazy moves (cfg.moves).  The copies (cfg.sampling): 'serial' (declared)
one chain of blocks of cfg.moves lazy moves through the record, the record at a uniformly random position; 'parallel' a
hub cfg.moves lazy moves from the record, every copy cfg.moves lazy moves from the hub.  Either way, under the hypothesis 'the record
is uniformly distributed on its class' the record and its copies are exchangeable, whatever the acceptance rate.

THE STATISTIC of the further step: the declared statistic (profile.py) on the objects outside the held layers; like the first
test's, blind below the bin (cfg.blind): the selection and the score are computed on the objects spread evenly inside their bins.  The held layers are
the first system's piles AND every layer beneath them down to the floor (a held level set's parent must be held), so the wide base
layers under the piles are removed with them: per bin, as many objects are dropped at random as held layers cover it (the same rule
and fresh random numbers in the record and in every copy; the count per bin is the same in every state of the class).  MASKED:
the stretches over which layers are removed are no evidence either way: at every tolerance, a line of a trial
unit whose window touches such a stretch counts neither in its objects nor in its expectation (profile.profile(..., mask)), so the
emptied places do not count against a second unit that shares lines with the first.  Of what is left, the units within the reading's
tolerance of an alias (u x L, u / L) of the first system's unit or named unit not searched (the unit, the named unit and the
tolerance are part of the selection, so they are the same in every state of the class).

Only one further system is looked for.  Cost: every copy takes cfg.moves checked moves; with cfg.fast_further (fastsel.py, the same
decisions bit for bit) about 0.55 ms a move at 300 objects and 0.9 ms at 940 (4 and 9 ms from scratch): the declared 200 moves and
1999 copies are about 4 minutes of one core for a record of 300 objects, about 6 for one of 940.  The reading reports
the acceptance rate, the share of copies that moved and the number of distinct copies.

    sequence(x, cfg, B, seed, max_systems, alpha) -> (steps, y, reading)
        steps = [dict(p, unit, units, width, named, held, n_rest, ...)]: width = the step's tolerance; held = the objects of the
        step's system (indices into the sorted values); the first step also carries the selection (piles, acceptance, copies moved)
"""
import numpy as np
from . import precision, profile, pinned, width as _width, inference, fastsel
from .lines import log_lines
from .config import DEFAULT
from .naming import runs as _runs, name_unit


def view(y, lo, cfg):
    """the configuration as the statistic sees it: with cfg.blind, the objects spread evenly inside their bins (the index of every
    object kept)"""
    return profile.even(np.asarray(y, float)[None, :], cfg.tau, lo)[0] if cfg.blind else y


def tolerance(y, unit, cfg=DEFAULT):
    """the tolerance at which the profile of the configuration y at the unit is largest; and the tolerances"""
    from scipy.ndimage import uniform_filter1d
    a, b = profile.limits(cfg); W = np.exp(np.linspace(np.log(a), np.log(b), profile.TOLERANCES)); Y = np.sort(y)[None, :]; qs, st = profile.unit_grid(Y, cfg)
    LV = log_lines(cfg.lineset); D = profile.cell_density(Y, qs, LV, cfg.grid_cell*np.log(2.0)); i = int(np.argmin(np.abs(qs - np.log(unit)))); z = []
    for w in W:
        N = profile.counts(Y, qs, LV, w); E = 2*w*D; S = (N - E)/np.sqrt(E + 1.0); h = int(round(w/st)) if cfg.soft else 0
        z.append((uniform_filter1d(S, 2*h + 1, axis=1, mode='nearest') if h else S)[0, i])
    return float(W[int(np.argmax(z))]), W


def reading(ys, cfg, key=None):
    """(unit, tolerance, named unit) of a configuration: the unit at which the integrated profile is largest, the tolerance at which
    the profile at that unit is largest (as tolerance(), from the one pass), the name.  key = (unit, tolerance, named), rounded as in
    selection: None is returned as soon as the reading is seen to differ from it (the chain's check; the rest is not computed)"""
    Z, qs, P, W = profile.profile(ys[None, :], cfg, parts=True); i = int(np.argmax(Z[0])); u = float(np.exp(qs[i]))
    if key is not None and round(u, 10) != key[0]: return None
    half = float(W[int(np.argmax([F[0, i] for F in P]))])
    if key is not None and round(half, 10) != key[1]: return None
    named = float(name_unit(ys, u, half, cfg)[0])
    if key is not None and round(named, 10) != key[2]: return None
    return u, half, named


def lattice(u, named, cfg):
    """THE LINES OF THE FIRST SYSTEM: the lines of the named unit's lattice that are also lines of the unit
    found's lattice.  The statistic scored the unit found's lattice; the name is the alias the system counts in; a line belongs to
    the system only where the two agree (a fraction of a high multiple found, e.g. 0.6 of the Indus unit, is no line of it)"""
    LV = log_lines(cfg.lineset); A = np.log(u) + LV; B = np.log(named) + LV
    return np.unique(B[np.min(np.abs(B[:, None] - A[None, :]), axis=1) < 1e-9])


def offsets(y, L): d = y[:, None] - L[None, :]; return d[np.arange(len(y)), np.abs(d).argmin(1)]


def system_like(dp, m0, sg, half, tau):
    """the objects with offsets dp more likely under N(m0, sg) than spread evenly over the line's window"""
    Wp = half + tau/2; return bool(np.all(np.abs(dp) <= Wp + tau/2)) and float(np.sum(-.5*((dp - m0)/sg)**2 - np.log(sg*np.sqrt(2*np.pi)) + np.log(2*Wp))) > 0


def expectation(wgt, nb, cfg):
    """the statistic's local expectation per bin from weights at the bins: those within half a cell, per unit length, times the bin"""
    G = cfg.grid_cell*np.log(2.0); c = np.r_[0.0, np.cumsum(wgt)]; r = int(np.floor(G/2/cfg.tau)); i = np.arange(nb); return (c[np.minimum(i + r + 1, nb)] - c[np.maximum(i - r, 0)])/G*cfg.tau


def top_half(cnt, e, p):
    """the run of bins around the tallest bin p of a pile whose counts reach halfway from the local expectation to the top"""
    m = (cnt[p] + e[p])/2; a = p; c = p
    while a > 0 and cnt[a - 1] >= m: a -= 1
    while c < len(cnt) - 1 and cnt[c + 1] >= m: c += 1
    return a, c


def claimed(y, bins, cnt, p, d, L, half, m0, sg, e, tau):
    """THE CLAIMING RULE: a pile (a level set above the local expectation at its tallest bin p) is the first
    system's if its tallest bin's objects lie tightly about a line (system_like) or the centre of its top half (top_half) lies within
    the reading's tolerance of a line: what the reading's lines hit, plateaus judged by their middle"""
    if system_like(d[bins == p], m0, sg, half, tau): return True
    a, c = top_half(cnt, e, p); return bool(np.min(np.abs(float(np.mean(y[(bins >= a) & (bins <= c)])) - L)) <= half)


def _pick(y, bins, cnt, S, w, hgt, L, half, m0, sg, e, tau):
    """the tallest bins of the system's piles and the held node ids, for one state"""
    d = offsets(y, L); peaks = set(); seen = {}
    for h, s, t in _runs(cnt):
        p = s + int(np.argmax(cnt[s:t]))
        if h <= e[p]: continue
        if p not in seen: seen[p] = claimed(y, bins, cnt, p, d, L, half, m0, sg, e, tau)
        if seen[p]: peaks.add(p)
    P = np.array(sorted(peaks), np.int64)
    if not len(P): return P, ()
    ok = (S[:, None] <= P[None, :]) & (P[None, :] <= (S + w)[:, None]) & (cnt[P][None, :] >= hgt[:, None]); ok[0] = False; return P, tuple(np.flatnonzero(ok.any(1)))


def _held_counts(ids, S, w, hgt, cnt, nb):
    kh = np.zeros(nb, np.int64)
    for v in ids: kh[S[v]:S[v] + w[v] + 1] += (cnt[S[v]:S[v] + w[v] + 1] >= hgt[v])
    return kh


def selection(y, S, w, hgt, lo, nb, prec, cfg, key=None):
    """the selection of a state from scratch: (key, parameters), or (None, the reason the step is not run).  With a key given (the
    record's selection), (None, 'differs') is returned as soon as the state's reading differs from it"""
    tau = cfg.tau; bins = pinned.bins_of(y, lo, nb, tau); cnt = np.bincount(bins, minlength=nb); y = view(y, lo, cfg); rd = reading(np.sort(y), cfg, None if key is None else key[1:])
    if rd is None: return None, 'differs'
    u, half, named = rd; L = lattice(u, named, cfg)
    d = offsets(y, L); on = np.abs(d) <= half; m0 = float(np.median(d[on])); sg = max(1.4826*float(np.median(np.abs(d[on] - m0))), prec); e = expectation(cnt.astype(float), nb, cfg)
    P, ids = _pick(y, bins, cnt, S, w, hgt, L, half, m0, sg, e, tau)
    if not len(P): return None, 'no pile'
    return (ids, round(u, 10), round(half, 10), round(named, 10)), dict(ids=ids, u=u, half=half, named=named, kh=_held_counts(ids, S, w, hgt, cnt, nb), peaks=P)


def _chain(pos, S, args, par, key, lo, nb, prec, w, hgt, rng, cfg, stats, sel=None):
    """cfg.moves lazy moves of every row.  A proposal re-places every free level set (probability 1/2) or the free children of one
    node drawn uniformly among those with a free child (a local move); it is taken if the proposed state has the record's selection.
    sel: a fastsel.Selector for the key (cfg.fast_further: built here from the first row if not given; the same decisions as
    selection(), bit for bit)"""
    if sel is None and cfg.fast_further: sel = fastsel.Selector(pos[0], S[0], key, lo, nb, prec, w, hgt, cfg)
    for s in range(cfg.moves):
        pp, Sp = pinned.step(pos, S, *args, int(rng.integers(2**31)), np.where(rng.random(len(pos)) < .5, -1, rng.choice(par, len(pos))))
        for i in range(len(pos)):
            stats['proposed'] += 1
            if np.array_equal(Sp[i], S[i]): pos[i] = pp[i]; continue                    # the level sets did not move: the same point set (objects of a bin changed roles), the same selection
            if sel is not None:
                if not sel.check(pp[i], Sp[i]): continue
                sel.commit()
            elif selection(pp[i], Sp[i], w, hgt, lo, nb, prec, cfg, key)[0] != key: continue
            stats['taken'] += 1; pos[i] = pp[i]; S[i] = Sp[i]; stats['moved'][i] = True
    return pos, S


def thin(Y, lo, nb, k, rng, tau):
    """every row without k[i] objects of bin i, chosen at random (the objects of a bin are exchangeable)"""
    out = []
    for y in Y:
        b = pinned.bins_of(y, lo, nb, tau); o = np.lexsort((rng.random(len(y)), b)); bs = b[o]; first = np.searchsorted(bs, bs, 'left'); out.append(np.sort(y[o][(np.arange(len(y)) - first) >= k[bs]]))
    return np.vstack(out) if len({len(r) for r in out}) == 1 else None


def claimed_stretches(kh, lo, tau):
    """the stretches of log mass over which held layers are removed: runs of bins with kh > 0"""
    M = []; k = 0; nb = len(kh)
    while k < nb:
        if kh[k] > 0:
            j = k
            while j + 1 < nb and kh[j + 1] > 0: j += 1
            M.append((lo + k*tau, lo + (j + 1)*tau)); k = j + 1
        else: k += 1
    return M


def score_free(Y, found, half, cfg, M=()):
    """(p, unit) of the rows Y (row 0 the record), the units within half of an alias of the units found not searched; MASKED:
    the claimed stretches M are no evidence either way (profile.profile(..., mask=M))"""
    LV = log_lines(cfg.lineset); AL = np.r_[LV, -LV, 0.0]; Z, qs = profile.profile(Y, cfg, mask=list(M)); L = profile.log_bf(Z); ok = np.all([np.abs(qs[:, None] - np.log(u) - AL[None, :]).min(1) > half for u in found], axis=0)
    if not ok.any(): return 1.0, float('nan')
    M = L[:, ok]; mx = M.max(1, keepdims=True); s = mx[:, 0] + np.log(np.mean(np.exp(M - mx), axis=1)); return float(np.mean(s >= s[0] - 1e-12)), float(np.exp(qs[ok][int(np.argmax(Z[0][ok]))]))


def further(y, prec, cfg, B, rng, run=True):
    """the further-system step on the configuration y (sorted): dict(selection=None or the reason it is not run; unit, named, tol,
    piles, peaks, accept, moved, distinct, p, unit2, left) """
    lo = float(y[0]); nb = int(np.floor((y[-1] - lo)/cfg.tau)) + 1; bins = pinned.bins_of(y, lo, nb, cfg.tau); cnt = np.bincount(bins, minlength=nb); T0 = pinned.tree(cnt); w = T0['b'] - T0['a']; hgt = T0['h']
    key, th = selection(y, T0['a'], w, hgt, lo, nb, prec, cfg)
    if key is None: return dict(selection=th)
    out = dict(selection=None, unit=th['u'], named=th['named'], tol=th['half'], piles=int(len(th['peaks'])), peaks=th['peaks'])
    if not run: return out                                              # (the selection only: the first system's unit, tolerance and piles)
    args, T = pinned.start(y, cfg, list(th['ids'])); par = pinned.parents(T)
    sel = fastsel.Selector(y, T['a'], key, lo, nb, prec, w, hgt, cfg) if cfg.fast_further else None
    if not len(par): out.update(accept=0.0, moved=0.0, distinct=1, p=1.0, unit2=float('nan'), left=0); return out
    if cfg.sampling == 'parallel':                                       # a hub cfg.moves lazy moves from the record, every copy cfg.moves from the hub
        st = dict(proposed=0, taken=0, moved=np.zeros(1, bool)); hp, hS = _chain(y[None, :].copy(), T['a'][None, :].copy(), args, par, key, lo, nb, prec, w, hgt, rng, cfg, st, sel)
        st = dict(proposed=0, taken=0, moved=np.zeros(B, bool)); C, CS = _chain(np.repeat(hp, B, 0), np.repeat(hS, B, 0), args, par, key, lo, nb, prec, w, hgt, rng, cfg, st, sel)
        out.update(accept=st['taken']/max(st['proposed'], 1), moved=float(st['moved'].mean()), distinct=len({tuple(v) for v in CS}))
    else:                                                                # SERIAL (declared): one chain through the record, the record at a
        r = int(rng.integers(0, B + 1)); states = []; st = dict(proposed=0, taken=0, moved=np.zeros(1, bool))   # random position r, blocks of cfg.moves lazy moves
        for k in (r, B - r):
            p_, S_ = y[None, :].copy(), T['a'][None, :].copy()
            for _ in range(k): p_, S_ = _chain(p_, S_, args, par, key, lo, nb, prec, w, hgt, rng, cfg, st, sel); states.append(p_[0].copy())
        C = np.vstack(states); out.update(accept=st['taken']/max(st['proposed'], 1), moved=1.0, distinct=len({tuple(np.round(v, 9)) for v in C}))
    Yf = thin(np.vstack([y[None, :], C]), lo, nb, th['kh'], rng, cfg.tau)
    if Yf is None or Yf.shape[1] < 10: out.update(p=1.0, unit2=float('nan'), left=0 if Yf is None else int(Yf.shape[1])); return out
    if cfg.blind: Yf = profile.even(Yf, cfg.tau, lo)
    p, u2 = score_free(Yf, [th['named'], th['u']], th['half'], cfg, claimed_stretches(th['kh'], lo, cfg.tau)); out.update(p=p, unit2=u2, left=int(Yf.shape[1]), free=Yf[0]); return out


def _sequence_reading(x, cfg, B, seed, reading_index, max_systems, alpha, B_further):
    y, C, info = inference.draw(x, cfg, B, seed, reading_index); p, Z, U, k = inference.score(np.vstack([y[None, :], C]), cfg); o = np.argsort(y, kind='stable'); ys = y[o]
    steps = [dict(p=float(p), unit=float(U[k]), units=[float(U[k])], width=float('nan'), named=None, held=np.array([], int), n_rest=len(y))]
    if p > alpha or max_systems < 1: return steps, y
    yv = view(ys, float(ys[0]), cfg)                                    # the configuration as the statistic sees it (tolerances, names, the further system's objects)
    prec = max(float(_width.written(x)), cfg.tau/precision.FINE); f = further(ys, prec, cfg, B_further or B, np.random.default_rng([int(seed), 7]), run=max_systems >= 2); s = steps[0]; s['further'] = {k: v for k, v in f.items() if k not in ('peaks', 'free')}
    if f['selection'] is not None:                                      # the first system has no piles to pin: its unit named, no further step
        s['width'] = float(tolerance(np.sort(yv), s['unit'], cfg)[0]); s['named'] = float(name_unit(np.sort(yv), s['unit'], s['width'], cfg)[0]); return steps, y
    lo = float(ys[0]); nb = int(np.floor((ys[-1] - lo)/cfg.tau)) + 1; s['width'] = f['tol']; s['named'] = f['named']; s['held'] = o[np.isin(pinned.bins_of(ys, lo, nb, cfg.tau), f['peaks'])]
    if max_systems < 2: return steps, y
    t = dict(p=float(f['p']), unit=float(f['unit2']), units=[float(f['unit2'])], width=float('nan'), named=None, held=np.array([], int), n_rest=int(f['left'])); steps.append(t)
    if f['p'] <= alpha:                                                 # the second system: its tolerance and name on the free objects, its objects those within the tolerance of its lines
        fr = f['free']; t['width'] = float(tolerance(fr, t['unit'], cfg)[0]); t['named'] = float(name_unit(fr, t['unit'], t['width'], cfg)[0]); pinned_objects = np.isin(pinned.bins_of(ys, lo, nb, cfg.tau), f['peaks'])
        t['held'] = o[~pinned_objects & (np.abs(offsets(yv, np.log(t['unit']) + log_lines(cfg.lineset))) <= t['width'])]
    return steps, y


def sequence(x, cfg=DEFAULT, B=999, seed=0, max_systems=2, alpha=.05, naming=True, cut=None, B_further=None):
    """the systems of a record at one seed: the first by the declared test (B copies), then one further system with the first pinned
    (B_further copies, default B; every copy costs cfg.moves checked moves).  With several precision readings (a latent-draw variant)
    the one with the largest first p.  Returns (steps, y, reading)"""
    x = np.sort(np.asarray(x, float))
    if cfg.width_rule == 'mismatch':
        from dataclasses import replace
        cfg = replace(cfg, bin_width=float(np.log1p(_width.choose(x, cfg, seed)[0])), width_rule='fixed')
    best = None
    for r in range(len(precision.readings(x, cfg)[0])):
        steps, y = _sequence_reading(x, cfg, B, seed, r, max_systems, alpha, B_further)
        if best is None or steps[0]['p'] > best[0][0]['p']: best = (steps, y, r)
    return best
