"""the pinned null: the move is symmetric with held level sets and cells (transition counts between pairs of states), whole and local"""
import numpy as np
from dataclasses import replace
from symmetros import pinned, Config


def _counts(cfg, y, hold, only, n, seed):
    """from state a: where n moves go; keyed by the node starts"""
    args, T = pinned.start(y, cfg, hold); par = pinned.parents(T); rng = np.random.default_rng(seed)
    o = np.full(n, -1) if not only else rng.choice(par, n); pp, S = pinned.step(np.repeat(y[None], n, 0), np.repeat(T['a'][None], n, 0), *args, seed, o); return args, T, pp, S


def test_pinned_move_symmetric_and_holds():
    cfg = replace(Config(), grid_cell=0.2); tau = cfg.tau; rng = np.random.default_rng(1)
    cnt = np.array([2, 0, 0, 1, 3, 1, 0, 0, 0, 2, 0, 0, 0, 1, 1, 0, 0, 0, 0, 2]); y = np.concatenate([np.full(c, i*tau) + rng.uniform(.2, .8, c)*tau for i, c in enumerate(cnt)]); y[0] = 0.0; y = np.sort(y)
    T0 = pinned.tree(np.bincount(pinned.bins_of(y, 0.0, len(cnt), tau), minlength=len(cnt))); hold = [v for v in range(1, len(T0['a'])) if T0['a'][v] <= 4 <= T0['b'][v]]      # the chain through bin 4
    for only in (False, True):
        args, T, pp, S = _counts(cfg, y, hold, only, 40000, 3); held = np.flatnonzero(T['held']); assert np.all(S[:, held] == T['a'][held][None, :])
        keys, inv, c = np.unique(S, axis=0, return_inverse=True, return_counts=True); assert len(keys) > 3
        a0 = tuple(T['a']); j = int(np.argmax(c*(np.array([tuple(k) != a0 for k in keys])))); nab = c[j]                # the most visited other state b
        yb = pp[np.flatnonzero(inv.ravel() == j)[0]]; args_b, Tb = pinned.start(np.sort(yb), cfg, hold); assert np.array_equal(Tb['a'], keys[j])
        o = np.full(40000, -1) if not only else np.random.default_rng(3).choice(pinned.parents(Tb), 40000)
        pb, Sb = pinned.step(np.repeat(np.sort(yb)[None], 40000, 0), np.repeat(Tb['a'][None], 40000, 0), *args_b, 4, o); nba = int(np.sum(np.all(Sb == np.array(a0)[None, :], axis=1)))
        assert abs(nab - nba) < 5*np.sqrt(nab + nba) + 1                                                                    # a -> b as often as b -> a


def _shape(y, cfg, hold):
    a, T = pinned.start(np.sort(y), cfg, hold); return T['b'] - T['a'], T['h'], T['held'], len(T['a'])


def test_declared_moves_keep_tree_held_set_and_spines():
    """the declared form (fixed cells, the root and spines held, end keep-off): every reached state has the record's tree
    (widths, heights), the same held set (no new spine), held nodes in place; toys with spines at both ends and real records with a
    held chain (the further step's use), whole and local moves"""
    from symmetros import data
    cfg = Config(); tau = cfg.tau; rng = np.random.default_rng(7); cases = []
    for cnt in ([3, 1, 0, 0, 2, 1, 0, 0, 0, 1, 0, 0, 0, 0, 2, 0, 0, 1, 4], [1, 0, 0, 2, 3, 2, 0, 0, 1, 0, 0, 0, 0, 1, 2, 1, 0, 0, 0, 1]):
        cnt = np.array(cnt); y = np.concatenate([np.full(c, i*tau) + rng.uniform(.2, .8, c)*tau for i, c in enumerate(cnt)]); y[0] = 0.0; cases.append(np.sort(y))
    for nm in ('europe', 'two_hn'): cases.append(np.sort(np.log(data.load(nm))))
    for y in cases:
        lo = y[0]; nb = int(np.floor((y[-1] - lo)/tau)) + 1; T0 = pinned.tree(np.bincount(pinned.bins_of(y, lo, nb, tau), minlength=nb))
        top = int(np.argmax(T0['h'])); hold = []; v = top
        par = {int(c): u for u in range(len(T0['a'])) for c in T0['kids'][T0['kptr'][u]:T0['kptr'][u + 1]]}
        while v != 0: hold.append(v); v = par[v]
        w0, h0, held0, m0 = _shape(y, cfg, hold)
        for only in (False, True):
            args, T, pp, S = _counts(cfg, y, hold, only, 300, 11)
            assert np.all(S[:, T['held'] == 1] == T['a'][T['held'] == 1][None, :])
            for r in range(0, 300, 7):
                w, h, held, m = _shape(pp[r], cfg, hold); assert m == m0 and np.array_equal(w, w0) and np.array_equal(h, h0) and np.array_equal(held, held0)

