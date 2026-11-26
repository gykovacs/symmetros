"""further systems: the declared form (the first system pinned, the test conditioned on its selection); the high-level interface;
the mixtures of two records; pattern jitter (the baseline null); a system planted on a copied background"""
import numpy as np
import symmetros
from symmetros import systems, simulate, data, pattern_jitter, Config


def test_attribution_planted():
    """on a record with one planted system, the objects of the pinned piles lie within 3 % of the planted lattice"""
    x, tr = simulate.record('P:flat:0.2:0.01@300', 7); a = symmetros.analyse(x, B=99, seed=11, max_systems=1)
    assert a.systems and len(a.systems[0].objects) > 20
    from symmetros.lines import log_lines
    lat = np.log(tr['unit']) + log_lines('core'); d = np.abs(np.log(a.systems[0].masses)[:, None] - lat[None, :]).min(1)
    assert np.mean(d < .03) > .85


def test_analysis_interface():
    a = symmetros.analyse('erechtheion', B=49, max_systems=1)
    t = a.table(); assert list(t.columns) == ['mass', 'latent', 'system', 'group'] and len(t) == len(a.values)
    assert str(a).startswith('erechtheion')
    assert any(abs(np.log(v/a.systems[0].named)) < 1e-9 for v in a.systems[0].aliases)


def test_first_step_is_the_test_and_selection_is_reproduced():
    """the declared form: the first step is the test at the same seed; the pinned piles sit at the first system's lines; every copy
    of the further step has the record's selection (the test conditions on it)"""
    from dataclasses import replace
    from symmetros import pinned, width, precision, Config
    cfg = replace(Config(), moves=6); x = symmetros.data.load('erechtheion'); sd = symmetros.seed_of('erechtheion', 0)
    st, y, rd = systems.sequence(x, cfg, B=29, seed=sd); r = symmetros.test(x, cfg, B=29, seed=sd); assert abs(st[0]['p'] - r.p) < 1e-12 and abs(st[0]['unit'] - r.unit) < 1e-9
    assert len(st) == 2 and 0 < st[1]['p'] <= 1 and st[0]['further']['piles'] >= 1 and len(st[0]['held']) >= 1
    ys = np.sort(y); lo = float(ys[0]); nb = int(np.floor((ys[-1] - lo)/cfg.tau)) + 1; prec = max(float(width.written(x)), cfg.tau/precision.FINE)
    cnt = np.bincount(pinned.bins_of(ys, lo, nb, cfg.tau), minlength=nb); T0 = pinned.tree(cnt); w = T0['b'] - T0['a']; key, th = systems.selection(ys, T0['a'], w, T0['h'], lo, nb, prec, cfg)
    args, T = pinned.start(ys, cfg, list(th['ids'])); rng = np.random.default_rng(5); stats = dict(proposed=0, taken=0, moved=np.zeros(8, bool))
    C, CS = systems._chain(np.repeat(ys[None], 8, 0), np.repeat(T['a'][None], 8, 0), args, pinned.parents(T), key, lo, nb, prec, w, T0['h'], rng, cfg, stats)
    assert all(systems.selection(C[i], CS[i], w, T0['h'], lo, nb, prec, cfg)[0] == key for i in range(8))
    held = np.flatnonzero(T['held']); assert np.all(CS[:, held] == T['a'][held][None, :])               # held level sets never move


def test_lazy_chain_symmetric_tree_consistent_ties():
    """the lazy chain on a small class: transitions a -> b as often as b -> a; every accepted state's tree, rebuilt from its counts,
    is the carried one and gives the same selection, held layers and parents; ties count against the record"""
    from dataclasses import replace
    from symmetros import pinned, Config
    cfg = replace(Config(), grid_cell=0.2, moves=1); tau = cfg.tau; rng = np.random.default_rng(2); u = 8.0
    vals = np.concatenate([u*m*np.exp(rng.normal(0, .002, k)) for m, k in ((.5, 4), (1, 6), (2, 5), (3, 4), (5, 3))] + [np.exp(rng.uniform(np.log(3), np.log(60), 14))]); y = np.sort(np.log(vals)); y = y[0] + (np.floor((y - y[0])/(tau/200)) + .5)*(tau/200); y[0] -= tau/400
    lo = float(y[0]); nb = int(np.floor((y[-1] - lo)/tau)) + 1; cnt = np.bincount(pinned.bins_of(y, lo, nb, tau), minlength=nb); T0 = pinned.tree(cnt); w = T0['b'] - T0['a']; hgt = T0['h']; prec = tau/200
    key, th = systems.selection(y, T0['a'], w, hgt, lo, nb, prec, cfg); assert key is not None
    args, T = pinned.start(y, cfg, list(th['ids'])); par = pinned.parents(T); assert len(par)
    def moves(y0, S0, n, seed):
        st = dict(proposed=0, taken=0, moved=np.zeros(n, bool)); return systems._chain(np.repeat(y0[None], n, 0), np.repeat(S0[None], n, 0), args, par, key, lo, nb, prec, w, hgt, np.random.default_rng(seed), cfg, st)
    n = 3000; C, CS = moves(y, T['a'], n, 1); keys, inv, c = np.unique(CS, axis=0, return_inverse=True, return_counts=True); a0 = tuple(T['a'])
    for i in range(0, n, 150):                                          # the carried tree is the tree of the state
        cc = np.bincount(pinned.bins_of(C[i], lo, nb, tau), minlength=nb); Ti = pinned.tree(cc, list(th['ids'])); assert np.array_equal(Ti['a'], CS[i]) and np.array_equal(Ti['b'] - Ti['a'], w) and np.array_equal(Ti['h'], hgt)
        ki, thi = systems.selection(C[i], CS[i], w, hgt, lo, nb, prec, cfg); assert ki == key and np.array_equal(thi['kh'], th['kh']) and np.array_equal(thi['peaks'], th['peaks']) and np.array_equal(pinned.parents(Ti), par)
    other = [j for j in np.argsort(-c) if tuple(keys[j]) != a0][:3]; assert other
    for j in other:
        i = int(np.flatnonzero(inv.ravel() == j)[0]); Cb, CSb = moves(C[i], CS[i], n, 7 + j); nba = int(np.sum(np.all(CSb == np.array(a0)[None, :], axis=1))); assert abs(int(c[j]) - nba) < 5*np.sqrt(c[j] + nba) + 1
    Y = np.repeat(y[None], 6, 0); p, u2 = systems.score_free(Y, [u], .01, cfg); assert p == 1.0                           # all rows equal: the record ranks last


def test_mixture_is_fixed_and_drawn_from_its_parents():
    x = data.mixture('harappa', 'nippur', 40000); assert len(x) == 300 and np.array_equal(x, data.mixture('harappa', 'nippur', 40000))
    assert not np.array_equal(x, data.mixture('harappa', 'nippur', 40001)); pool = np.concatenate([data.load('harappa'), data.load('nippur')])
    assert np.all(np.isin(x, pool)) and np.all(np.diff(x) >= 0)


def test_pattern_jitter_keeps_runs_and_handles_gaps_at_the_linkage():
    """copies keep every run's inner gaps, the first and the last run and the number of runs; a gap equal to the linkage to rounding
    error (values on a grid) neither splits a run in the record nor puts the record outside its own support"""
    R, d = np.log(1.02), .5*np.log(2.0); rng = np.random.default_rng(0)
    y = np.sort(np.r_[0.0, 0.004, R + 0.004 + 1e-16, 0.3, 0.31, 0.9, 0.905, 0.91, 1.6, 1.61, 2.5])     # the third value: a gap of R to rounding error
    C = pattern_jitter.sampler(y, R, d, 200, rng); br = lambda v: np.flatnonzero(np.diff(v) > R + pattern_jitter.EPS)
    assert np.array_equal(br(y), [2, 4, 7, 9]) and all(np.array_equal(br(c), br(y)) for c in C)
    inner = np.delete(np.diff(y), br(y)); assert all(np.allclose(np.delete(np.diff(c), br(y)), inner) for c in C)
    assert np.allclose(C[:, :3], y[:3]) and np.allclose(C[:, -1], y[-1]) and len({round(float(c[3]), 6) for c in C}) > 5
    x = simulate.record('a:L6@300', 40001)[0]; assert symmetros.test(x, symmetros.VARIANTS['pattern jitter'], B=19, seed=1).p > 0


def test_fast_further_is_the_from_scratch_check():
    """cfg.fast_further (fastsel.Selector): on the proposals of a chain the fast selection is the from-scratch one, key for key (and
    with every margin forced, through the fallbacks); the further step's outputs at a fixed seed are the same either way"""
    from dataclasses import replace
    from symmetros import pinned, width, precision, fastsel
    cfg = replace(Config(), fast_further=False); x = data.load('two_hn'); y = np.sort(symmetros.inference.draw(x, cfg, 9, 3, 0)[0])
    lo = float(y[0]); nb = int(np.floor((y[-1] - lo)/cfg.tau)) + 1; prec = max(float(width.written(x)), cfg.tau/precision.FINE)
    cnt = np.bincount(pinned.bins_of(y, lo, nb, cfg.tau), minlength=nb); T0 = pinned.tree(cnt); w = T0['b'] - T0['a']; hgt = T0['h']
    key, th = systems.selection(y, T0['a'], w, hgt, lo, nb, prec, cfg); args, T = pinned.start(y, cfg, list(th['ids'])); par = pinned.parents(T)
    rng = np.random.default_rng(1); m0 = fastsel.MARGIN
    for margin in (m0, 1e6):
        fastsel.MARGIN = margin; sel = fastsel.Selector(y, T['a'], key, lo, nb, prec, w, hgt, cfg); assert sel.on; pos, S = y[None].copy(), T['a'][None].copy()
        try:
            for _ in range(40):
                pp, Sp = pinned.step(pos, S, *args, int(rng.integers(2**31)), np.where(rng.random(1) < .5, -1, rng.choice(par, 1)))
                full = systems.selection(pp[0], Sp[0], w, hgt, lo, nb, prec, cfg)[0]; fk = sel.selection_key(pp[0], Sp[0])
                assert fk == full and sel.check(pp[0], Sp[0]) == (full == key)
                if full == key: sel.commit(); pos, S = pp, Sp
        finally: fastsel.MARGIN = m0
    a = systems.sequence(x, replace(Config(), moves=5, fast_further=False), B=19, seed=4, B_further=4); b = systems.sequence(x, replace(Config(), moves=5), B=19, seed=4, B_further=4)
    assert np.array_equal(a[1], b[1]) and [(s['p'], s['unit'], s['named']) for s in a[0]] == [(s['p'], s['unit'], s['named']) for s in b[0]]
