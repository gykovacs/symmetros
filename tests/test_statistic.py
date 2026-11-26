"""the declared statistic and test: symmetric in the copies; pinned p and unit on two records at their declared seeds"""
import numpy as np
import symmetros
from symmetros import Config, data, inference, profile, width, systems


PINNED = (('erechtheion', 0.01, 32.47153499475127), ('meso_eba_diyala', 0.04, 8.389734148312952))      # the declared null (fixed cells), serial copies, 10 moves each


def test_declared_statistic_symmetric():
    """permuting the copies leaves the p and the multiset of scores unchanged"""
    y, C, info = inference.draw(data.load('nippur'), Config(), 60, 3); Y = np.vstack([y, C])
    p0, Z, u0 = profile.score(Y, Config()); perm = np.r_[0, 1 + np.random.default_rng(1).permutation(60)]; p2, Z2, u2 = profile.score(Y[perm], Config())
    assert abs(p0 - p2) < 1e-12 and np.allclose(np.sort(Z), np.sort(Z2)) and u0 == u2


def test_declared_test_pinned():
    """the declared form on two real records at their declared seeds, 99 copies (the declared null, serial copies, 10 moves each)"""
    for nm, p, u in PINNED:
        r = symmetros.test(data.load(nm), Config(), B=99, seed=symmetros.seed_of(nm, 0))
        assert abs(r.p - p) < 1e-12 and abs(r.unit - u) < 1e-9, (nm, r.p, r.unit)


def test_one_pass_reading_is_the_two_pass_reading():
    """systems.reading (one pass of the profile) gives the unit of the largest profile and the tolerance of systems.tolerance at that
    unit; with the record's own reading as the key nothing changes, with another key the check stops (None)"""
    cfg = Config(); y = systems.view(inference.draw(data.load('nippur'), cfg, 1, 3)[0], None, cfg); ys = np.sort(y)
    u, half, named = systems.reading(ys, cfg); Z, qs = profile.profile(ys[None, :], cfg)
    assert u == float(np.exp(qs[int(np.argmax(Z[0]))])) and half == float(systems.tolerance(ys, u, cfg)[0])
    key = (round(u, 10), round(half, 10), round(named, 10)); assert systems.reading(ys, cfg, key) == (u, half, named)
    assert systems.reading(ys, cfg, (round(u*1.01, 10), key[1], key[2])) is None and systems.reading(ys, cfg, (key[0], key[1], round(named*2, 10))) is None


def test_p_is_a_rank():
    from dataclasses import replace
    r = symmetros.test(data.load('europe'), replace(Config(), **FAST), B=49, seed=5)
    assert 0 < r.p <= 1 and abs(r.p*50 - round(r.p*50)) < 1e-9


def test_scale_equivariance():
    """a change of the measure (every value times a constant) leaves the p-value and the unit (in the new measure) unchanged, for values
    written to full precision (the unit grid is anchored at the record's smallest value; rounded values
    are read through their written precision, which a change of measure does change)"""
    rng = np.random.default_rng(3); u = 9.1
    x = np.r_[np.exp(rng.uniform(np.log(2), np.log(200), 150)), u*np.repeat([1, 2, 5, 10], 15)*np.exp(rng.normal(0, .01, 60))]
    from dataclasses import replace
    for c in (1.0, 0.0353, 28.35):
        r = symmetros.test(x*c, replace(Config(), **FAST), B=99, seed=17)
        if c == 1.0: p0, u0 = r.p, r.unit
        assert abs(r.p - p0) < 1e-12 and abs(r.unit/c - u0) < 1e-6*u0, (c, r.p, p0, r.unit/c, u0)


FAST = dict(width_draws=1, width_copies=49)


def test_profile_order_and_copies():
    """the profile statistic does not depend on the order of the objects within a configuration nor on the order of the copies"""
    y, C, info = inference.draw(data.load('nippur'), Config(), 40, 3); Y = np.vstack([y, C]); cfg = Config(); rng = np.random.default_rng(2)
    p0, s0, u0 = profile.score(Y, cfg); Yp = np.array([r[rng.permutation(len(r))] for r in Y]); p1, s1, u1 = profile.score(Yp, cfg)
    assert abs(p0 - p1) < 1e-12 and np.allclose(s0, s1) and abs(u0 - u1) < 1e-12
    perm = np.r_[0, 1 + rng.permutation(40)]; p2, s2, _ = profile.score(Y[perm], cfg); assert abs(p0 - p2) < 1e-12 and np.allclose(np.sort(s0), np.sort(s2))


def test_width_choice_is_reproducible_and_on_the_grid():
    from dataclasses import replace
    cfg = replace(Config(), **FAST); x = data.load('kaupang'); d1, T1 = width.choose(x, cfg, 11); d2, T2 = width.choose(x, cfg, 11)
    assert d1 == d2 and T1 == T2 and any(abs(d1 - cfg.width_top/2**(k/2)) < 1e-12 for k in range(20)) and all(t[1] >= 0 and 0 < t[2] <= 1 for t in T1)


def test_declared_form_runs_and_reports_its_bin():
    from dataclasses import replace
    x = data.load('erechtheion'); r = symmetros.test(x, Config(), B=49, seed=symmetros.seed_of('erechtheion', 0))
    assert 0 < r.p <= 1 and abs(r.bin - 0.02) < 1e-12 and r.mismatch is None and len(r.units) == 1 and r.unit > 0
    r = symmetros.test(x, replace(Config(), width_rule='mismatch', **FAST), B=49, seed=symmetros.seed_of('erechtheion', 0))
    assert 0 < r.p <= 1 and r.bin > 0 and r.mismatch and r.unit > 0


def test_unit_estimate_and_interval():
    """symmetros.unit: a planted unit is recovered (a record of 300 objects with a system of 40 %, 2 % scatter, rescaled to 8.3), the
    interval is the widened resampling interval about the estimate and reproducible; an alias is brought to its reference"""
    from symmetros import unit, simulate
    x, tr = simulate.record('D:flat:0.4:0.02@300', 40003); x = x*(8.3/tr['unit']); e = unit.estimate(x, 8.35)
    assert abs(np.log(e/8.3)) < .01 and abs(np.log(unit.estimate(x, 8.25)/e)) < .01
    a = unit.interval(x, 8.35, resamples=300, seed=5); b = unit.interval(x, 8.35, resamples=300, seed=5); p = unit.interval(x, 8.35, resamples=300, seed=5, widen=1.0)
    assert a == b and a[1] <= a[0] <= a[2] and a[1] <= p[1] and a[2] >= p[2] and abs(np.log(a[2]/a[1]) - unit.WIDEN*np.log(p[2]/p[1])) < 1e-9
    assert abs(unit.alias(16.6, 8.3) - 8.3) < 1e-9 and abs(unit.alias(2.7667, 8.3) - 8.3) < 1e-3
    d, z, pv = unit.difference(x, 8.3, x*1.05, 8.3*1.05, resamples=300); assert abs(d - 100*np.log(1.05)) < .5 and pv < .01
