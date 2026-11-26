"""the null (the level-set gas): invariants of every copy on real and dense records (the count multiset, the level-set shapes, the
extremes), and a symmetric kernel on labelled configurations"""
import numpy as np
from symmetros import Config, null, precision, data


def test_invariants():
    cfg = Config(); rng = np.random.default_rng(5)
    recs = [data.load(n) for n in ('europe', 'erechtheion', 'meso_mba')] + [np.sort(np.round(np.exp(np.log(5) + rng.uniform(0, 2.5, 3000)), 1))]
    for x in recs:
        rs, amb = precision.readings(x, cfg); pr, D = rs[0]; y = precision.latent(x, D, pr, rng, True); C, info = null.copies(y, cfg, 50, rng)
        lo = y.min(); nb = info['nbins']; b = lambda v: np.bincount(np.minimum(((v - lo)/cfg.tau).astype(int), nb - 1), minlength=nb); c0 = b(y)
        def shape(c):
            out = []; j = 1
            while j <= c.max():
                runs = []; i = 0
                while i < len(c):
                    if c[i] >= j:
                        k = i
                        while k + 1 < len(c) and c[k + 1] >= j: k += 1
                        runs.append(k - i + 1); i = k + 1
                    else: i += 1
                out.append(tuple(runs)); j += 1
            return tuple(out)
        for c in C:
            assert sorted(b(c).tolist()) == sorted(c0.tolist()); assert shape(b(c)) == shape(c0)
            assert abs(c.min() - y.min()) < 1e-9 and abs(c.max() - y.max()) < 1e-9


def test_levels_symmetric_labelled():
    """the level transport's kernel is symmetric on LABELLED configurations (objects with distinct within-bin offsets): K(x -> x') ~ K(x' -> x)
    by sampling on toy profiles (a grid cell of about 4 bins), and the tree rebuilt from every copy is the record's"""
    cfg = Config(bin_width=1.0, grid_cell=4.3/np.log(2.0)); rng = np.random.default_rng(7); NB = 14
    key = lambda v: tuple(np.round(np.sort(v), 6))
    def kern(y, N, seed):
        C, T = null.sample_from(y, 0.0, NB, N, seed, cfg); d = {}
        for c in C: d[key(c)] = d.get(key(c), 0) + 1
        return {k: v/N for k, v in d.items()}, C
    for trial in range(4):
        cnt = np.zeros(NB, int); cnt[0] = 1; cnt[-1] = 1
        for b in rng.choice(np.arange(2, NB - 2), 3, replace=False): cnt[b] = rng.integers(1, 4)
        y = np.concatenate([b + np.sort(rng.uniform(.05, .95, c)) for b, c in enumerate(cnt)]); y[0] = 0.0; y[-1] = NB - 1 + .5
        T0 = null.tree(cnt); K0, C = kern(y, 40000, 3)
        for c in C[:200]:
            T1 = null.tree(np.bincount(np.floor(c).astype(int), minlength=NB))
            assert len(T1['a']) == len(T0['a']) and np.all(T1['b'] - T1['a'] == T0['b'] - T0['a'])
        for k, p in sorted(K0.items(), key=lambda kv: -kv[1])[:5]:
            q = kern(np.array(k), 40000, 9)[0].get(key(y), 0.0)
            assert abs(p - q) <= 4*np.sqrt(max(p, q)/40000) + .004


def test_pattern_jitter_variant():
    """pattern jitter as a null of the same test: every copy keeps the record's runs at the linkage, its first and last value"""
    import symmetros
    from dataclasses import replace
    from symmetros import pattern_jitter, data, Config
    y = np.sort(np.log(data.load('nippur'))); R = Config().tau; C = pattern_jitter.sampler(y, R, .5*np.log(2), 20, np.random.default_rng(1)); br = np.flatnonzero(np.diff(y) > R)
    assert all(np.array_equal(np.flatnonzero(np.diff(np.sort(c)) > R), br) and abs(np.sort(c)[0] - y[0]) < 1e-12 for c in C)
    r = symmetros.test(data.load('nippur'), replace(Config(), null='pattern_jitter'), B=49, seed=3); assert 0 < r.p <= 1
