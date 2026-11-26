"""the declared null against its EXACT kernel, by enumeration.

The DECLARED kernel (docs/null.md, config.Config() defaults: cell_fixed=True, cell_start=False, rigid_above=-6), re-implemented here
from the written rules alone (fin_*, not from null.tree/rigidify): held = the root and the spines whose parent is held, every other
level set free and re-placed at every move (also inside a moving parent, in the parent's frame); order kept, >= 1 empty bin between
neighbours, inside the parent, a held parent touching an end keeping its free children off the end bins, the CENTRE in its cell of a
fixed grid anchored at the parent's start; heights a uniform permutation per bin.  Checked: the defaults; the package's held set, rooms
and cell count against the rules; the structure (tree, held set, cells in the parent's frame, rooms) invariant on the whole closure, no
merge, ends kept; the exact kernel symmetric and the uniform law stationary; the sampler against the kernel (chi-square on labelled
outcomes; placements on random profiles); tiny records unchanged; the serial copies' rank uniform; the structure invariant along serial
chains on real and dense records."""
import itertools, numpy as np
from fractions import Fraction
from collections import defaultdict
from scipy.stats import chisquare
from dataclasses import replace
from symmetros import null, Config


# the declared null (docs/null.md), re-implemented from the written rules alone (not from null.tree or
# rigidify): every level set moves except the root and the spines whose parent is held; a moving level set is re-placed inside its
# parent's stretch at every move (also inside a moving parent), sibling order kept, >= 1 empty bin between neighbours, its CENTRE in its
# cell of a FIXED grid of G bins anchored at the parent's start (positions relative to the parent: the parent's frame); a held parent
# touching an end keeps its free children off the end bins; heights a uniform permutation per bin.

def fin_tree(cnt):
    """the tree of level sets from the rules: nodes (a, b, height, parent) breadth first, children in order; status 'held' (the root, a
    spine whose parent is held) or 'free'"""
    nb = len(cnt); nodes = [(0, nb - 1, 0, -1)]; kids = [[]]; status = ['held']; head = 0
    while head < len(nodes):
        a, b, h, _ = nodes[head]; v = head; head += 1; i = a
        while i <= b:
            if cnt[i] >= h + 1:
                k = i
                while k + 1 <= b and cnt[k + 1] >= h + 1: k += 1
                spine = i == 0 or k == nb - 1
                nodes.append((i, k, h + 1, v)); kids.append([]); kids[v].append(len(nodes) - 1)
                status.append('held' if (status[v] == 'held' and spine) else 'free'); i = k + 1
            else: i += 1
    return nodes, kids, status


def fin_cell(r, w, G):
    """the cell of a run of w bins starting r bins after its parent's start: its centre's cell of the grid anchored at the parent's start"""
    return int(np.floor((r + (w - 1)/2)/G))


def fin_placements(cnt, G):
    """per node with free children: (the node, its free children, the list of their joint RELATIVE starts) - order kept, >= 1 empty bin
    between neighbours (held siblings included), inside the parent, a held parent touching an end keeping them off the end bins, every
    centre in its current cell"""
    nodes, kids, status = fin_tree(cnt); nb = len(cnt); out = []
    for v, ks in enumerate(kids):
        free = [c for c in ks if status[c] == 'free']
        if not free: continue
        av, bv = nodes[v][0], nodes[v][1]; lo, hi = 0, bv - av                      # the room, relative to the parent's start
        if status[v] == 'held' and av == 0: lo = max(lo, 1 - av)
        if status[v] == 'held' and bv == nb - 1: hi = min(hi, nb - 2 - av)
        opts = []
        def rec(i, nxt, cur):
            if i == len(ks): opts.append(tuple(cur)); return
            c = ks[i]; a, b = nodes[c][0] - av, nodes[c][1] - av; w = b - a + 1
            if status[c] == 'held':                                               # a held sibling (a spine) stays where it is
                if a >= nxt: rec(i + 1, b + 2, cur)
                return
            k = fin_cell(a, w, G)
            for r in range(max(nxt, lo), hi - w + 2):
                if fin_cell(r, w, G) == k: rec(i + 1, r + w + 1, cur + [r])
        rec(0, 0, []); out.append((v, free, opts))
    return nodes, kids, status, out


def fin_starts(nodes, status, place):
    """every node's start in the copy: held where it is, free at its parent's NEW start plus its drawn relative start"""
    st = [0]*len(nodes)
    for v, (a, b, h, par) in enumerate(nodes):
        st[v] = a if status[v] == 'held' else st[par] + place[v]
    return st


def fin_profile(nodes, st, nb):
    d = np.zeros(nb, int)
    for v in range(1, len(nodes)): d[st[v]:st[v] + nodes[v][1] - nodes[v][0] + 1] += 1
    return d


def fin_signature(cnt, G):
    """what the kernel depends on: the tree's shape, every node's status, the held nodes' positions, every free node's cell in its
    parent's frame, and the rooms (relative) of every parent with free children"""
    nodes, kids, status, PL = fin_placements(cnt, G); sig = []
    for v, (a, b, h, par) in enumerate(nodes):
        x = (b - a, h, par, status[v])
        x += (a,) if status[v] == 'held' else (fin_cell(a - nodes[par][0], b - a + 1, G),)
        sig.append(x)
    return tuple(sig), tuple((v, tuple(f), tuple(o)) for v, f, o in PL)


def fin_kernel(s, nb, G):
    """the exact kernel on labelled configurations (s: the bin of every object; the within-bin offsets ride along): uniform over the
    product of the parents' placements and of the heights' permutations in every bin"""
    cnt = np.bincount(s, minlength=nb); nodes, kids, status, PL = fin_placements(cnt, G)
    at = {}
    for v, (a, b, h, _) in enumerate(nodes):
        for k in range(a, b + 1): at[(k, h)] = v
    bins = defaultdict(list)
    for i, b in enumerate(s): bins[b].append(i)
    per = [list(itertools.permutations(range(1, len(bins[b]) + 1))) for b in sorted(bins)]
    Hs = []
    for combo in itertools.product(*per):
        h = [0]*len(s)
        for b, hp in zip(sorted(bins), combo):
            for i, x in zip(bins[b], hp): h[i] = x
        Hs.append(h)
    allP = list(itertools.product(*[o for _, _, o in PL])); K = defaultdict(Fraction); wt = Fraction(1, len(allP)*len(Hs))
    for P in allP:
        place = {c: r for (_, free, _), tup in zip(PL, P) for c, r in zip(free, tup)}; st = fin_starts(nodes, status, place)
        for h in Hs:
            K[tuple(st[at[(b, h[i])]] + b - nodes[at[(b, h[i])]][0] for i, b in enumerate(s))] += wt
    return K


def fin_closure(s0, nb, G, cap=None):
    seen = {tuple(s0)}; front = [tuple(s0)]; Ks = {}; head = 0
    while head < len(front) and (cap is None or len(Ks) < cap):
        s = front[head]; head += 1; Ks[s] = fin_kernel(list(s), nb, G)
        for t in Ks[s]:
            if t not in seen: seen.add(t); front.append(t)
    return Ks, head == len(front)


def fin_profile_closure(cnt, G):
    seen = {tuple(cnt)}; front = [tuple(cnt)]
    while front:
        c = front.pop(); nodes, kids, status, PL = fin_placements(list(c), G)
        for P in itertools.product(*[o for _, _, o in PL]):
            place = {k: r for (_, free, _), tup in zip(PL, P) for k, r in zip(free, tup)}
            d = tuple(fin_profile(nodes, fin_starts(nodes, status, place), len(c)))
            if d not in seen: seen.add(d); front.append(d)
    return seen


# toy count profiles for the final rules:
#  0 free singletons between two spines, one carrying a pile (an only child moving inside its moving parent)
#  1 the root with ONE child spanning everything (held, both ends): its free children kept off both end bins
#  2 a held spine (left) whose only child is FREE, kept off bin 0
#  3 NESTED MOVING LEVELS: a free hump with a free child with a free child (three moving levels)
#  4 ties (three objects in one bin) and a run wider than a 2- or 3-bin cell
#  5 a held spine at each end with a free child each; a free singleton between
#  6 a wide free hump carrying two free children: cells constrain in the hump's own (moving) frame
#  7 a free child of the spanning held child, wider than a cell
FTOYS = ([1, 0, 1, 0, 0, 2, 0, 0, 1, 0, 1],
         [2, 1, 2, 1, 1, 1, 3, 1, 1],
         [1, 1, 2, 2, 1, 1, 0, 0, 1],
         [1, 0, 0, 1, 2, 3, 0, 0, 1, 0, 0, 1],
         [1, 0, 3, 0, 0, 1, 1, 1, 1, 0, 0, 1],
         [1, 2, 1, 0, 0, 1, 0, 1, 2, 1],
         [1, 0, 0, 1, 2, 1, 1, 2, 1, 0, 0, 0, 1],
         [1, 1, 1, 2, 2, 2, 2, 1, 1, 1, 1])
FGS = (1e6, 3.0, 2.0)                                    # cells that do not constrain, of 3 and of 2 bins
TINY = ([1], [3], [1, 1], [2, 0, 1], [1, 2, 1], [1, 0, 0, 1])     # nothing moves: every copy is the record


def _s0(cnt): return [b for b, c in enumerate(cnt) for _ in range(c)]


def _fin_cfg(G, **kw): return Config(bin_width=1.0, grid_cell=G/np.log(2.0), **kw)       # the declared Config, tau = 1: G bins a cell


def test_declared_config_defaults():
    """the defaults are the declared form"""
    c = Config()
    assert (c.cell_fixed, c.cell_start, c.rigid_above, c.sampling, c.null) == (True, False, -6, 'serial', 'levelset')


def test_declared_rules_match_rigidify():
    """the package's tree + rigidify(K = -6) give the rules' held set and the rules' rooms; log2cell_cells (fixed cells) is log2 of the
    rules' number of joint placements (toys and random profiles, several cell sizes)"""
    rng = np.random.default_rng(21); profs = list(FTOYS) + list(TINY)
    for _ in range(300):
        nb = int(rng.integers(1, 16)); c = rng.integers(0, 4, nb); c[0] = max(c[0], 1); c[-1] = max(c[-1], 1); profs.append(list(c))
    for i, cnt in enumerate(profs):
        T = null.rigidify(null.tree(np.array(cnt)), -6); nodes, kids, status = fin_tree(cnt); nb = len(cnt)
        assert len(nodes) == len(T['a']) and all(T['a'][v] == nodes[v][0] and T['b'][v] == nodes[v][1] for v in range(len(nodes)))
        assert all(bool(T['held'][v]) == (status[v] == 'held') for v in range(len(nodes))), cnt
        for v, ks in enumerate(kids):
            free = [c for c in ks if status[c] == 'free']
            if not free: continue
            lo, hi = nodes[v][0], nodes[v][1]
            if status[v] == 'held' and lo == 0: lo = 1
            if status[v] == 'held' and hi == nb - 1: hi = nb - 2
            left = [c for c in ks if status[c] == 'held' and nodes[c][1] < nodes[free[0]][0]]
            right = [c for c in ks if status[c] == 'held' and nodes[c][0] > nodes[free[-1]][1]]
            if left: lo = max(lo, nodes[left[-1]][1] + 2)
            if right: hi = min(hi, nodes[right[0]][0] - 2)
            assert (T['sa'][v], T['sb'][v]) == (lo, hi), (cnt, v)
            assert not [c for c in ks if status[c] == 'held' and nodes[free[0]][0] < nodes[c][0] < nodes[free[-1]][0]]
        G = float(rng.choice([2.0, 3.0, 4.0, 1e6])) if i >= len(FTOYS) + len(TINY) else 3.0
        PL = fin_placements(cnt, G)[3]; n = int(np.prod([len(o) for _, _, o in PL])) if PL else 1
        if n <= 10**6:
            T['Gn'] = np.full(len(T['a']), G); assert abs(null.log2cell_cells(T, G, fixed=True) - np.log2(n)) < 1e-9, (cnt, G)


def test_declared_structure_invariant_on_closure():
    """every count profile the moves reach has the record's tree shape, statuses, held positions, free cells (in the parent's frame) and
    relative rooms, so the free set and the move kernel are the same in every copy; one move reaches the whole set (placements are
    global); the count multiset and the end bins are kept; no merge (the same number of level sets)"""
    for G in FGS:
        for cnt in FTOYS + TINY:
            sig0 = fin_signature(cnt, G); profs = fin_profile_closure(cnt, G)
            nodes, kids, status, PL = fin_placements(cnt, G)
            assert len(profs) == int(np.prod([len(o) for _, _, o in PL])), (G, cnt)      # distinct placements, distinct profiles
            for c in profs:
                c = np.array(c)
                assert fin_signature(c, G) == sig0, (G, cnt, c)
                assert len(fin_profile_closure(list(c), G)) == len(profs)
                assert sorted(c) == sorted(cnt) and c[0] == cnt[0] and c[-1] == cnt[-1]
                T0, T1 = null.rigidify(null.tree(np.array(cnt)), -6), null.rigidify(null.tree(c), -6)
                assert np.array_equal(T0['held'], T1['held']) and np.array_equal(T0['b'] - T0['a'], T1['b'] - T1['a'])


def test_declared_exact_kernel_symmetric_stationary():
    """the exact final kernel on labelled configurations is symmetric on its closure (exact fractions), so the uniform law is
    stationary; the closure moves objects on every toy"""
    full = 0
    for G in FGS:
        for cnt in FTOYS:
            Ks, complete = fin_closure(_s0(cnt), len(cnt), G, cap=1500)
            assert all(Ks[t].get(s, 0) == p for s in Ks for t, p in Ks[s].items() if t in Ks), (G, cnt)
            if complete:
                col = defaultdict(Fraction)
                for s in Ks:
                    for t, p in Ks[s].items(): col[t] += p
                assert all(col[t] == 1 for t in Ks); full += 1
            assert len(Ks) > 1, (G, cnt)
    assert full >= 15


def _fin_sample(cnt, G, N, seed, cfg=None):
    nb = len(cnt); s0 = _s0(cnt); rng = np.random.default_rng(seed); off = rng.uniform(.1, .9, len(s0)); off[0] = 0.0
    y = np.array(s0) + off; C, T = null.sample_from(y, 0.0, nb, N, int(seed) + 1, cfg or _fin_cfg(G)); obs = defaultdict(int)
    for c in C: obs[tuple(np.floor(c - off + 1e-9).astype(int).tolist())] += 1
    return s0, obs, C, y


def test_declared_sampler_matches_exact_kernel():
    """the package's sampler (null.sample_from under the declared Config) against the exact final kernel, labelled outcomes: the support
    inside the kernel's, chi-square; within-bin offsets kept exactly"""
    for G in FGS:
        for cnt in FTOYS:
            s0, obs, C, y = _fin_sample(cnt, G, 30000, 31); K = fin_kernel(s0, len(cnt), G)
            assert set(obs) <= set(K), ('outside the kernel', G, cnt)
            off = y - np.floor(y); assert np.allclose(C - np.floor(C), off[None, :], atol=1e-9)
            keys = sorted(K); f = np.array([obs.get(k, 0) for k in keys]); e = np.array([float(K[k]) for k in keys])*30000
            assert len(keys) > 1 and chisquare(f, e).pvalue > 1e-4, (G, cnt, chisquare(f, e).pvalue)


def test_declared_tiny_records_unchanged():
    """records with nothing free (one object, one bin, ties only, both ends only): every copy is the record, under null.copies"""
    for cnt in TINY:
        s0 = _s0(cnt); y = np.array(s0) + np.r_[0.0, np.linspace(.2, .8, len(s0) - 1)] if len(s0) > 1 else np.zeros(1)
        C, info = null.copies(y, _fin_cfg(3.0), 7, np.random.default_rng(3)); assert np.allclose(C, y[None, :]), cnt


def test_declared_sampler_placements_random_profiles():
    """on random count profiles (cells of 2-4 bins and unconstraining), the copies' count profiles are uniform over the rules' joint
    placements (a profile determines the placement): support and chi-square"""
    rng = np.random.default_rng(8); done = 0
    while done < 30:
        nb = int(rng.integers(8, 16)); cnt = rng.choice([0, 0, 1, 1, 2, 3], nb); cnt[0] = max(cnt[0], 1); cnt[-1] = max(cnt[-1], 1)
        G = float(rng.choice([2.0, 3.0, 4.0, 1e6])); nodes, kids, status, PL = fin_placements(list(cnt), G)
        allP = list(itertools.product(*[o for _, _, o in PL]))
        if len(allP) < 2 or len(allP) > 400: continue
        prof = set()
        for P in allP:
            place = {c: r for (_, free, _), tup in zip(PL, P) for c, r in zip(free, tup)}
            prof.add(tuple(fin_profile(nodes, fin_starts(nodes, status, place), nb)))
        assert len(prof) == len(allP)
        N = 200*len(allP); s0 = _s0(list(cnt)); y = np.array(s0) + np.r_[0.0, np.full(len(s0) - 1, .5)]
        C, _ = null.sample_from(y, 0.0, nb, N, 77 + done, _fin_cfg(G))
        obs = defaultdict(int)
        for c in C: obs[tuple(np.bincount(np.floor(c + 1e-9).astype(int), minlength=nb))] += 1
        assert set(obs) <= prof, (list(cnt), G)
        keys = sorted(prof); f = np.array([obs.get(k, 0) for k in keys])
        assert chisquare(f).pvalue > 1e-4, (list(cnt), G, chisquare(f).pvalue)
        done += 1


def test_declared_serial_rank_uniform():
    """the serial copies (null.copies, Besag & Clifford 1989): a record drawn uniformly from its closure gets a uniform rank among the
    B + 1 (ties broken at random; a continuous statistic of the labelled configuration); B = 3, 1 and 4 moves between copies; one toy with
    nested moving levels"""
    G = 3.0; B = 3
    for cnt, step in ((FTOYS[0], 4), (FTOYS[3], 1), (FTOYS[6], 4)):
        nb = len(cnt); Ks, complete = fin_closure(_s0(cnt), nb, G); assert complete; states = sorted(Ks); n = len(_s0(cnt))
        rng = np.random.default_rng(99); off = rng.uniform(.1, .9, n); off[0] = 0.0
        W = rng.normal(size=(n, nb)); stat = lambda s: float(W[np.arange(n), s].sum())
        cfg = _fin_cfg(G, serial_step=step); ranks = np.zeros(B + 1, int)
        for rep in range(2500):
            s = np.array(states[rng.integers(len(states))]); y = s + off
            C, info = null.copies(y, cfg, B, rng)
            sc = [stat(np.floor(c - off + 1e-9).astype(int)) for c in C]; s0 = stat(s)
            gt = sum(v > s0 + 1e-12 for v in sc); eq = sum(abs(v - s0) <= 1e-12 for v in sc)
            ranks[gt + rng.integers(eq + 1)] += 1
        assert chisquare(ranks).pvalue > 1e-3, (cnt, ranks)


def test_declared_structure_invariant_real_records():
    """on real and dense records (as written, the declared Config, serial copies): every copy has the record's bin grid (no value on a
    bin edge: the bins recomputed from a copy are the transported bins), tree shape, held set, held positions and rooms, and every free
    level set's cell in its parent's frame; the extremes are kept"""
    from symmetros import precision, data
    cfg = Config(); G = cfg.grid_cell*np.log(2.0)/cfg.tau; rng = np.random.default_rng(1)
    def sig(v, lo, nb):
        b = np.clip(np.floor((v - lo)/cfg.tau).astype(int), 0, nb - 1); T = null.rigidify(null.tree(np.bincount(b, minlength=nb)), -6)
        par = np.zeros(len(T['a']), int)
        for u in range(len(T['a'])): par[T['kids'][T['kptr'][u]:T['kptr'][u + 1]]] = u
        out = []
        for u in range(len(T['a'])):
            w = int(T['b'][u] - T['a'][u] + 1)
            pos = (int(T['a'][u]), int(T['sa'][u]), int(T['sb'][u])) if T['held'][u] else fin_cell(int(T['a'][u] - T['a'][par[u]]), w, G)
            out.append((w, int(par[u]), int(T['held'][u]), pos))
        return tuple(out)
    x3 = np.sort(np.round(np.exp(np.log(5) + np.random.default_rng(5).uniform(0, 2.5, 3000)), 1))
    for x in (data.load('europe'), data.load('erechtheion'), x3):
        rs, _ = precision.readings(x, cfg); y = precision.latent(x, rs[0][1], rs[0][0], rng, True)
        C, info = null.copies(y, cfg, 30, rng); lo = y.min(); nb = info['nbins']; s0 = sig(y, lo, nb)
        fr = ((y - lo)/cfg.tau) % 1.0; assert np.all((fr > 1e-6) & (fr < 1 - 1e-6) | (y == lo))      # off the bin edges
        assert sum(t[2] == 0 for t in s0) > 5
        for c in C:
            assert sig(c, lo, nb) == s0 and abs(c.min() - y.min()) < 1e-9 and abs(c.max() - y.max()) < 1e-9
