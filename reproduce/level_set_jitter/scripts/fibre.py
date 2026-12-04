"""THE FREEDOM OF THE TWO NULLS (Section 4.2, Figure 2): per family and size, 40 simulated records without a system:
  level-set jitter   the fibre's size in bits, log2 |F(c)| (null.log2cell_cells, the declared held set and cells), and the lower bound
                     (eq. lowerbound): the sum, over the FREE nodes whose only child is free, of log2 of the child's cell-allowed starts
                     in the parent (a free node's stretch is the node itself, so the count is exact for that node)
  pattern jitter     the movable runs at linkage 2 % (runs other than the two held end runs) and the share of records with fewer than three
                     runs (frozen)
    python fibre.py     -> ../results/fibre_curve.json"""
import os, json, numpy as np
from symmetros import null, simulate, Config

HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, '..', 'results')
cfg = Config(); tau = cfg.tau; G = cfg.grid_cell*np.log(2.0)/tau
FAMILIES = ['L1', 'flat_std', 'NL:smooth', 'NL:piles', 'D:humps:0:0.02']
SIZES = [30, 100, 300, 1000, 3000, 10000]; RECORDS = 40


def tree_of(y):
    cnt = np.bincount(np.floor((y - y.min())/tau + 1e-9).astype(int)); return null.rigidify(null.tree(cnt), cfg.rigid_above)


def bits(T): return float(null.log2cell_cells(T, G, fixed=True, start=cfg.cell_start))


def lower_bound(T):
    a, b, held, kp, kd = T['a'], T['b'], T['held'], T['kptr'], T['kids']; s = 0.0
    for v in range(len(a)):
        ch = kd[kp[v]:kp[v + 1]]
        if held[v] or len(ch) != 1 or held[ch[0]]: continue
        u = ch[0]; wv, wu = b[v] - a[v] + 1, b[u] - a[u] + 1; k = np.floor((a[u] - a[v] + (wu - 1)/2)/G)
        s += np.log2(sum(1 for st in range(0, wv - wu + 1) if np.floor((st + (wu - 1)/2)/G) == k))
    return float(s)


def runs(y): y = np.sort(y); return int(1 + np.sum(np.diff(y) > tau + 1e-9))


if __name__ == '__main__':
    out = {}
    for fam in FAMILIES:
        for n in SIZES:
            B, LB, Rn = [], [], []
            for k in range(RECORDS):
                y = np.log(np.asarray(simulate.record(f'{fam}@{n}', 40000 + k)[0], float)); T = tree_of(y)
                B.append(bits(T)); LB.append(lower_bound(T)); Rn.append(runs(y))
            Rn = np.array(Rn); LB = np.array(LB); B = np.array(B)
            assert np.all(LB <= B + 1e-9), (fam, n)
            out[f'{fam}@{n}'] = dict(lsj_bits_median=float(np.median(B)), lsj_bits_q10=float(np.percentile(B, 10)),
                                     lower_bound_median=float(np.median(LB)), pj_movable_median=float(np.median(np.maximum(Rn - 2, 0))),
                                     pj_frozen=float(np.mean(Rn < 3)), records=RECORDS)
            print('%-22s bits %6.1f  bound %6.1f  pj movable %5.1f  frozen %.2f' % (f'{fam}@{n}', np.median(B), np.median(LB),
                  out[f'{fam}@{n}']['pj_movable_median'], out[f'{fam}@{n}']['pj_frozen']))
    os.makedirs(RES, exist_ok=True); json.dump(out, open(os.path.join(RES, 'fibre_curve.json'), 'w'), indent=1)
