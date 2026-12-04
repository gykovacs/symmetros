"""BRONZE AGE EUROPE ON THE PUBLISHED SAMPLES: the quantogram tests (baselines.cqa, the jitter test; baselines.kendall) on the europe
record's 7-200 g window, on the shekel-range weights of the same database within 7-200 g (the sample of Ialongo 2025, Tab. 4.1, p. 55:
n = 140, 9.6 g, phi 4.70; the database's 'order of magnitude' field, which the record does not use: it is the author's assignment of each
type to a unit) and on the earlier PNAS 2021 Europe group (Lago et al. 2024, Fig. 3B).  Grids as in 08_baselines: on every mass
(baselines.practice_grid) and told the documented unit (0.5-1.5 U, step 0.2 % of U, U the geometric mean of 9.4-10.2 g).
-> results/europe_published_sample.json"""
from _common import *
import json, pandas as pd
from symmetros import baselines as bl

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ITERS = 1999


def window(x, hi_open=False):
    x = np.asarray(x, float); return x[(x >= 7) & ((x < 200) if hi_open else (x <= 200))]


if __name__ == '__main__':
    src = pd.read_csv(f'{data.HERE}/sources/ialongo_lago_2024_european_balance_weights.csv'); w = src[src.decision == 'keep']
    rec = pd.read_csv(f'{data.HERE}/records/europe.csv').mass.values; assert len(w) == len(rec) and np.allclose(np.sort(w.mass_g.values), np.sort(rec))   # (the 0.5 g floor of data.load does not reach 7-200 g)
    s01 = pd.read_csv(f'{data.HERE}/sources/ialongo_hermann_rahmstorf_2021_pnas_sd01_balance_weights.csv')
    pnas = pd.DataFrame({'mass': s01[s01.system == 'Europe'].mass_g.values}); assert len(pnas) == 222      # the Europe group of Dataset S01, as released
    U = float(np.sqrt(9.4*10.2))
    SAMPLES = {'record, 7-200 g': window(rec), 'shekel-range, 7-200 g (Ialongo 2025)': window(w[w.order_of_magnitude == 'shekel'].mass_g),
               'PNAS 2021 Europe group, 7-200 g (Lago et al. 2024)': window(pnas.mass, hi_open=True)}
    GRIDS = {'every mass': bl.practice_grid('g'), 'told the unit': bl.grid(0.5*U, 1.5*U, 0.002*U)}
    out = {}
    for sn, x in SAMPLES.items():
        for gn, Q in GRIDS.items():
            for tn, f in (('jitter test', bl.cqa), ('Kendall', bl.kendall)):
                r = f(x, Q, ITERS, 1); out[f'{sn} | {gn} | {tn}'] = dict(n=int(len(x)), q=float(r['q']), phi=float(r['phi']), p=float(r['p']))
                print(f'{sn:52s} {gn:14s} {tn:12s} n {len(x):4d}  q {r["q"]:7.3f}  phi {r["phi"]:5.2f}  p {r["p"]:.4f}', flush=True)
    json.dump(out, open(f'{ROOT}/results/europe_published_sample.json', 'w'), indent=1)
