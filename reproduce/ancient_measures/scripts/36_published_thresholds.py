"""THE PUBLISHED MONTE CARLO THRESHOLDS OF THE SHEKEL RANGE (Ialongo 2025, p. 55, Fig. 4.6: the shekel-range balance weights of Bronze Age
Europe within 7-200 g, best quantum 9.6 g, phi 4.70; 1 % and 5 % thresholds 3.85 and 3.31; 1000 copies jittered by +-15 %).  The jitter
test (baselines.cqa, which reproduces the released CQArchaeo code, Supplement S6.1) on the same 140 objects, over several windows of quanta
(the window is not reported): the peak and the 1 % and 5 % thresholds, the 10th and 50th largest of the 1000 copies' highest values.
-> results/published_thresholds.json"""
from _common import *
import json, pandas as pd
from symmetros import baselines as bl

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WINDOWS = {'2-24 g': (2.0, 24.0), '4-24 g': (4.0, 24.0), '4-16 g': (4.0, 16.0), '0.5-1.5 times 9.6 g': (4.8, 14.4)}

if __name__ == '__main__':
    w = pd.read_csv(f'{data.HERE}/sources/ialongo_lago_2024_european_balance_weights.csv'); w = w[w.decision == 'keep']
    x = w.mass_g[w.order_of_magnitude == 'shekel'].values; x = x[(x >= 7) & (x <= 200)]
    out = dict(n=int(len(x)), published=dict(q=9.6, phi=4.70, alpha_1=3.85, alpha_5=3.31))
    for name, (lo, hi) in WINDOWS.items():
        Q = bl.grid(lo, hi, 0.02); ph = bl.phi(x, Q); j = int(np.argmax(ph)); rng = np.random.default_rng(1)
        M = np.sort(bl.phi_max([x*(1 + rng.uniform(-.15, .15, len(x))) for _ in range(1000)], Q))[::-1]
        out[name] = dict(q=float(Q[j]), phi=float(ph[j]), alpha_1=float(M[9]), alpha_5=float(M[49]), p=float((1 + np.sum(M >= ph[j]))/1001))
        print('%-22s n %d  peak %.2f at %.2f g   1 %% threshold %.2f   5 %% threshold %.2f   p %.3f' % (name, len(x), ph[j], Q[j], M[9], M[49], out[name]['p']), flush=True)
    json.dump(out, open(f'{ROOT}/results/published_thresholds.json', 'w'), indent=1)
