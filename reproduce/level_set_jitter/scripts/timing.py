"""COMPUTATIONAL COST (Section 6): wall time of the declared null's copies and of the declared statistic, one process, per record of
the dense smooth family at 300 and 3000 objects and for the ring and rib ingots (4419 objects); 199 copies, the median of 5 runs.
    python timing.py     -> ../results/timing.json"""
import os, json, time, platform, numpy as np
from symmetros import Config, simulate, inference, data, profile
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, '..', 'results'); cfg = Config(); B = 199
def run(x):
    tc, ts = [], []
    for k in range(5):
        t0 = time.perf_counter(); y, C, _ = inference.draw(x, cfg, B, 1000 + k); t1 = time.perf_counter()
        profile.score(np.vstack([y[None], C]), cfg); t2 = time.perf_counter(); tc.append(t1 - t0); ts.append(t2 - t1)
    return dict(objects=len(x), copies_s=float(np.median(tc)), statistic_s=float(np.median(ts)))
if __name__ == '__main__':
    inference.draw(simulate.record('NL:smooth@300', 1)[0], cfg, 9, 1)            # compile once
    out = {'dense smooth, 300': run(simulate.record('NL:smooth@300', 40000)[0]), 'dense smooth, 3000': run(simulate.record('NL:smooth@3000', 40000)[0]),
           'ring and rib ingots': run(data.load('bronze_rings_ribs')), 'machine': platform.processor() or platform.machine(), 'copies': B}
    print(json.dumps(out, indent=1)); json.dump(out, open(os.path.join(RES, 'timing.json'), 'w'), indent=1)
