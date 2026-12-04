"""BLINDNESS (Proposition prop:blind(b)): a statistic that looks inside the bins is not protected.  Every bin's objects are tied at one
offset, the offsets distinct from bin to bin; t = the number of exactly tied pairs.  The record's profile is the generated record's, its
law irrelevant (the profile is held by the null); a copy's t = sum over (bin k, destination d) of C(n_kd, 2) <= sum_k C(c_k, 2), with
equality only if every bin's objects stay together, so t is largest at the record and the test rejects whenever the copies separate the
objects of a bin.  40 records each of three families at 300 objects, 99 copies (the declared null, sample_from).
    python blind.py      -> ../results/blind_counterexample.json"""
import os, json, numpy as np
from symmetros import null, simulate, Config

HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, '..', 'results')
cfg = Config(); tau = cfg.tau


def ties(z):
    _, k = np.unique(np.round(z, 12), return_counts=True); return int(np.sum(k*(k - 1)//2))


if __name__ == '__main__':
    out = {}
    for fam in ['NL:smooth@300', 'L1@300', 'D:humps:0:0.02@300']:
        ps = []
        for k in range(40):
            y = np.log(np.asarray(simulate.record(fam, 40000 + k)[0], float)); lo = y.min()
            b = np.floor((y - lo)/tau + 1e-9).astype(int); off = (np.random.default_rng(k).random(b.max() + 1)*0.8 + 0.1)[b]
            z = lo + (b + off)*tau; C, _ = null.sample_from(z, lo, int(b.max()) + 1, 99, 1000 + k, cfg)
            t0 = ties(z); tc = np.array([ties(c) for c in C]); assert np.all(tc <= t0); ps.append((1 + np.sum(tc >= t0))/100)
        out[fam] = dict(reject_at_5pc=float(np.mean(np.array(ps) <= .05)), median_p=float(np.median(ps)), records=40, copies=99)
        print(fam, out[fam])
    os.makedirs(RES, exist_ok=True); json.dump(out, open(os.path.join(RES, 'blind_counterexample.json'), 'w'), indent=1)
