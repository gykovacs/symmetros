"""THE JITTER TEST AGAINST CQARCHAEO: symmetros.baselines (the quantogram and the jitter Monte Carlo) and the published CQArchaeo code
(reference/software/lago_nhb_repo/.../CQA_&_MC.py; Ialongo and Lago 2024) on the published dataset of that paper, the Bronze Age fragments of
phases 2 and 3, 7 <= mass < 200 g, quanta 2-16 g in steps of 0.02, 1000 jittered copies (+-15 %).  The dataset is not redistributed: download
the supplement of Ialongo and Lago 2024 (Nature Human Behaviour 8, 1660-1675) and pass its path.  The reference script is run as published,
with a fixed seed and without the plot.
usage: python 12_cqa_reference.py --data path/to/DB_SI.xlsx [--ref path/to/CQA_&_MC.py]   -> results/cqa_reference.json"""
import argparse, json, os, re, subprocess, sys, tempfile
import numpy as np, pandas as pd
from symmetros import baselines as bl
from scipy.stats import ks_2samp

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.environ.get('CQA_REFERENCE', os.path.join(HERE, '..', 'reference', 'lago_nhb_repo', 'GiancarloLago-Prehistoric-consumption-supplementa-NHB-e983bb9', 'CQA_&_MC.py'))   # not redistributed: put it there, or set CQA_REFERENCE / --ref


def reference(data):
    s = open(REF).read().replace("import pandas as pd", "import matplotlib; matplotlib.use('Agg')\nimport pandas as pd", 1)
    s = s.replace("pd.read_excel('DB_SI.xlsx')", "pd.read_excel(%r)" % os.path.abspath(data)).replace("plt.show()", "")
    s = s.replace("# Define the Monte Carlo parameters", "np.random.seed(20261112)\n# Define the Monte Carlo parameters", 1)
    s += "\nimport json\nprint('REF', json.dumps(dict(max_phi=float(max_value), quantum=float(quantum_max), alpha_5=float(alpha_5), alpha_1=float(alpha_1), mc_max=[float(v) for v in mc_max_column.values])))\n"
    with tempfile.NamedTemporaryFile('w', suffix='.py', delete=False) as f: f.write(s)
    out = subprocess.run([sys.executable, f.name], capture_output=True, text=True, check=True).stdout
    return json.loads(re.search(r'^REF (.*)$', out, re.M).group(1))


def ours(data):
    d = pd.read_excel(data); d = d.loc[(d['complete/fragmented/undetermined'] == 'fragment') & (d['Phase'].isin([2, 3]))]
    x = d['Weight_obj']; x = x[(x >= 7) & (x < 200)].dropna().values.astype(float); Q = np.arange(2, 16 + .02, .02)
    ph = bl.phi(x, Q); j = int(np.argmax(ph)); rng = np.random.default_rng(20261112)
    T = np.sort([bl.phi(x*(1 + rng.uniform(-.15, .15, len(x))), Q).max() for _ in range(1000)])[::-1]
    return dict(n=len(x), max_phi=float(ph[j]), quantum=float(Q[j]), alpha_5=float(T[49]), alpha_1=float(T[9]), mc_max=T.tolist())


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0]); p.add_argument('--data', required=True); p.add_argument('--ref', default=REF); a = p.parse_args(); REF = a.ref
    R, O = reference(a.data), ours(a.data)
    res = dict(n=O['n'])
    for k, D in (('reference', R), ('symmetros', O)):
        m = np.asarray(D['mc_max']); res[k] = dict(max_phi=D['max_phi'], quantum=D['quantum'], alpha_5=D['alpha_5'], alpha_1=D['alpha_1'],
                                                    mc_mean=float(m.mean()), mc_sd=float(m.std()), p=float((1 + (m >= D['max_phi']).sum())/(len(m) + 1)))
    res['ks_p'] = float(ks_2samp(R['mc_max'], O['mc_max']).pvalue)
    json.dump(res, open(os.path.join(HERE, '..', 'results', 'cqa_reference.json'), 'w'), indent=1); print(json.dumps(res, indent=1))
