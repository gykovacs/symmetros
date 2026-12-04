"""The published records under every form (first system): read or not at 5 %, the p-value and the unit, beside the declared null.
    python compare_readings.py      (reads ../../results/read.json and ../results/read_<form>.json)"""
import os, json, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', '..', 'ancient_measures', 'scripts'))
FORMS = ['declared', 'pattern jitter', 'gap mirror', 'gap dihedral', 'gap permutation', 'cells quarter octave', 'cells 1 octave', 'not blind', 'one move']
def path(f):
    if f == 'declared': return os.path.join(HERE, '..', '..', 'ancient_measures', 'results', 'read.json')
    if f == 'pattern jitter': return os.path.join(HERE, '..', '..', 'ancient_measures', 'results', 'read_pattern_jitter.json')
    return os.path.join(HERE, '..', 'results', 'read_' + f.replace(' ', '_') + '.json')
R = {}
for f in FORMS:
    if os.path.exists(path(f)): R[f] = {r['job'][0]: r['steps'][0] for r in json.load(open(path(f)))}
names = sorted(R['declared'])
print('%-20s' % 'record' + ''.join('%15s' % f[:14] for f in R))
for n in names:
    print('%-20s' % n + ''.join('%15s' % (('%.3f%s' % (R[f][n]['p'], '*' if R[f][n]['p'] <= .05 else ' ')) if n in R[f] else '-') for f in R))
print('%-20s' % 'read (p <= .05)' + ''.join('%15d' % sum(R[f][n]['p'] <= .05 for n in names if n in R[f]) for f in R))
