"""THE UNITS NAMED, WITH INTERVALS: for every record read in 01_read (the declared seed, first p <= .05; its further system too), the
unit named re-fitted on the record's objects (symmetros.unit.estimate) and its 95 % resampling interval (symmetros.unit.interval:
the objects resampled with replacement, the unit re-fitted near the one named each time, the central 95 % widened by unit.WIDEN).
-> results/unit_intervals.json"""
from _common import *
import json
from symmetros import unit

if __name__ == '__main__':
    A = args(__doc__); out = {}
    for r in studies.load('read'):
        name = r['job'][0]; x = data.load(name)
        for k, s in enumerate(r['steps']):
            if s['p'] > .05 or not s.get('named'): continue
            e, lo, hi = unit.interval(x, s['named'], A.cfg, seed=seed_of(name, 0))
            out['%s%s' % (name, '' if k == 0 else ' further')] = dict(named=s['named'], estimate=e, lo=lo, hi=hi, half_width_pc=100*np.log(hi/lo)/2)
            print('%-26s named %9.4g   estimate %9.4g   95 %% %9.4g - %9.4g   (+-%.2f %%)' % (name + ('' if k == 0 else ' further'), s['named'], e, lo, hi, 100*np.log(hi/lo)/2), flush=True)
    json.dump(out, open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'results', 'unit_intervals.json'), 'w'), indent=1)
