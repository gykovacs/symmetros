"""THE SCATTER OF WEIGHTS ABOUT THEIR DENOMINATIONS, by mass: for the two records of one documented standard read most firmly (Ur and
Nippur, the Mesopotamian shekel), the robust scatter (1.4826 x the median absolute deviation) of the log deviation of every object
within 6 % of the nearest line of the unit read, in five mass bands.  Relative scatter that stays constant over the bands supports the
relative-error model and places the 2 % bin just below the scatter of objects made to one denomination.  No study is run: the units
are those of 01_read.  -> results/scatter.json"""
from _common import *
from symmetros import lines

RECORDS = {'ur': 8.31, 'nippur': 8.30}                                  # the units read (01_read; Table 3 of the paper)
BANDS = [(0.5, 4.0), (4.0, 12.0), (12.0, 40.0), (40.0, 200.0), (200.0, np.inf)]
WINDOW = 0.06                                                          # objects within 6 % of a line (the window caps the scatter near 3.5-4 %)


def scatter(x, unit, lineset):
    x = np.asarray(x, float); grid = np.log(unit) + np.log(np.asarray(lines.SETS[lineset], float))
    d = np.log(x)[:, None] - grid[None, :]; dev = d[np.arange(len(x)), np.argmin(np.abs(d), 1)]; near = np.abs(dev) < WINDOW; out = []
    for lo, hi in BANDS:
        m = near & (x >= lo) & (x < hi)
        if m.sum() < 5: continue
        s = 1.4826*float(np.median(np.abs(dev[m] - np.median(dev[m])))); out.append(dict(lo=lo, hi=float(hi) if np.isfinite(hi) else None, n=int(m.sum()), relative=s, absolute=s*float(np.median(x[m]))))
    return out


if __name__ == '__main__':
    A = args(__doc__); rows = []
    for name, unit in RECORDS.items():
        b = scatter(data.load(name), unit, A.cfg.lineset); rows.append(dict(job=[name], unit=unit, bands=b))
        for r in b: print('%-7s %6g-%-6s g  n %3d  relative scatter %.1f %%  absolute %.2f g' % (name, r['lo'], '' if r['hi'] is None else '%g' % r['hi'], r['n'], 100*r['relative'], r['absolute']))
    studies.save(out_name('scatter', A), rows)
