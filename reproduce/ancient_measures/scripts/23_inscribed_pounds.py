"""THE POUND THE INSCRIPTIONS IMPLY, Roman Britain (RIB II 2412): for every weight with a readable mark of its denomination
(data/sources/rib_roman_weights/denominations.csv), mass / denomination, kept within 240-400 g; split into the objects the further
step puts on its lattice at the record's fixed seed (systems.sequence, the declared form; the free objects within its tolerance of its lines, whether it is read or not) and the rest.
-> results/inscribed_pounds.json"""
from _common import *
import pandas as pd
FIX = {'s': .5, 'su': 1/24, 'sic': 1/48, 'tri': 1/3, 'sept': 7/12}


def denom(code, m):
    if code in FIX: return FIX[code]
    k, n = code[0], int(code[1:])
    if k == 'u': return n/12
    if k == 'l': return float(n)
    c = [d for d in (n/12, float(n)) if 240 <= m/d <= 400]; return c[0] if len(c) == 1 else None


if __name__ == '__main__':
    A = args(__doc__); name = 'rib_roman_weights'; here = os.path.join(data.HERE, 'sources', name)
    t = pd.read_csv(os.path.join(here, name + '.csv')); D = dict(pd.read_csv(os.path.join(here, 'denominations.csv'), usecols=['rib', 'mark']).values)
    x = np.asarray(data.load(name), float); st, y, rd = systems.sequence(x, A.cfg, 1999, seed_of(name, 0), max_systems=2, B_further=1999)
    second = set()
    if len(st) > 1 and st[1]['unit'] == st[1]['unit']:          # the further step's lattice, read or not: the objects outside the first system's
        from symmetros.lines import log_lines                     # pinned bins within the further step's tolerance of its lines (as systems does when read)
        xs = np.sort(x); o = np.argsort(x); ys = np.log(xs); lo = float(ys[0]); nb = int(np.floor((ys[-1] - lo)/A.cfg.tau)) + 1
        pinned_bins = set(systems.pinned.bins_of(np.log(x[np.asarray(st[0]['held'], int)]), lo, nb, A.cfg.tau).tolist())
        free = ~np.isin(systems.pinned.bins_of(ys, lo, nb, A.cfg.tau), list(pinned_bins)); yv = systems.view(ys, lo, A.cfg)
        w = float(systems.tolerance(np.sort(yv[free]), st[1]['unit'], A.cfg)[0]); L = np.log(st[1]['unit']) + log_lines(A.cfg.lineset)
        on = free & (np.min(np.abs(yv[:, None] - L[None, :]), axis=1) <= w); second = set(np.round(xs[on], 2).tolist())
    rows = []
    for _, r in t.iterrows():
        if r['rib'] not in D: continue
        d = denom(D[r['rib']], r['mass'])
        if d is None or not 240 <= r['mass']/d <= 400: continue
        rows.append(dict(rib=r['rib'], mass=float(r['mass']), site=str(r['site']), mark=D[r['rib']], pound=float(r['mass']/d), second=round(float(r['mass']), 2) in second))
    R = pd.DataFrame(rows); out = dict(first=dict(p=st[0]['p'], unit=st[0]['unit'], named=st[0]['named']),
                                       further=dict(p=st[1]['p'], unit=st[1]['unit'], named=st[1]['named'], objects=len(second)) if len(st) > 1 else None, weights=rows)
    for g, G in R.groupby('second'):
        k = 'on the further lattice' if g else 'the rest'; out[k] = dict(n=int(len(G)), median=float(G.pound.median()), q25=float(G.pound.quantile(.25)), q75=float(G.pound.quantile(.75)))
        print('%-24s n %3d  implied pound median %.1f g (middle half %.1f-%.1f)' % (k, len(G), G.pound.median(), G.pound.quantile(.25), G.pound.quantile(.75)))
    print('further step at the fixed seed: p %.3f, unit %.1f g, %d objects on its lattice (read or not)' % (st[1]['p'], st[1]['unit'], len(second)))
    studies.save(out_name('inscribed_pounds', A), [dict(job=['rib'], **out)])
