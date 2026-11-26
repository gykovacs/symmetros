"""The README's opening figure: a record, three of its copies under the null, and the record's score among its copies' (Nippur).
    python figures/readme/hero.py     -> figures/readme/hero.png"""
import os, sys, numpy as np, matplotlib; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')); matplotlib.use('Agg'); import matplotlib.pyplot as plt
import symmetros
from symmetros import data, inference, lines, profile, Config

NAME, B = 'nippur', 999; cfg = Config(); x = data.load(NAME); seed = symmetros.seed_of(NAME)
r = symmetros.test(x, B=B, seed=seed); y, C, _ = inference.draw(x, cfg, B, seed); S = np.asarray(profile.score(np.vstack([y, C]), cfg)[1], float)        # the record's score first, then the copies'
u = r.unit; L = np.log(u) + lines.log_lines(cfg.lineset); L = L[(L > y.min() - .05) & (L < y.max() + .05)]
INK, MUTED, REC, COPY, LINE = '#1f2328', '#6e7781', '#0b5cad', '#9aa4af', '#d1242f'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.edgecolor': '#d0d7de', 'axes.linewidth': .8, 'xtick.color': MUTED, 'ytick.color': MUTED, 'text.color': INK})
fig = plt.figure(figsize=(12, 5.4), dpi=170); g = fig.add_gridspec(4, 2, width_ratios=[3.1, 1], hspace=.16, wspace=.09, left=.045, right=.985, top=.80, bottom=.11)
edges = np.arange(y.min() - .01, y.max() + .03, cfg.bin_width); top = None
for i, (row, lab, col) in enumerate([(y, 'the record', REC)] + [(C[k], 'a copy under the null', COPY) for k in (0, 1, 2)]):
    a = fig.add_subplot(g[i, 0]); h, _ = np.histogram(row, edges); top = top or h.max()*1.08
    for l in L: a.axvline(l, color=LINE, lw=.7, alpha=.55 if i == 0 else .28, zorder=1)
    a.bar(edges[:-1], h, width=np.diff(edges)*.9, align='edge', color=col, zorder=2); a.set_ylim(0, top); a.set_xlim(edges[0], edges[-1]); a.set_yticks([])
    for s in ('top', 'right', 'left'): a.spines[s].set_visible(False)
    a.text(.004, .80, lab, transform=a.transAxes, color=INK if i == 0 else MUTED, fontsize=10, fontweight='bold' if i == 0 else 'normal')
    t = [v for v in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000) if edges[0] < np.log(v) < edges[-1]]; a.set_xticks(np.log(t)); a.set_xticklabels([str(v) for v in t] if i == 3 else [])
    if i == 3: a.set_xlabel('mass, g (log scale, 2 % bins)', color=MUTED)
a = fig.add_subplot(g[:, 1]); a.hist(S[1:], bins=34, color=COPY, zorder=2); a.axvline(S[0], color=REC, lw=2.2, zorder=3)
for s in ('top', 'right', 'left'): a.spines[s].set_visible(False)
a.set_yticks([]); a.set_xlabel('alignment score', color=MUTED); yl = a.get_ylim()[1]
a.text(S[0] - .12, yl*.97, 'the record', color=REC, ha='right', va='top', fontweight='bold'); a.text(np.percentile(S[1:], 90), yl*.62, '%d copies' % B, color=MUTED, ha='left', va='bottom')
fig.text(.045, .94, 'Nippur, %d balance weights: a unit of %.2f g, p = %.3f' % (len(x), u, r.p), fontsize=14, fontweight='bold')
fig.text(.045, .885, 'Red lines: the multiples and fractions of the unit read. The copies keep every pile and hump of the record and move them; the lattice does not survive.', fontsize=9.5, color=MUTED)
fig.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'hero.png'), facecolor='white'); print(r.p, u, S[0], np.median(S[1:]))
