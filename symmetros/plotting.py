"""FIGURES: the dissected histogram of an Analysis (matplotlib, imported on use).  Every system's attributed objects in its own colour, the
rest grey, in the null's bins; each system's lines as ticks above the bars, its main denominations labelled; optionally a second panel
with a known source of each object (truth: an array of labels in the order of the sorted values)."""
import numpy as np
from .lines import log_lines

COLOURS = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100']
GREY = '#c9ccd1'; INK = '#2b2b2b'
TRUTH = ['#8a5cc7', '#1baf7a', '#9a9a9a', '#eda100']
_LABELS = {1: '1', 2: '2', 3: '3', 5: '5', 10: '10', 20: '20', 30: '30', 60: '60', .5: '½', 1/3: '⅓'}


def _label(v):
    for k, s in _LABELS.items():
        if abs(np.log(v/k)) < 1e-6: return s
    return None


def dissected(a, ax=None, truth=None, title=None):
    import matplotlib.pyplot as plt
    y = a.latent; cfg = a.cfg; tau = cfg.tau; lo = y.min(); nb = int((y.max() - lo)/tau) + 1
    bi = np.minimum(((y - lo)/tau).astype(int), nb - 1); edges = np.exp(lo + np.arange(nb + 1)*tau); wdt = np.diff(edges); lab = a.labels()
    if ax is None:
        rows = 2 if truth is not None else 1
        fig, axs = plt.subplots(rows, 1, figsize=(13, 4.3*rows + .6), sharex=True, squeeze=False); axs = axs[:, 0]
    else: axs = [ax] if truth is None else list(ax); fig = axs[0].figure
    A = axs[0]; bot = np.zeros(nb)
    for s in a.systems:
        cnt = np.bincount(bi[lab == s.index], minlength=nb)
        A.bar(edges[:-1], cnt, bottom=bot, width=wdt, align='edge', color=COLOURS[(s.index - 1) % 4], edgecolor='white', linewidth=.4,
              label='system %d: unit %.4g, p %.3f (%d objects)' % (s.index, s.named, s.p, len(s.objects))); bot += cnt
    cnt = np.bincount(bi[lab == 0], minlength=nb)
    A.bar(edges[:-1], cnt, bottom=bot, width=wdt, align='edge', color=GREY, edgecolor='white', linewidth=.4, label='not attributed (%d)' % (lab == 0).sum())
    top = max((bot + cnt).max(), 1); A.set_ylim(0, top*(1.12 + .13*len(a.systems)))
    for s in a.systems:
        yy = top*(1.06 + .13*(s.index - 1)); col = COLOURS[(s.index - 1) % 4]
        for L in np.exp(log_lines(cfg.lineset)):
            v = s.named*L
            if v < np.exp(y.min())*.97 or v > np.exp(y.max())*1.03: continue
            A.plot([v, v], [yy, yy + top*.05], color=col, lw=1.1); t = _label(L)
            if t: A.text(v, yy + top*.065, t, color=col, fontsize=7, ha='center', va='bottom')
    A.set_xscale('log'); A.set_ylabel('objects per %d %% bin' % round(100*tau), color=INK)
    nxt = ('next step p %.3f at %.4g' % (a.stopped['p'], a.stopped['unit'])) if a.stopped else 'too few objects left for a further step'
    A.set_title(title or '%s (n %d): %d system%s read; %s' % (a.name or 'record', len(y), len(a.systems), '' if len(a.systems) == 1 else 's', nxt), fontsize=10, color=INK, loc='left')
    A.legend(fontsize=8, loc='upper center', bbox_to_anchor=(.5, -.13 if truth is None else -.02), ncol=len(a.systems) + 1, frameon=False)
    if truth is not None:
        Bx = axs[1]; bot = np.zeros(nb); truth = np.asarray(truth)
        for i, g in enumerate(dict.fromkeys(truth)):
            c2 = np.bincount(bi[truth == g], minlength=nb); Bx.bar(edges[:-1], c2, bottom=bot, width=wdt, align='edge', color=TRUTH[i % 4], edgecolor='white', linewidth=.4, label=str(g)); bot += c2
        Bx.set_ylabel('objects per %d %% bin' % round(100*tau), color=INK); Bx.set_title('the known source of each object', fontsize=10, color=INK, loc='left'); Bx.legend(fontsize=8, frameon=False)
    for X in axs:
        for sp in ('top', 'right'): X.spines[sp].set_visible(False)
    axs[-1].set_xlim(np.exp(y.min())*.85, np.exp(y.max())*1.2); axs[-1].set_xlabel('mass (log scale)', color=INK)
    fig.tight_layout(); return fig
