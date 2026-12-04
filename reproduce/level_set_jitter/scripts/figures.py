"""THE FIGURES OF THE NULL PAPER (its own, not the JAS paper's), computed with the package's own sampler.

  null_tree.pdf     a toy record in 2 % bins with its level-set tree (held and free nodes), and three copies drawn by the kernel, all on one count scale
  null_freeze.pdf   pattern jitter's movable patterns and level-set jitter's fibre (bits) against the number of objects, five families
                    (from ../results/fibre_curve.json, written by fibre.py)
  null_ur.pdf       the Ur weights: the record's density and 60 of its 1999 copies as rows of a raster, with the shekel's lines; the share
                    of the weights within 2 % of a shekel line, the record against its 1999 copies (blind: objects spread evenly in their
                    bins; -> ../results/ur_figure.json)

-> ../paper/figures/.   usage: python figures.py
"""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, '..', 'results')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.ndimage import gaussian_filter1d
from symmetros import Config, data, inference, null, profile
from symmetros.inference import seed_of
from symmetros.lines import log_lines

OUT = os.path.join(HERE, '..', 'output', 'figures')
INK, INK2, MUTED, RULE = '#1f1f1d', '#52514e', '#8a8984', '#dedcd7'
HELD, FREE, FILL = '#52514e', '#0f7b8a', '#cfe8eb'
plt.rcParams.update({'font.size': 7.5, 'font.family': 'DejaVu Sans', 'axes.edgecolor': MUTED, 'axes.linewidth': .6,
                     'axes.labelcolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2, 'axes.spines.top': False,
                     'axes.spines.right': False, 'legend.frameon': False, 'legend.fontsize': 7})
W = 6.6

# a toy record: counts per 2 % bin (a nested concentration with a shoulder, a second pile, a small pile, scattered singles)
TOY = {0: 1, 5: 1, 9: 1, 10: 2, 11: 4, 12: 6, 13: 3, 14: 3, 15: 1, 22: 1, 26: 1, 29: 2, 30: 3, 31: 5, 32: 2, 33: 1,
       40: 1, 42: 2, 43: 1, 49: 1, 55: 1}
NB = 56


def step(ax, cnt, **kw):
    x = np.repeat(np.arange(len(cnt) + 1), 2)[1:-1]; y = np.repeat(cnt, 2)
    ax.plot(x, y, drawstyle='default', **kw)


def fig_tree():
    cfg = Config(); tau = cfg.tau
    rng = np.random.default_rng(11); y = np.concatenate([(b + rng.random(k))*tau for b, k in TOY.items()])
    cnt = np.bincount(np.floor(y/tau).astype(int), minlength=NB); T = null.rigidify(null.tree(cnt), cfg.rigid_above)   # the declared held set
    K = 3; C, _ = null.sample_from(y, 0.0, NB, 4, 20261113, cfg)
    top = cnt.max(); ytop, ctop = top + 2.2, top + .4             # one count scale in every panel: heights proportional to the y ranges
    fig = plt.figure(figsize=(W, 2.45)); gs = fig.add_gridspec(K + 1, 1, height_ratios=[ytop] + [ctop]*K, hspace=.18)
    a = fig.add_subplot(gs[0])
    a.bar(np.arange(NB) + .5, cnt, width=1, color=RULE, edgecolor='white', lw=.5, zorder=1)
    kp, kd = T['kptr'], T['kids']; G = cfg.grid_cell*np.log(2.0)/tau
    for c in np.arange(0, NB + G, G): a.axvline(c, color=MUTED, lw=.5, ls=(0, (3, 3)), zorder=0)
    for v in range(1, len(T['a'])):                        # every level set as a segment at its height, joined to its parent
        a0, b0 = T['a'][v], T['b'][v] + 1; h = depth(T, v)
        col = HELD if T['held'][v] else FREE
        a.plot([a0 + .08, b0 - .08], [h - .5, h - .5], color=col, lw=1.6, solid_capstyle='butt', zorder=3)
        par = parent(T, v)
        if par > 0: a.plot([(a0 + b0)/2]*2, [h - .5, h - 1.5], color=col, lw=.6, zorder=2)
    a.plot([], [], color=FREE, lw=1.6, label='free level set (moves)'); a.plot([], [], color=HELD, lw=1.6, label='held level set (stays)')
    a.legend(loc='upper right', ncol=2, handlelength=1.5)
    a.set_xlim(0, NB); a.set_ylim(0, ytop); a.set_xticks([]); a.set_yticks([0, 3, 6]); a.set_ylabel('record')
    for k in range(K):
        b = fig.add_subplot(gs[k + 1]); ck = np.bincount(np.clip(np.floor(C[k]/tau).astype(int), 0, NB - 1), minlength=NB)
        b.bar(np.arange(NB) + .5, ck, width=1, color=FILL, edgecolor=FREE, lw=.5, zorder=2)
        step(b, cnt, color=MUTED, lw=.6, ls=(0, (2, 1.5)), zorder=3)
        b.set_xlim(0, NB); b.set_ylim(0, ctop); b.set_yticks([0, 3, 6]); b.set_ylabel('copy %d' % (k + 1))
        if k < K - 1: b.set_xticks([])
        else: b.set_xlabel('position (2 % bins)')
    fig.align_ylabels()
    fig.savefig(os.path.join(OUT, 'null_tree.pdf'), bbox_inches='tight', metadata={'CreationDate': None}); plt.close(fig)


FAMILY_NAMES = {'flat_std': 'flat', 'NL:smooth': 'dense, smooth', 'NL:piles': 'dense, piles', 'L1': 'flat with a lattice',
                'D:humps:0:0.02': 'humps on a flat background'}
FAMILY_STYLE = {'flat_std': (INK, 'o'), 'NL:smooth': (FREE, 's'), 'NL:piles': ('#5fb3bf', 'D'), 'L1': (MUTED, '^'),
                'D:humps:0:0.02': (INK2, 'v')}


def fig_freeze():
    import json
    R = json.load(open(os.path.join(HERE, '..', 'results', 'fibre_curve.json')))
    fams = list(FAMILY_NAMES); sizes = sorted({int(k.split('@')[1]) for k in R})
    fig, axs = plt.subplots(1, 2, figsize=(W, 2.6)); fig.subplots_adjust(wspace=.3, left=.08, right=.98, bottom=.27, top=.9)
    for f in fams:
        col, mk = FAMILY_STYLE[f]
        pj = [R[f'{f}@{n}']['pj_movable_median'] for n in sizes]; ls = [R[f'{f}@{n}']['lsj_bits_median'] for n in sizes]
        axs[0].plot(sizes, pj, color=col, marker=mk, ms=3.5, lw=1.2, label=FAMILY_NAMES[f])
        axs[1].plot(sizes, ls, color=col, marker=mk, ms=3.5, lw=1.2, label=FAMILY_NAMES[f])
    for ax, t, yl in [(axs[0], 'pattern jitter', 'movable patterns (median)'), (axs[1], 'level-set jitter', 'fibre size, bits (median)')]:
        ax.set_xscale('log'); ax.set_xlabel('objects'); ax.set_ylabel(yl); ax.set_title(t, fontsize=8, color=INK, loc='left')
        ax.set_ylim(bottom=0); ax.grid(axis='y', color=RULE, lw=.5)
    h, l = axs[0].get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=5, fontsize=6.5, bbox_to_anchor=(.5, -.06), handlelength=1.6, columnspacing=1.2)
    fig.savefig(os.path.join(OUT, 'null_freeze.pdf'), bbox_inches='tight', metadata={'CreationDate': None}); plt.close(fig)


def parent(T, v):
    for u in range(len(T['a'])):
        if v in T['kids'][T['kptr'][u]:T['kptr'][u + 1]]: return u
    return -1


def depth(T, v):
    d = 0
    while v > 0: v = parent(T, v); d += 1
    return d


def fig_ur(B=1999, unit=8.30, lo=3.5, hi=140.0):
    cfg = Config(); x = data.load('ur'); y, C, _ = inference.draw(x, cfg, B, seed_of('ur', 0))
    Y = profile.even(np.vstack([y[None], C]), cfg.tau, float(y.min()) - cfg.anchor*cfg.tau)     # blind: every row's objects spread evenly in their bins
    st = np.log(1.0025); edges = np.arange(np.log(lo), np.log(hi) + st, st); sg = np.log(1.02)/st
    D = np.array([gaussian_filter1d(np.histogram(r, edges)[0].astype(float), sg) for r in Y])*(np.log(1.02)/st)
    lines = np.log(unit) + log_lines('core'); lines = lines[(lines > np.log(lo)) & (lines < np.log(hi))]
    allL = np.log(unit) + log_lines('core')
    share = np.array([np.mean(np.min(np.abs(r[:, None] - allL[None, :]), 1) < np.log(1.02)) for r in Y])
    cmap = LinearSegmentedColormap.from_list('t', ['#ffffff', '#9fd0d6', FREE, '#073d45'])
    fig = plt.figure(figsize=(W, 1.6)); gs = fig.add_gridspec(2, 2, width_ratios=[3.2, 1], height_ratios=[.55, 1.6], hspace=.08, wspace=.12)
    mid = .5*(edges[1:] + edges[:-1])
    # (a) the record's density, with the shekel's lines; (b) 60 of its copies as rows of a raster on the same axis
    a = fig.add_subplot(gs[0, 0]); a.fill_between(mid, D[0], color=FREE, lw=0); a.set_xlim(np.log(lo), np.log(hi)); a.set_ylim(0, D[0].max()*1.15)
    for l in lines: a.axvline(l, color=INK, lw=.5, alpha=.35, zorder=0)
    a.tick_params(axis='x', bottom=False, labelbottom=False); a.set_yticks([]); a.spines['left'].set_visible(False); a.spines['bottom'].set_color(RULE)
    a.text(np.log(lo), D[0].max()*1.1, 'record', fontsize=7, color=INK2, va='top')
    r = fig.add_subplot(gs[1, 0], sharex=a)
    r.imshow(D[1:61], aspect='auto', cmap=cmap, extent=(np.log(lo), np.log(hi), 60, 0), interpolation='nearest', vmin=0,
             vmax=np.quantile(D[0], .995))
    for l in lines: r.axvline(l, color=INK, lw=.5, alpha=.35)
    r.set_yticks([0.5, 59.5]); r.set_yticklabels(['copy 1', 'copy 60'], fontsize=6.5); r.tick_params(axis='y', length=0)
    tk = [5, 10, 20, 50, 100]; r.set_xticks(np.log(tk)); r.set_xticklabels([str(t) for t in tk]); r.set_xlabel('mass (g)')
    for sp in ('left', 'bottom'): r.spines[sp].set_visible(False)
    # (c) the share of objects within 2 % of a line of the shekel, record vs all copies (at the shekel: no search over units)
    b = fig.add_subplot(gs[:, 1])
    b.hist(share[1:], bins=np.linspace(share.min() - .01, share.max() + .01, 30), color=RULE, edgecolor='white', lw=.4)
    b.axvline(share[0], color=FREE, lw=1.4); b.text(share[0], b.get_ylim()[1], 'record ', color=FREE, fontsize=7, va='top', ha='right')
    b.set_yticks([]); b.spines['left'].set_visible(False); b.set_xlabel('share within 2 % of a line')
    fig.savefig(os.path.join(OUT, 'null_ur.pdf'), bbox_inches='tight', metadata={'CreationDate': None}); plt.close(fig)
    r = dict(record=float(share[0]), copies_mean=float(share[1:].mean()), copies_max=float(share[1:].max()), copies=B,
             rank_p=float((1 + np.sum(share[1:] >= share[0]))/(B + 1)), unit=unit, tolerance=0.02)
    import json; json.dump(r, open(os.path.join(RES, 'ur_figure.json'), 'w'), indent=1); print('Ur share', r)


if __name__ == '__main__':
    import sys as _s
    which = _s.argv[1:] or ['tree', 'ur', 'freeze']
    for w in which: dict(tree=fig_tree, ur=fig_ur, freeze=fig_freeze)[w]()
