"""THE PAPER'S FIGURES (paper v25 and its supplement), one visual language.  Every panel is its own PDF, cut by the figure's grid;
the LaTeX sets the panels as subfigures (layout in figures/panel_layout.json).

    python3 40_paper_figures.py                  every figure
    python3 40_paper_figures.py fig4 appendix    the ones named: fig1 records fig3 fig4 fig5 fig6 appendix families

Rules, held by the helpers below:
  colour   blue = objects of the first unit system; orange = a further system; grey = every other object.  The tests of fig6 have
           their own colours: this test black, Kendall violet, the jitter test green, uniform samples (after Broadbent) yellow, kernel replicas (after Pakkanen) pink.
  mass     log axis, ticks at 1-2-5 steps.
  records  one dot per object, piled where masses fall in the same 2 % bin; a density instead where a pile holds more than 25 objects.
  lattice  ticks above the panel and faint lines through it, in the system's colour, the main denominations labelled: the lines of
           the unit NAMED for the system (as symmetros.plotting does).

name      files                in the paper                    reads (results/)
fig1      fig1_a-d.pdf         the quantogram tests            baselines, read, surrogates (the surrogate's readings at 1999: computed here)
records   records_a-d.pdf      four records                    the records (the documented unit: declared.UNITS; its series: 07_levels.REGION)
fig3      fig3_a-c.pdf         the null hypothesis             (computed here: a toy record, one copy, three more as histograms)
fig4      fig4_a-d.pdf         the record against its copies   read (checked against the reading computed here, 1999 copies)
fig5      fig5_a-b, _legend    the constructed mixture         read (checked against the reading computed here: 1999 copies for the
                                                               first system and for the further step, as in 01_read: slow)
fig6      fig6_a, fig6_b,      every cell of the simulation    level, dense, power_families, copy_level (each also _pattern_jitter),
          figS_copylevel,      study: the level and power      baselines; every record as drawn: panel (a) the level of each test on
          figS_power_full      grids (Fig. 5, Figs. S3-S4)     every level record it has read (03_level, 31_dense), panel (b) power
                                                               with one planted system (33_power_families: simulate.with_system),
                                                               grey where the same test's level cell in (a) is above the bound;
                                                               figS_copylevel: the level on records replaced by a copy (13_copy_level,
                                                               'k:'); figS_power_full: the full power grid (Fig. S4)
leads     fig7_a-c             the three records read in parts leads (26_leads)
appendix  appA_<record>.pdf    every record, dissected         read (checked against the first system computed here)
families  famS_<family>.pdf    the simulated families          (computed here: record number FIRST of each family, the level families
                                                               and the power families 'S:<family>:0.2:0.01' with their system)
A figure whose result is missing is not drawn (a warning); the copies are 1999 for the records, 199 for the simulated records.
-> ../output/figures/"""
from _common import *
import json, zlib, argparse, importlib
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from symmetros.naming import runs as naming_runs
from symmetros import surrogates, baselines as bl, null, profile, inference, lines, pinned, precision, width as width_mod
from symmetros.lines import log_lines

_HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(_HERE, '..', 'output', 'figures')
os.environ.setdefault('SOURCE_DATE_EPOCH', '0')                       # no creation date in the PDFs: the same figure, the same bytes
INK, INK2, MUTED, RULE, SHADE = '#1f1f1d', '#52514e', '#8a8984', '#dedcd7', '#f1f0ec'
SYS1, SYS2, OTHER = '#2a78d6', '#eb6834', '#b4b3ad'
T_OURS, T_KENDALL, T_CQA = '#1f1f1d', '#6250d6', '#1baf7a'
T_BROADBENT, T_PAKKANEN = '#eda100', '#e87ba4'
T_PJ = '#2a78d6'
NOTPOWER = '#e3e1dc'                     # a power cell where the test does not hold its level on that background: grey, its number in italics
W, STRIP_H, CHART_H = 7.2, .85, 1.35
DOT, STEP = 11, 1.0
CFG = Config()                                      # the declared form
B, B_FURTHER = 1999, 1999                           # the copies of 01_read (first system, further step)
LINES = np.exp(log_lines(CFG.lineset))
NAMES = {1: '1', 2: '2', 3: '3', 5: '5', 10: '10', 20: '20', 30: '30', 60: '60', .5: '½', 1/3: '⅓'}
AXIS = {'g': 'mass (g)', 'cm': 'length (cm)', '0.1 ft': 'diameter (0.1 ft)', 'grains': 'mass (grains)'}
plt.rcParams.update({'font.size': 7.5, 'font.family': 'DejaVu Sans', 'axes.edgecolor': MUTED, 'axes.linewidth': .6, 'axes.labelcolor': INK2,
                     'xtick.color': INK2, 'ytick.color': INK2, 'xtick.major.width': .6, 'ytick.major.width': .6, 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.titlesize': 8, 'axes.titlelocation': 'left', 'axes.titlepad': 13, 'legend.frameon': False,
                     'legend.fontsize': 7})
LAYOUT = {}


class Missing(Exception):
    """a result a figure cannot do without: the figure is not drawn"""


def need(name):
    rows = studies.load(name)
    if rows is None: raise Missing('results/%s.json is missing' % name)
    return rows


def READ(): return {r['job'][0]: r for r in need('read') if r['job'][1] == 0}       # the readings of 01_read (the declared seed)


def agrees(name, steps, R, upto=None):
    """the steps computed here against the reading of 01_read (results/read.json): p, unit, named unit and objects of every step"""
    ok = True
    for k, (s, r) in enumerate(zip(steps, R[name]['steps'][:upto])):
        same = abs(s['p'] - r['p']) < 1e-9 and abs(s['unit']/r['unit'] - 1) < 1e-9 and len(s['held']) == r['objects'] and (s['named'] is None) == (r['named'] is None)
        if not same: ok = False; print('  %s, step %d: computed here p %.3f unit %.5g objects %d; results/read.json p %.3f unit %.5g objects %d' % (name, k + 1, s['p'], s['unit'], len(s['held']), r['p'], r['unit'], r['objects']))
    return ok


def save_panels(fig, rows, legend=None, legend_name=None, key=None, own=False):
    """every panel (a group of axes) as its own PDF, cut by the figure's own grid: a panel's crop spans its axes' horizontal extent plus a
    margin common to the whole figure (the largest overhang of any panel's labels), so that panels in one column have equal widths and
    rows reassemble the figure's geometry; vertically the crop is the panel's tight box.  rows: [[(name, [axes]), ...], ...].  The
    layout (rows of names and widths in inches) is kept for the LaTeX subfigures."""
    from matplotlib.transforms import Bbox
    fig.canvas.draw(); r = fig.canvas.get_renderer(); inv = fig.dpi_scale_trans.inverted(); fw, fh = fig.get_size_inches()
    tight = {}; pos = {}
    for row in rows:
        for name, axes in row:
            tight[name] = Bbox.union([a.get_tightbbox(r) for a in axes]).transformed(inv)
            p0 = Bbox.union([a.get_position() for a in axes]); pos[name] = (p0.x0*fw, p0.x1*fw)
    L = max(pos[n][0] - tight[n].x0 for n in tight) + .3; R = max(tight[n].x1 - pos[n][1] for n in tight) + .1
    lay = []
    for row in rows:
        lr = []
        for name, axes in row:
            bb = Bbox.from_extents(pos[name][0] - L, tight[name].y0 - .05, pos[name][1] + R, tight[name].y1 + .05)
            if own: bb = Bbox.from_extents(tight[name].x0 - .05, tight[name].y0 - .05, tight[name].x1 + .05, tight[name].y1 + .05)
            fig.savefig(os.path.join(OUT, name), bbox_inches=bb); lr.append((name, round(bb.width, 3)))
        lay.append(lr)
    plt.close(fig)
    if legend is not None:                       # a legend is its own figure (handles), never cut from the panels' figure
        lf = plt.figure(figsize=(W, .3)); lf.legend(handles=legend, loc='center', ncol=len(legend))
        lf.canvas.draw(); bb = lf.legends[0].get_window_extent(lf.canvas.get_renderer()).transformed(lf.dpi_scale_trans.inverted()).padded(.04)
        lf.savefig(os.path.join(OUT, legend_name), bbox_inches=bb); plt.close(lf)
        lay.append([(legend_name, round(bb.width, 3), 'legend')])
    if key: LAYOUT[key] = lay


def mass_axis(ax, lo, hi, label='mass (g)'):
    ax.set_xscale('log'); ax.set_xlim(lo, hi); ax.minorticks_off()
    t = [v for v in (.1, .2, .5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000) if lo <= v <= hi]
    ax.set_xticks(t); ax.set_xticklabels(['%g' % v for v in t])
    if label: ax.set_xlabel(label)


def strip(ax, x, col, marker='o', base=None, order=None, binw=1.02):
    """dots piled per 2 % bin, each pile a vertical column at the bin's centre; col and marker may be per-object lists; order (per
    object, optional) stacks lower values first within a pile, so that objects attributed to a system (order 1, 2) sit on top of the
    rest (order 0); binw: the width of a column (2 %; wider where the axis spans so many octaves that 2 % columns would overlap);
    returns the highest pile"""
    x = np.asarray(x, float); n = len(x); col = col if isinstance(col, (list, np.ndarray)) else [col]*n
    marker = marker if isinstance(marker, (list, np.ndarray)) else [marker]*n
    b = np.floor(np.log(x)/np.log(binw)).astype(int); seen = dict(base or {}); ys = np.zeros(n)
    for i in (np.argsort(x) if order is None else np.lexsort((x, np.asarray(order)))): k = seen.get(b[i], 0); ys[i] = k*STEP; seen[b[i]] = k + 1
    xc = np.exp((b + .5)*np.log(binw))                    # each pile drawn as a vertical column at the centre of its bin
    for m in set(marker):
        sel = np.array([mm == m for mm in marker])
        ax.scatter(xc[sel], ys[sel], s=DOT, marker=m, c=[c for c, s in zip(col, sel) if s], edgecolor='white', linewidth=.35, zorder=3)
    ax.set_yticks([]); ax.spines['left'].set_visible(False); return int(ys.max()) + 1 if n else 1


def lattice(ax, u, lo, hi, labels=True, col=None, row=0, line_set=None, names=None):
    """THE lattice style of the paper: faint lines of the system's colour through the data, short ticks above the panel (one row per
    system), the main denominations labelled above the first row"""
    col = col or SYS1; L_ = LINES if line_set is None else np.asarray(line_set, float); names = names or NAMES
    for L in L_:
        v = u*L
        if lo <= v <= hi:
            ax.axvline(v, color=col, lw=.5, alpha=.25, zorder=1)
            ax.plot([v, v], [1.03 + .13*row, 1.11 + .13*row], transform=ax.get_xaxis_transform(), color=col, lw=.9, zorder=3, clip_on=False)
            t = next((q for k, q in names.items() if abs(np.log(L/k)) < 1e-6), None)
            if t and labels and row == 0: ax.text(v, 1.13, t, transform=ax.get_xaxis_transform(), color=col, fontsize=6.3, ha='center', va='bottom')


def save(fig, name): fig.savefig(os.path.join(OUT, name), bbox_inches='tight'); plt.close(fig)


PILE_MAX = 25            # THE record style: a record whose largest 2 % pile holds more objects is drawn as a density, the others as dots


def largest_pile(x): return int(np.bincount(np.floor(np.log(x)/np.log(1.02)).astype(int) - int(np.floor(np.log(np.min(x))/np.log(1.02)))).max())


def lattice_ticks(a, systems_, lo, hi):
    for k, (u, col) in enumerate(systems_): lattice(a, u, lo, hi, labels=(k == 0), col=col, row=k)


def on_lines(x, cfg=None):
    """the objects ON THE LINES OF THE SYSTEM READ, for the figures: every object within the reading's tolerance (half its window) of a
    line of the named unit's lattice (the named unit times the lines of the set), whole piles included.  The reading is the package's
    (systems.selection: unit found, named, tolerance).  Returns 0/1 per object (0 everywhere when nothing is read)"""
    cfg = cfg or CFG; x = np.asarray(x, float); o = np.argsort(x); y = np.log(x[o]); lo = float(y[0]); tau = cfg.tau
    nb = int(np.floor((y[-1] - lo)/tau)) + 1; b = pinned.bins_of(y, lo, nb, tau); cnt = np.bincount(b, minlength=nb); T0 = pinned.tree(cnt)
    prec = max(float(width_mod.written(x)), tau/precision.FINE); key, th = systems.selection(y, T0['a'], T0['b'] - T0['a'], T0['h'], lo, nb, prec, cfg)
    out = np.zeros(len(y), int)
    if key is None: return out
    L = np.log(th['named']) + log_lines(cfg.lineset); d = np.min(np.abs(y[:, None] - L[None, :]), axis=1)
    out[o] = (d <= th['half']).astype(int); return out


def piles_on_lines(x, named=None, width=None, cfg=None):
    """the objects of the piles the first reading claims, for the figures: exactly the further step's selection (systems.selection: the
    claiming rule on the shared lines); of every claimed pile (the level sets above the local expectation through its tallest bin), in
    every bin the excess over the local expectation (the objects nearest the line), so that the colour marks the tops of the piles and
    the record's own density stays beneath.  named, width: unused (the reading is the package's).  Returns 0/1 per object."""
    cfg = cfg or CFG; x = np.asarray(x, float); o = np.argsort(x); y = np.log(x[o]); lo = float(y[0]); tau = cfg.tau
    nb = int(np.floor((y[-1] - lo)/tau)) + 1; b = pinned.bins_of(y, lo, nb, tau); cnt = np.bincount(b, minlength=nb); T0 = pinned.tree(cnt)
    prec = max(float(width_mod.written(x)), tau/precision.FINE); key, th = systems.selection(y, T0['a'], T0['b'] - T0['a'], T0['h'], lo, nb, prec, cfg)
    lab = np.zeros(len(y), int)
    if key is None: return lab
    e = systems.expectation(cnt.astype(float), nb, cfg); L = systems.lattice(th['u'], th['named'], cfg); d = np.min(np.abs(y[:, None] - L[None, :]), axis=1)
    mark = np.zeros(nb, bool)
    for h, s0, t0 in naming_runs(cnt):
        pk = s0 + int(np.argmax(cnt[s0:t0]))
        if h > e[pk] and pk in set(np.asarray(th['peaks']).tolist()): mark[s0:t0] = True
    for k in np.flatnonzero(mark):
        i = np.flatnonzero(b == k); m = int(max(0, len(i) - int(round(e[k])))); lab[i[np.argsort(d[i])[:m]]] = 1
    out = np.zeros(len(y), int); out[o] = lab; return out


def dissect_row(a, xx, lab, systems_, lo, hi, ticks=True, label_x=True, xlabel='mass (g)'):
    """one ridgeline row of a dissected record: stacked densities of the objects of each system and of the rest (2 % smoothing, square-root
    of the total; the rest at the bottom, the systems' objects stacked on top), one tick per object coloured by its system, the systems' lattices as ticks above"""
    grid = np.linspace(np.log(lo), np.log(hi), 1600); bw = np.log(1.02); lx = np.log(xx)
    dens = [np.exp(-.5*((grid[:, None] - lx[lab == g][None, :])/bw)**2).sum(1) for g in (0, 2, 1)]     # the rest below, the systems on top
    tot = sum(dens); sc = np.sqrt(tot.max()); scale = np.where(tot > 0, np.sqrt(tot)/np.maximum(tot, 1e-12), 0)/sc
    base = np.zeros_like(grid); cols = {1: SYS1, 2: SYS2, 0: '#c9c7c1'}
    if (lab == 1).any() and not (lab == 2).any():
        # one system: the record's curve, and in the piles on the lines the part of it above the record's local density (the mean over
        # half an octave, the statistic's expectation) in the system's colour
        r = int(round(np.log(2)/4/(grid[1] - grid[0]))); bg = np.convolve(np.r_[np.full(r, tot[0]), tot, np.full(r, tot[-1])], np.ones(2*r + 1)/(2*r + 1), 'valid')
        on = np.zeros(len(grid), bool)
        for v in lx[lab == 1]: on |= np.abs(grid - v) <= np.log(1.02)
        T = tot*scale; Bg = np.minimum(bg, tot)*np.where(bg > 0, np.sqrt(np.maximum(tot, 1e-12))/np.maximum(tot, 1e-12), 0)/sc
        a.fill_between(np.exp(grid), 0, T, color=cols[0], lw=0, zorder=2)
        a.fill_between(np.exp(grid), np.minimum(Bg, T), T, where=on & (T > Bg), color=SYS1, lw=0, zorder=2.5, interpolate=True); base = T
    else:
        for g, d in zip((0, 2, 1), dens):
            a.fill_between(np.exp(grid), base, base + d*scale, color=cols[g], lw=0, zorder=2); base = base + d*scale
    a.plot(np.exp(grid), base, color=INK2, lw=.6, zorder=3)
    for g in (0, 1, 2):
        sel = lab == g; a.plot(xx[sel], np.full(sel.sum(), -.08), '|', color=cols[g] if g else INK2, ms=3.5, mew=.5, zorder=3, clip_on=False)
    if ticks: lattice_ticks(a, systems_, lo, hi)
    a.set_ylim(-.14, 1.02); a.set_yticks([]); a.spines['left'].set_visible(False); mass_axis(a, lo, hi, xlabel if label_x else None)
    if not label_x: a.set_xticklabels([])


def record_row(a, x, lab, systems_, lo, hi, xlabel='mass (g)', label_x=True, density=None):
    """one record, dissected: dots coloured by system (or stacked densities if a pile exceeds PILE_MAX), the systems' lattices above"""
    keep = (x >= lo) & (x <= hi)
    if (largest_pile(x) > PILE_MAX) if density is None else density: dissect_row(a, x[keep], lab[keep], systems_, lo, hi, label_x=label_x, xlabel=xlabel); return 'density'
    lattice_ticks(a, systems_, lo, hi)
    top = strip(a, x[keep], [(OTHER, SYS1, SYS2)[l] for l in lab[keep]], 'o', order=lab[keep]); a.set_ylim(-.8, max(top, 6) + .4)
    mass_axis(a, lo, hi, xlabel if label_x else None)
    if not label_x: a.set_xticklabels([])
    return 'dots'


# ------------------------------------------------------------------------------------------------------------------------------ fig 1
def quantogram(ax, x):
    Q = bl.practice_grid('g'); xa = bl.analysed(x); ph = bl.phi(xa, Q); rng = np.random.default_rng(1)
    T = np.array([bl.phi(xa*(1 + rng.uniform(-.15, .15, len(xa))), Q).max() for _ in range(199)]); thr = np.quantile(T, .95); j = int(np.argmax(ph))
    ax.axhline(thr, color=INK2, lw=.7, ls=(0, (3, 2)), zorder=1); ax.plot(Q, ph, color=INK, lw=.9, zorder=2)
    ax.scatter([Q[j]], [ph[j]], s=22, color=INK, zorder=4, edgecolor='white', linewidth=.6)
    ax.annotate('%.1f g' % Q[j], (Q[j], ph[j]), xytext=(6, 0), textcoords='offset points', fontsize=7, color=INK, va='center')
    ax.text(29.8, thr, 'jitter test, 5 %', color=INK2, fontsize=6.3, ha='right', va='bottom', zorder=5,
            bbox=dict(boxstyle='square,pad=.1', fc='white', ec='none'))
    ax.set_xlim(2, 24); ax.set_xlabel('trial quantum q (g)'); ax.set_ylabel(r'quantogram $\phi(q)$'); return Q[j], ph


def fig1():
    """the Ur weights and one of their hump surrogates (10_surrogates: the record's own clusters at random places, no lattice) under the
    cosine quantogram.  The record's p-values: results/baselines.json (Kendall's test and the jitter test on 7-200 g, 1999 iterations)
    and results/read.json.  The surrogate shown: the first, by number, typical of all three tests in results/surrogates.json (both
    quantogram tests reject it, this test does not); its three p-values are computed here at 1999 iterations, as the record's are (the
    study's own, at 199, are printed beside them)"""
    S = [r for r in need('surrogates') if r['job'][:2] == ['humps', 'ur'] and 'kendall' in r]
    if not S: raise Missing("results/surrogates.json holds no hump surrogate of Ur read by the quantogram tests")
    print("fig1: Ur's hump surrogates (%d): rejected by Kendall's test %d, by the jitter test %d, by this test %d" % (
        len(S), sum(r['kendall'] <= .05 for r in S), sum(r['cqa'] <= .05 for r in S), sum(r['p'] <= .05 for r in S)))
    s0 = min((r for r in S if r['kendall'] <= .05 and r['cqa'] <= .05 and r['p'] > .05), key=lambda r: r['job'][2]); k0 = s0['job'][2]
    rb = next(r for r in need('baselines') if r['job'][:2] == ['real', 'ur']); rec = dict(kendall=rb['kendall']['p'], cqa=rb['cqa']['p'], ours=READ()['ur']['steps'][0]['p'])
    x = data.load('ur'); y, C, info = inference.draw(x, CFG, 1, seed_of('ur', 0)); rng = np.random.default_rng(zlib.crc32(('SURF/humps/ur/%d' % k0).encode()))
    z = surrogates.humps(y, rng); xs = np.exp(z); Cz, info = null.copies(z, CFG, B, rng); xa = bl.analysed(xs); Q = bl.practice_grid('g')
    sur = dict(kendall=bl.kendall(xa, Q, B, 1)['p'], cqa=bl.cqa(xa, Q, B, 1)['p'], ours=inference.score(np.vstack([z[None], Cz]), CFG)[0])
    print('fig1: the record', rec, '; surrogate %d' % k0, sur, '; in results/surrogates.json (199 iterations)', dict(kendall=s0['kendall'], cqa=s0['cqa'], ours=s0['p']))
    fig = plt.figure(figsize=(W*1.17, 1.05 + CHART_H + 1.2)); gs = fig.add_gridspec(2, 2, height_ratios=[1.05, CHART_H], hspace=.75, wspace=.4)
    lo, hi = 1, 500; qa, strips_ = [], []
    for k, (v, col, rr) in enumerate(((x, SYS1, rec), (xs, OTHER, sur))):
        c = fig.add_subplot(gs[1, k]); q, ph = quantogram(c, v); qa.append((c, ph, rr)); a = fig.add_subplot(gs[0, k])
        a.axvspan(lo, 7, color=SHADE, lw=0, zorder=0); a.axvspan(200, hi, color=SHADE, lw=0, zorder=0)
        for m in range(1, 200):
            if 7 <= m*q <= 200: a.plot([m*q, m*q], [1.02, 1.09], transform=a.get_xaxis_transform(), color=INK, lw=.55, alpha=.8, clip_on=False)
        strips_.append((a, strip(a, v[(v > lo) & (v < hi)], col))); mass_axis(a, lo, hi)
    top = max(t for _, t in strips_)
    for a, _ in strips_: a.set_ylim(-.8, top + .5)
    ymin = min(ph.min() for _, ph, _ in qa); ymax = max(ph.max() for _, ph, _ in qa)
    for c, ph, rr in qa:
        c.set_ylim(ymin - .5, ymax + (ymax - ymin)*.42)
        for i, (nm, pv) in enumerate((('Kendall', rr['kendall']), ('jitter test', rr['cqa']), ('level-set jitter', rr['ours']))):
            c.text(.30 + .25*i, .965, nm, transform=c.transAxes, ha='center', va='top', fontsize=6.6, color=INK2)
            c.text(.30 + .25*i, .885, 'p = %s' % ptext(pv), transform=c.transAxes, ha='center', va='top', fontsize=6.6, color=INK)
    A_ = fig.axes; save_panels(fig, [[('fig1_a.pdf', [A_[1]]), ('fig1_b.pdf', [A_[3]])], [('fig1_c.pdf', [A_[0]]), ('fig1_d.pdf', [A_[2]])]], key='fig:intro')


# ---------------------------------------------------------------------------------------------------------------------- the records
_REGION = importlib.import_module('07_levels').REGION
_doc = lambda n: float(np.sqrt(declared.UNITS[n][0][0]*declared.UNITS[n][0][1]))       # the documented unit (the middle of its range, declared.UNITS)
VARIETY = [(n, _REGION[n][0], _doc(n)) for n in ('ur', 'harappa', 'inset_weights', 'europe')]     # (the record, its region's own line set, the documented unit)


def fig_records():
    """four published records on one mass axis, in the paper's record style (dots, or a density if a 2 % pile exceeds PILE_MAX), with the
    documented unit's lattice in its own system's denominations (lines.SETS)"""
    lo, hi = 1.0, 3000.0; kinds = {}
    for k, (name, ls, u) in enumerate(VARIETY):
        x = data.load(name)
        fig = plt.figure(figsize=(W*.955, .8)); a = fig.add_axes([.01, .33, .925, .5])
        kinds[name] = (record_row(a, x, np.zeros(len(x), int), [], lo, hi, 'mass (g)', label_x=(k == 3)), len(x))
        if ls: lattice(a, u, lo, hi, line_set=lines.SETS[ls], names={.5: '½', 1: '1', 2: '2', 10: '10', 100: '100'})
        a.text(1.0, .5, 'n = %d' % len(x), transform=a.transAxes, ha='left', va='center', fontsize=6.5, color=MUTED)
        save(fig, 'records_%s.pdf' % 'abcd'[k])
    print('records:', kinds, '; the lattices drawn:', [(n, ls, u) for n, ls, u in VARIETY])


# ------------------------------------------------------------------------------------------------------------------------------ fig 3
def runs(c):
    out = []
    for h in range(1, int(c.max()) + 1):
        i = 0
        while i < len(c):
            if c[i] >= h:
                j = i
                while j + 1 < len(c) and c[j + 1] >= h: j += 1
                out.append((h, i, j)); i = j + 1
            else: i += 1
    return out


TOY = {0: 1, 6: 1, 7: 1, 8: 3, 9: 2, 10: 5, 11: 4, 12: 1, 19: 1, 23: 1, 27: 2, 28: 1, 29: 3, 30: 2, 31: 1, 32: 1, 40: 1, 47: 1}
BRICK, BAND, GHOST = '#3987e5', '#e6eefa', '#52514e'


def bricks(ax, R, x_of, col=BRICK, fill=True, ls='-'):
    for h, s0, e in R:
        x0, x1 = x_of(s0), x_of(e + 1)
        if fill: ax.add_patch(plt.Rectangle((x0, h - 1 + .06), x1 - x0, .88, facecolor=col, edgecolor='white', lw=.8, zorder=3))
        else: ax.add_patch(plt.Rectangle((x0, h - 1 + .06), x1 - x0, .88, facecolor='none', edgecolor=GHOST, lw=.7, ls=ls, zorder=4))


def allowed(R, nb, G):
    """for the cell placement drawn (offset 0): every level set's extent of possible positions, sliding inside its parent, at least one bin
    from its neighbours (at their places in the record) and with its centre in its cell; the level sets touching an end stay put"""
    out = {}
    for h, s0, e in R:
        if s0 == 0 or e == nb - 1: out[(h, s0, e)] = (s0, e + 1); continue
        par = [(a, b) for hh, a, b in R if hh == h - 1 and a <= s0 and e <= b]; pa, pb = par[0] if par else (0, nb - 1)
        sib = [(a, b) for hh, a, b in R if hh == h and pa <= a and b <= pb and (a, b) != (s0, e)]
        lft = max([b + 2 for a, b in sib if b < s0], default=pa); rgt = min([a - 2 for a, b in sib if a > e], default=pb)
        w = e - s0 + 1; c = (s0 + e + 1)/2; cl = np.floor(c/G)*G; ch = cl + G
        ts = [t for t in range(lft, rgt - w + 2) if cl <= t + w/2 < ch]
        out[(h, s0, e)] = (min(ts), max(ts) + w) if ts else (s0, e + 1)
    return out


def fig3():
    """the null: a toy record's level sets as bricks with the range each may take (for the cell placement drawn), one copy drawn by the
    package's own moves (null.sample_from) over the record's outline"""
    tau = CFG.bin_width; G = CFG.grid_cell*np.log(2.0)/tau; nb = 48
    rng = np.random.default_rng(3); y = np.concatenate([(b + rng.random(k))*tau for b, k in TOY.items()])
    cnt = lambda v, lo, n: np.bincount(np.clip(np.floor((v - lo)/tau).astype(int), 0, n - 1), minlength=n)
    R0 = runs(cnt(y, 0.0, nb)); C, T = null.sample_from(y, 0.0, nb, 5, 20261112, CFG); AL = allowed(R0, nb, G)
    K = 3; top = max(h for h, _, _ in R0) + .4; xb = lambda b: b; c0 = cnt(y, 0.0, nb)
    fig = plt.figure(figsize=(W, .8 + .8 + .54*K + .9))
    g0 = fig.add_gridspec(3, 1, height_ratios=[.8, .8, .54*K], hspace=.7, left=.06, right=.98)
    axs = [fig.add_subplot(g0[0]), fig.add_subplot(g0[1])]; g2 = g0[2].subgridspec(K, 1, hspace=.25); hs = [fig.add_subplot(g2[k]) for k in range(K)]
    def frame(a, last=True):
        for c in np.arange(0, nb + G, G): a.axvline(c, color=MUTED, lw=.6, ls=(0, (3, 3)), zorder=0)
        a.set_xlim(-.5, nb + .5); a.set_xticks(np.arange(0, nb + 1, 8)); a.set_ylim(0, top); a.set_yticks([]); a.spines['left'].set_visible(False)
        if last: a.set_xlabel('position (2 % bins)')
        else: a.tick_params(axis='x', labelbottom=False)
    for a in axs: frame(a)
    piles = [(a, b) for hh, a, b in R0 if hh == 1 and c0[a:b + 1].max() > 1]
    for (h, s0, e), (l0, l1) in AL.items():
        if not any(a <= s0 and e <= b for a, b in piles): continue
        axs[0].add_patch(plt.Rectangle((l0, h - 1 + .06), l1 - l0, .88, facecolor=BAND, edgecolor='none', zorder=1))
    bricks(axs[0], R0, xb); axs[0].text(-.4, top*.92, 'the record', fontsize=6.6, color=INK2, va='top')
    bricks(axs[1], runs(cnt(C[0], 0.0, nb)), xb); bricks(axs[1], R0, xb, fill=False, ls=(0, (2, 1.5)))
    axs[1].text(-.4, top*.92, 'copy 1', fontsize=6.6, color=INK2, va='top')
    # (c) three more copies as histograms (the count of every bin), each over the record's outline, on the same count scale
    st = lambda v: np.r_[v, v[-1]]; xs = np.arange(nb + 1)
    for k, a in enumerate(hs):
        frame(a, last=(k == K - 1)); ck = cnt(C[k + 1], 0.0, nb)
        a.bar(np.arange(nb), ck, width=1, align='edge', color=BRICK, edgecolor='white', lw=.6, zorder=3)
        a.step(xs, st(c0), where='post', color=MUTED, lw=.55, ls=(0, (2, 1.5)), zorder=4)
        a.text(-.4, top*.92, 'copy %d' % (k + 2), fontsize=6.6, color=INK2, va='top')
    save_panels(fig, [[('fig3_a.pdf', [axs[0]])], [('fig3_b.pdf', [axs[1]])], [('fig3_c.pdf', hs)]], key='fig:null')


# ------------------------------------------------------------------------------------------------------------------------------ fig 4
def fig4():
    """the statistic on the Ur weights: (a) the record as its histogram in the bins of the null (its level sets), the objects within
    the reading's tolerance of a line in blue, and the lattice of the unit named; (b) 60 of its copies beneath it, one per row, the
    count of every bin as the shade, with the lattice's lines; (c) the integrated alignment
    profile over all trial units, the record against its copies (median, central 95 % at each unit, 95th percentile of the copies'
    maxima), the unit found marked; (d) the record's score (the units mixed) among the scores of its 1999 copies"""
    from scipy.ndimage import gaussian_filter1d
    name = 'ur'; x = data.load(name); seed = seed_of(name, 0); steps, y, rd = systems.sequence(x, CFG, B, seed, max_systems=1); s1 = steps[0]
    print('fig4: %s, n %d: p %.3f, unit %.4g, named %.4g, tolerance %.1f %%, %d objects; as results/read.json: %s' % (
        name, len(x), s1['p'], s1['unit'], s1['named'] or float('nan'), 100*s1['width'], len(s1['held']), agrees(name, steps, READ(), 1)))
    print('fig4: objects on the lines of the system read: %d of %d' % (int(on_lines(x).sum()), len(x)))
    y, C, info = inference.draw(x, CFG, B, seed); Y = np.vstack([y[None], C]); p, Z, uf = profile.score(Y, CFG); assert abs(p - s1['p']) < 1e-9
    M, qs = profile.profile(profile.even(Y, CFG.tau) if CFG.blind else Y, CFG); u = np.exp(qs); j = int(np.argmax(M[0])); uj = float(u[j]); un = s1['named'] or uj
    fig = plt.figure(figsize=(W, .7 + .8 + 1.1 + 1.45)); gs = fig.add_gridspec(3, 3, height_ratios=[.7, .8, 1.1], hspace=.8, wspace=.7)
    a = fig.add_subplot(gs[0, :]); lo, hi = 1, 1000; lattice(a, un, lo, hi)
    # the record as the null sees it: its histogram in the bins of the null (2 %, anchored at the lightest value), i.e. its level sets
    tau = CFG.bin_width; e = Y[0].min() + tau*np.arange(int(np.ceil((Y.max() - Y[0].min())/tau)) + 2); E = np.exp(e)
    cnt = np.array([np.histogram(r, e)[0] for r in Y]).astype(float)
    L = np.log(un) + log_lines(CFG.lineset)                    # the objects within the reading's tolerance of a line of the lattice
    xr = np.exp(Y[0]); att = on_lines(xr).astype(bool); cin = np.histogram(Y[0][att], e)[0].astype(float)
    a.bar(E[:-1], cnt[0] - cin, width=np.diff(E), align='edge', color=OTHER, lw=0, zorder=3)
    a.bar(E[:-1], cin, bottom=cnt[0] - cin, width=np.diff(E), align='edge', color=SYS1, lw=0, zorder=3)
    a.set_ylim(0, cnt[0].max()*1.08); a.set_yticks([]); a.spines['left'].set_visible(False); mass_axis(a, lo, hi, None); a.tick_params(axis='x', labelbottom=False)
    # (b) 60 of the copies beneath the record, one per row, the count of every bin of the null as the shade, on the same axis and bins,
    # with the lattice's lines: the copies keep the record's piles and move them off the lines
    from matplotlib.colors import LinearSegmentedColormap
    bb = fig.add_subplot(gs[1, :], sharex=a); RAST = 60
    cm = LinearSegmentedColormap.from_list('copies', ['#ffffff', '#b9d3f2', SYS1, '#123d73'])
    bb.pcolormesh(E, np.arange(RAST + 1), cnt[1:RAST + 1, :len(E) - 1], cmap=cm, vmin=0, vmax=np.quantile(cnt[0][cnt[0] > 0], .98),
                  shading='flat', rasterized=True)
    for L_ in LINES:
        if lo <= un*L_ <= hi: bb.axvline(un*L_, color=INK, lw=.45, alpha=.3, zorder=3)
    bb.set_ylim(RAST, 0); bb.set_yticks([.5, RAST - .5]); bb.set_yticklabels(['copy 1', 'copy %d' % RAST], fontsize=6.3)
    bb.tick_params(axis='y', length=0); bb.spines['left'].set_visible(False); mass_axis(bb, lo, hi)
    b = fig.add_subplot(gs[2, :2]); b.fill_between(u, np.quantile(M[1:], .025, 0), np.quantile(M[1:], .975, 0), color=SHADE, lw=0)
    b.plot(u, np.median(M[1:], 0), color=INK2, lw=.6)
    b.axhline(np.quantile(M[1:].max(1), .95), color=INK2, lw=.7, ls=(0, (3, 2))); b.plot(u, M[0], color=SYS1, lw=.7)
    b.scatter([uj], [M[0, j]], s=20, color=SYS1, edgecolor='white', linewidth=.5, zorder=4)
    b.annotate('%.1f g' % uj, (uj, M[0, j]), xytext=(5, -1), textcoords='offset points', fontsize=7, color=INK)
    mass_axis(b, u[0], u[-1], 'trial unit (g)'); b.set_xticklabels([t.get_text() if t.get_text()[0] == '1' or t.get_text() == '0.1' else '' for t in b.get_xticklabels()]); b.set_ylabel('profile, $z(u)$'); b.set_ylim(top=M[0, j]*1.12)
    c = fig.add_subplot(gs[2, 2]); c.hist(Z[1:], bins=30, color=OTHER, rwidth=.85); c.axvline(Z[0], color=SYS1, lw=1.2)
    c.text(Z[0], c.get_ylim()[1], 'p = %s ' % ptext(p), color=INK, fontsize=7, ha='right', va='top'); c.set_yticks([]); c.spines['left'].set_visible(False)
    c.set_xlabel('score')
    save_panels(fig, [[('fig4_a.pdf', [a])], [('fig4_b.pdf', [bb])], [('fig4_c.pdf', [b]), ('fig4_d.pdf', [c])]], key='fig:stat')
    print('fig4: the unit found %.4g, the unit named %.4g (the lattice of panels a and b)' % (uj, un))


# ------------------------------------------------------------------------------------------------------------------------------ fig 5
def fig5():
    """the constructed record, the union of the Indus and the Nippur records (two_hn) dissected by the package (systems.sequence at the declared
    seed, as 01_read: 1999 copies for the first system and for the further one): (a) the mixture, its first system, its further system
    and the rest; (b) the same objects by the record they were drawn from (the group column of the record)"""
    name = 'two_hn'; x = data.load(name); steps, y, rd = systems.sequence(x, CFG, B, seed_of(name, 0), B_further=B_FURTHER)
    for k, s in enumerate(steps): print('fig5: %s, step %d: p %.3f, unit %.4g, named %s, tolerance %.1f %%, %d objects' % (name, k + 1, s['p'], s['unit'], '%.4g' % s['named'] if s['named'] else 'none', 100*s['width'], len(s['held'])))
    print('fig5: as results/read.json:', agrees(name, steps, READ()))
    read = [s for s in steps if s['p'] <= .05 and s['named']]; lab = np.zeros(len(x), int); lo, hi = np.quantile(x, .005)/1.1, np.quantile(x, .995)*1.1
    for k, s in enumerate(read): lab[np.asarray(s['held'], int)] = k + 1
    sysl = [(s['named'], (SYS1, SYS2)[k]) for k, s in enumerate(read)]; t = data.table(name); assert np.array_equal(t['mass'].values, x); src = (t['group'].values == 'Nippur').astype(int)       # the source of every object (the record's group column)
    print('fig5: objects by source: Indus %d, Nippur %d' % ((src == 0).sum(), (src == 1).sum()))
    fig = plt.figure(figsize=(W*.955, 3.4)); gs = fig.add_gridspec(3, 1, height_ratios=[1.4, 1, 1], hspace=.5, left=.01, right=.925)
    a = fig.add_subplot(gs[0]); record_row(a, x, lab, sysl, lo, hi, label_x=False, density=False)
    a.text(1.005, .5, 'the mixture', transform=a.transAxes, ha='left', va='center', fontsize=6.8, color=INK2)
    for k, site in enumerate(('Indus', 'Nippur')):
        b = fig.add_subplot(gs[1 + k]); sel = src == k
        record_row(b, x[sel], lab[sel], [], lo, hi, label_x=(k == 1), density=False)
        for u, col in sysl:
            for L in LINES:
                if lo <= u*L <= hi: b.axvline(u*L, color=col, lw=.5, alpha=.25, zorder=1)
        b.text(1.005, .5, site, transform=b.transAxes, ha='left', va='center', fontsize=6.8, color=INK2)
    h = [plt.Line2D([], [], marker='o', ls='', color=(SYS1, SYS2)[k], ms=4, label='%s system (%.3g g)' % (('first', 'further')[k], s['named'])) for k, s in enumerate(read)]
    h.append(plt.Line2D([], [], marker='o', ls='', color=OTHER, ms=4, label='other objects'))
    A_ = fig.axes; save_panels(fig, [[('fig5_a.pdf', [A_[0]])], [('fig5_b.pdf', A_[1:3])]], h, 'fig5_legend.pdf', key='fig:mixture')


# ------------------------------------------------------------------------------------------------------------------------------ leads
def ptext(p):
    """a p-value as the text writes it: the smallest attainable with 1999 copies as 0.0005, otherwise three decimals rounded half up"""
    from decimal import Decimal, ROUND_HALF_UP
    return '0.0005' if p < 0.00075 else str(Decimal(repr(round(float(p), 10))).quantize(Decimal('0.001'), rounding=ROUND_HALF_UP))


def fig_leads():
    """the leads of Section 5 (26_leads, results/leads.json): records split by fields of their sources, each part drawn as in the
    appendix; a part read (blind, or told the unit shown) with the lattice of the unit it names and, in blue, the piles on its lines
    (on_lines under the same settings); a part not read without a lattice: the Mesopotamian shekel's reach, Kultepe (blind),
    Ishchali and Larsa (told the shekel), Ebla (not read)"""
    import importlib
    from dataclasses import replace
    L = importlib.import_module('26_leads'); P = L.parts(); R = {(r['job'][0], None if r['job'][1] is None else tuple(r['job'][1])): r for r in need('leads')}
    SH = (8.3, 8.4)
    PANELS = [('fig7_a.pdf', [('meso_mba_rest | site | Kultepe', None, 'K\u00fcltepe'), ('meso_mba_rest | site | Ishchali', SH, 'Ishchali, told'),
                              ('meso_mba_rest | site | Larsa', SH, 'Larsa, told'), ('meso_mba_rest | site | Ebla MBA', None, 'Ebla, MBA')])]      # (the paper shows one record read in parts; the others are in Table S13)
    for fname, rows in PANELS:
        xs = [P[n][1] for n, _, _ in rows]; allx = np.concatenate(xs); lo, hi = np.quantile(allx, .005)/1.1, np.quantile(allx, .995)*1.1
        fig = plt.figure(figsize=(W*.955, .7*len(rows))); gs = fig.add_gridspec(len(rows), 1, hspace=.38, left=.01, right=.86, bottom=.3/len(rows)*2, top=.97)
        for k, (n, told, label) in enumerate(rows):
            rec, x, _ = P[n]; r = R[(n, None if told is None else tuple(told))]; cfg = CFG if told is None else replace(CFG, lineset='core', units=(told[0]/1.02, told[1]*1.02))
            lab = on_lines(x, cfg=cfg) if r['p'] <= .05 else np.zeros(len(x), int); sysl = [(r['named'], SYS1)] if r['p'] <= .05 and r['named'] else []
            a = fig.add_subplot(gs[k]); record_row(a, x, lab, sysl, lo, hi, AXIS[data.meta(rec)['unit']], label_x=(k == len(rows) - 1), density=False)
            a.text(1.005, .5, '%s\nn = %d, p = %s' % (label, len(x), ptext(r['p'])), transform=a.transAxes, ha='left', va='center', fontsize=6.5, color=INK2)
            print('leads: %-46s told %-14s p %.4f named %s, %d objects marked' % (n, told, r['p'], r['named'], int(lab.sum())), flush=True)
        save(fig, fname)


# ------------------------------------------------------------------------------------------------------------------------- appendix
APPENDIX = declared.DECLARED + declared.BESIDE + declared.SET_ASIDE


def fig_appendix():
    """every record dissected at its declared seed, one full-width row per record, one PDF each, in the paper's record style.  A record
    read in results/read.json (first p <= .05) is drawn with the lattice of the unit named and, in blue, the piles on its lines
    (piles_on_lines) (the reading computed here by systems.sequence and checked against the stored one); a record not read
    without a system"""
    R = READ(); kinds = {}
    for name in APPENDIX:
        x = data.load(name); r = R[name]['steps']; lab = np.zeros(len(x), int); sysl = []; lo, hi = np.quantile(x, .005)/1.1, np.quantile(x, .995)*1.1
        if r[0]['p'] <= .05:
            steps, y, rd = systems.sequence(x, CFG, B, seed_of(name, 0), max_systems=1); ok = agrees(name, steps, R, 1)
            if steps[0]['p'] <= .05:      # the piles on the lines of the lattice drawn (the unit named), as in Fig. 4a
                lab = on_lines(x); sysl = [(steps[0]['named'], SYS1)]
        else: ok = True
        fig = plt.figure(figsize=(W*.955, 1.55)); a = fig.add_axes([.01, .2, .925, .7])
        kinds[name] = dict(style=record_row(a, x, lab, sysl, lo, hi, AXIS[data.meta(name)['unit']]), n=len(x), p=r[0]['p'], named=[round(u, 4) for u, _ in sysl], objects=int(lab.sum()), as_read=ok)
        a.text(1.0, .5, 'n = %d' % len(x), transform=a.transAxes, ha='left', va='center', fontsize=6.5, color=MUTED)
        save(fig, 'appA_%s.pdf' % name); print('appendix: %-18s' % name, kinds[name], flush=True)


# ------------------------------------------------------------------------------------------------------------------------------ fig 6
LEVEL = [('flat', 'flat_std@300'), ('flat, wide', 'flatwide@300'), ('smooth', 'L1@300'), ('broad humps', 'a:L2@300'), ('tight piles', 'a:L6@300'),
         ('two humps', 'a:H2r@300'), ('humps on a flat background', 'a:hf@300'), ('mixed widths', 'a:mixed@300'),
         ('realistic piles', 'a:R@300'), ('realistic piles, calibrated', 'a:RC@300'), ('dense, smooth', 'NL:smooth@900'), ('dense, piles', 'NL:piles@900')]
POWER = [('%s, a fifth, 1 %% scatter' % l, 'S:%s:0.2:0.01@%s' % tuple(f.split('@'))) for l, f in LEVEL]      # the power design (33_power_families): every level family with a system


# ---------------------------------------------------------------------------------------------------- every cell: the level and power grids
GRID_TESTS = [('level-set jitter', None), ('pattern jitter', None), ('Kendall', 'kendall_all'), ('jitter test', 'cqa_all'), ('uniform samples', 'broadbent'), ('kernel replicas', 'pakkanen')]
GRID_FAM = [('flat', 'flat_std'), ('flat, wide', 'flatwide'), ('smooth', 'L1'), ('broad humps', 'a:L2'), ('tight piles', 'a:L6'), ('two humps', 'a:H2r'),
            ('humps on a flat background', 'a:hf'), ('mixed widths', 'a:mixed'), ('realistic piles', 'a:R'), ('realistic piles, calibrated', 'a:RC'), ('dense, smooth', 'NL:smooth'), ('dense, piles', 'NL:piles')]      # + the dense, narrow records (31_dense, as drawn: one 2 % run at 900 objects and more)
GRID_SIZES = [30, 100, 300, 900, 3000]
_CROSS = [('a fifth', '0.2', '1 %', '0.01'), ('a fifth', '0.2', '3 %', '0.03'), ('a tenth', '0.1', '1 %', '0.01'), ('a tenth', '0.1', '3 %', '0.03')]
GRID_PFAM = [('%s, %s, %s' % (fl, wl, sl), 'S:%s:%s:%s' % (f, w, sg), f) for fl, f in GRID_FAM for wl, w, sl, sg in _CROSS]      # THE POWER DESIGN (33_power_families): every level family with a system, as drawn; Fig. S4 (the full grid)
GRID_PMAIN = [(fl, 'S:%s:mix' % f, f) for fl, f in GRID_FAM]      # Fig. 5b: the same rows as Fig. 5a, each record's share and scatter one of _CROSS, chosen by the record (_mix_combo)


def _ramp(v, hue):
    """a cell's fill: the surface at 0, the hue at 1 (one hue, light to dark)"""
    import matplotlib.colors as mc
    c0, c1 = np.array(mc.to_rgb('#ffffff')), np.array(mc.to_rgb(hue)); return tuple(c0 + (c1 - c0)*float(np.clip(v, 0, 1))**.8)


SPARK_N, SPARK_POWER = 3000, .65          # the miniatures: a record of 3000 objects (the family's shape shows clearly), heights compressed


def _spark(a, y, x, lab=None, nb=64):
    """a row's miniature: the histogram of one record of the family on the log scale (64 bins over its range, heights raised to the power SPARK_POWER so
    that a background shows beside a tall pile), in the row y of the axes a; lab: the objects of the planted system: of every bar, the system's
    share is drawn in the system's colour, from the bottom"""
    lx = np.log(x); e = np.linspace(lx.min(), lx.max() + 1e-9, nb + 1); h = np.histogram(lx, e)[0].astype(float)**SPARK_POWER; top = max(h.max(), 1.0); xs = np.linspace(.04, .96, nb + 1)
    a.bar(xs[:-1], .84*h/top, width=np.diff(xs), bottom=y + .08, align='edge', color=OTHER if lab is not None else INK2, linewidth=0)
    if lab is not None:                                               # the system's share of every bin, as that share of the bin's bar (heights are compressed; shares are not)
        c = np.histogram(lx, e)[0].astype(float); cs = np.histogram(lx[lab == 1], e)[0].astype(float); a.bar(xs[:-1], .84*h/top*np.where(c > 0, cs/np.maximum(c, 1), 0), width=np.diff(xs), bottom=y + .08, align='edge', color=SYS1, linewidth=0)
    a.plot([.04, .96], [y + .08, y + .08], color=RULE, lw=.4)


def _mix_combo(fam, rep):
    """the share and scatter of record rep of family fam in Fig. 5b: one of the four combinations of the full grid, fixed by a hash of
    the family and the record (so each combination holds about a quarter of a cell's records)"""
    w, _, sg = _CROSS[zlib.crc32(('%s/%d' % (fam, rep)).encode()) % 4][1:]; return w, sg


def _dense_labelled(cell, rep, labels=True):
    """a record with a planted system (simulate 'S:', with_system), as drawn, its system's objects marked 1 (matched to the written values: a miniature)"""
    x, tr = simulate.record(cell, rep); z = np.sort(tr['system']); j = np.clip(np.searchsorted(z, x), 1, len(z) - 1)
    near = np.minimum(np.abs(x - z[j - 1]), np.abs(x - z[j]))/x; lab = (near < 2e-3).astype(int); return x, lab, tr['unit'], None


def _typical(make, reps=range(FIRST, FIRST + 15), nb=64):
    """a typical record of a family for its miniature: of the first fifteen records, the one whose tallest bin holds the median share
    of the objects (so that neither an unusually piled nor an unusually smooth record stands for the family)"""
    R = [make(r) for r in reps]; sh = [np.histogram(np.log(r[0]), nb)[0].max()/len(r[0]) for r in R]; return R[int(np.argsort(sh)[len(sh)//2])]


def _spark_column(fig, spec, rows, title=True):
    """the miniatures of a grid's rows, in a narrow last column"""
    a = fig.add_subplot(spec)
    for y, x, lab in rows: _spark(a, y, x, lab)
    a.set_xlim(0, 1); a.set_ylim(0, len(rows)); a.set_xticks([]); a.set_yticks([])
    for sp in a.spines.values(): sp.set_visible(False)
    if title: a.set_title('one\nrecord', fontsize=7.2, color=MUTED, pad=3, linespacing=.95)
    return a


def _level_grid(R, over, pre, name, tag):
    """a level grid as panel (a) of fig_grid, for the records 'pre' + family (pre 'k:': the records replaced by a copy); R: each test's
    own counts (read, records) on every level record it has read in the cell; over(test, cell): the cell is above the bound for that
    number of records (its number in bold)"""
    tests = GRID_TESTS[:2] if pre == 'k:' else GRID_TESTS                   # records replaced by a copy: this test's exactness check, beside pattern jitter
    LEV = '#c8442b'; fig = plt.figure(figsize=(W*(.45 if pre == 'k:' else 1), 2.35)); gs = fig.add_gridspec(1, len(tests), left=.44 if pre == 'k:' else .2, right=.995, top=.87, bottom=.13, wspace=.07)
    fams = [(l, f[2:] if f.startswith('a:') else f) for l, f in GRID_FAM if not f.startswith('NL:')] if pre == 'k:' else list(GRID_FAM)
    for j, (t, _) in enumerate(tests):
        a = fig.add_subplot(gs[0, j])
        for i, (lbl, fam) in enumerate(fams):
            for k, n in enumerate(GRID_SIZES):
                c = ('%s%s@%d' % (pre, fam, n)) if pre == 'k:' else '%s@%d' % (fam, n); y = len(fams) - 1 - i
                if c not in R[t]: a.add_patch(plt.Rectangle((k + .04, y + .05), .92, .9, facecolor='#f4f3f0', edgecolor='none')); continue
                v = R[t][c][0]/R[t][c][1]; a.add_patch(plt.Rectangle((k + .04, y + .05), .92, .9, facecolor=_ramp(v, LEV), edgecolor='none'))
                a.text(k + .5, y + .5, '%.0f' % (100*v), ha='center', va='center', fontsize=5.6, color='white' if v > .55 else INK, fontweight='bold' if over(t, c) else 'normal')
        a.set_xlim(0, len(GRID_SIZES)); a.set_ylim(0, len(fams)); a.set_xticks(np.arange(len(GRID_SIZES)) + .5); a.set_xticklabels(['30', '100', '300', '900', '3k'], fontsize=5.6)
        a.set_yticks(np.arange(len(fams)) + .5); a.set_yticklabels([l for l, _ in fams][::-1] if j == 0 else []); a.tick_params(length=0, pad=2)
        for sp in a.spines.values(): sp.set_visible(False)
        a.set_title(t.replace(' ', '\n'), fontsize=7.2, color=INK, pad=3, linespacing=.95, fontweight='bold' if j == 0 else 'normal')
        if j == min(2, len(tests) - 1) and len(tests) > 2: a.set_xlabel('objects in the record', x=1.03)
        elif len(tests) == 2 and j == 0: a.set_xlabel('objects in the record', x=1.03)
    save(fig, name)
    for t, _ in tests: print('%s: %-15s cells %d, over the bound %d' % (tag, t, sum(('%s%s@%d' % (pre, f, n)) in R[t] for _, f in fams for n in GRID_SIZES), sum(over(t, '%s%s@%d' % (pre, f, n)) for _, f in fams for n in GRID_SIZES)))


def _power_grid(R, over, rows, name, tag):
    """a power grid as panel (b) of fig_grid for other rows: (label, cell family, the system-free family whose level decides power);
    R: the counts on the records every test has read; over(test, level cell): that test's level on its own full level records is above
    the bound (the power cell grey)"""
    POW = '#2a6fb8'; H = .2*len(rows) + .6; fig = plt.figure(figsize=(W, H)); gs = fig.add_gridspec(1, 6, left=.2, right=.995, top=1 - .42/H, bottom=.3/H, wspace=.07)
    for j, (t, _) in enumerate(GRID_TESTS):
        a = fig.add_subplot(gs[0, j])
        for i, (lbl, fam, bg) in enumerate(rows):
            for k, n in enumerate(GRID_SIZES):
                c = '%s@%d' % (fam, n); y = len(rows) - 1 - i
                if c not in R[t]: a.add_patch(plt.Rectangle((k + .04, y + .05), .92, .9, facecolor='#f4f3f0', edgecolor='none')); continue
                v = R[t][c][0]/R[t][c][1]; bad = over(t, '%s@%d' % (bg, n))
                a.add_patch(plt.Rectangle((k + .04, y + .05), .92, .9, facecolor=NOTPOWER if bad else _ramp(v, POW), edgecolor='none'))
                a.text(k + .5, y + .5, '%.0f' % (100*v), ha='center', va='center', fontsize=5.6, color=INK2 if bad else ('white' if v > .55 else INK), fontstyle='italic' if bad else 'normal')
        for g in range(1, len(rows)//len(_CROSS)): a.axhline(len(rows) - g*len(_CROSS), color=RULE, lw=.6)
        a.set_xlim(0, len(GRID_SIZES)); a.set_ylim(0, len(rows)); a.set_xticks(np.arange(len(GRID_SIZES)) + .5); a.set_xticklabels(['30', '100', '300', '900', '3k'], fontsize=5.6)
        a.set_yticks(np.arange(len(rows)) + .5); a.set_yticklabels([l for l, _, _ in rows][::-1] if j == 0 else []); a.tick_params(length=0, pad=2)
        for sp in a.spines.values(): sp.set_visible(False)
        a.set_title(t.replace(' ', '\n'), fontsize=7.2, color=INK, pad=3, linespacing=.95, fontweight='bold' if j == 0 else 'normal')
        if j == 2: a.set_xlabel('objects in the record', x=1.03)
    save(fig, name)
    for t, _ in GRID_TESTS: print('%s: %-15s cells %d' % (tag, t, sum(('%s@%d' % (f, n)) in R[t] for _, f, _ in rows for n in GRID_SIZES)))
    if not any(('%s@%d' % (f, n)) in R[t] for t, _ in GRID_TESTS for _, f, _ in rows for n in GRID_SIZES): print('WARNING: %s: no cell has a result: drawn empty' % name, flush=True)




def fig_grid():
    """EVERY CELL of the simulation study in one figure (Fig. 5), every record as drawn.  (a) the level: for each of six tests a grid
    of the system-free families (rows) by the five sizes (columns), every cell the share of records read at the 5 % level, in per cent,
    and filled by it, counted on ALL the level records that test has read in the cell (this test and pattern jitter: 400 a cell, 200 for
    the dense families; the quantogram tests: the records of results/baselines.json); a cell above the binomial 97.5 % bound of a test
    of level .05, the bound taken at that test's own number of records, has its number in bold.  (b) the power: the families with one
    planted system (33_power_families, simulate.with_system; each record's share and scatter one of _CROSS, chosen by the record) by the
    six tests, counted on the records every test has read (a detection counts only at a unit of the planted lattice); a power cell whose
    background's level cell in (a) is above the bound for the same test (from that test's full level records) is not power and is set
    grey, its number in italics.  This test: results/level.json, dense.json, power_families.json, copy_level.json; pattern jitter: the
    same with _pattern_jitter; the quantogram tests: results/baselines.json, every one on every mass (blind, as this test).
    Also figS_copylevel.pdf (the level on records replaced by a copy, 13_copy_level, the same own-records counts) and
    figS_power_full.pdf (Fig. S4: the full power grid, every share and scatter)"""
    P = {t: {} for t, _ in GRID_TESTS}                                   # P[test][cell][record number] = (p, the reading names the planted lattice)
    def on_lattice(truth, unit):                                         # a detection of a planted system counts only at a unit of its lattice (every test alike);
        return not truth or truth <= 0 or (unit is not None and unit > 0 and analysis.same_family(truth, unit, .03, CFG))     # a system-free record: every reading is false
    def put(test, cell, rep, p, ok=True): P[test].setdefault(cell, {})[rep] = (p, ok)
    def rd(f):                                                           # the saved rows, or those that have arrived while a study runs; [] (a warning) when neither
        rows = studies.load(f)
        if rows is None: rows = studies.read_partial(studies.path(f).replace('.json', '.partial.jsonl'))
        if not rows: print('WARNING: fig6: results/%s.json is missing: its cells are empty' % f, flush=True)
        return rows
    for f, pre in (('level', ''), ('power_families', ''), ('copy_level', 'k:'), ('dense', '')):
        for r in rd(f): put('level-set jitter', pre + r['job'][0], r['job'][1], r['steps'][0]['p'], on_lattice(r.get('truth', 0), r['steps'][0].get('unit')))
        for r in rd(f + '_pattern_jitter'): put('pattern jitter', pre + r['job'][0], r['job'][1], r['steps'][0]['p'], on_lattice(r.get('truth', 0), r['steps'][0].get('unit')))
    for r in rd('baselines'):
        if r['job'][0] == 'sim':
            for t, key in GRID_TESTS[2:]: put(t, r['job'][1], r['job'][2], r[key]['p'], on_lattice(r.get('truth', 0), None if r[key].get('edge') else r[key].get('q')))      # an edge maximum names no quantum
    for t in P:                                                          # Fig. 5b's cells: record rep of a family takes its own combination's result
        for _, f in GRID_FAM:
            for n in GRID_SIZES:
                for rep in {r for w, _, _, sg in [(c[1], 0, 0, c[3]) for c in _CROSS] for r in P[t].get('S:%s:%s:%s@%d' % (f, w, sg, n), {})}:
                    w, sg = _mix_combo(f, rep); v = P[t].get('S:%s:%s:%s@%d' % (f, w, sg, n), {}).get(rep)
                    if v is not None: P[t].setdefault('S:%s:mix@%d' % (f, n), {})[rep] = v
    R = {t: {} for t, _ in GRID_TESTS}                                   # SYMMETRIC (the power cells): every test counted on the same records of a cell, those every test has read
    for c in {c for t in P for c in P[t]}:
        have = [t for t in P if c in P[t]]
        if len(have) < len(P): continue                                  # (a cell not yet read by every test is left empty)
        reps = set.intersection(*[set(P[t][c]) for t in have])
        for t in have: R[t][c] = (sum(P[t][c][r][0] <= .05 and P[t][c][r][1] for r in reps), len(reps))
    F = {t: {c: (sum(p <= .05 and ok for p, ok in P[t][c].values()), len(P[t][c])) for c in P[t]} for t in P}     # OWN: every record a test has read in a cell (the level)
    bound = lambda n: .05 + 1.96*np.sqrt(.05*.95/n)
    over = lambda t, c: c in F[t] and F[t][c][0]/F[t][c][1] > bound(F[t][c][1])        # the level flag: the test's own full level records, the bound at their number
    _level_grid(F, over, 'k:', 'figS_copylevel.pdf', 'grid level, records replaced by a copy (the exactness check)')
    _power_grid(R, over, GRID_PFAM, 'figS_power_full.pdf', 'grid power, the full grid as drawn')
    LEV, POW = '#c8442b', '#2a6fb8'
    fig = plt.figure(figsize=(W, 2.5)); gs = fig.add_gridspec(1, 7, left=.2, right=.995, top=.87, bottom=.12, wspace=.07, width_ratios=[1]*6 + [.72])
    for j, (t, _) in enumerate(GRID_TESTS):
        a = fig.add_subplot(gs[0, j])
        for i, (lbl, fam) in enumerate(GRID_FAM):
            for k, n in enumerate(GRID_SIZES):
                c = '%s@%d' % (fam, n); y = len(GRID_FAM) - 1 - i      # Fig. 5a: the records as drawn, every one the test has read
                if c not in F[t]: a.add_patch(plt.Rectangle((k + .04, y + .05), .92, .9, facecolor='#f4f3f0', edgecolor='none')); continue
                v = F[t][c][0]/F[t][c][1]; a.add_patch(plt.Rectangle((k + .04, y + .05), .92, .9, facecolor=_ramp(v, LEV), edgecolor='none'))
                a.text(k + .5, y + .5, '%.0f' % (100*v), ha='center', va='center', fontsize=5.6, color='white' if v > .55 else INK, fontweight='bold' if over(t, c) else 'normal')
        a.set_xlim(0, len(GRID_SIZES)); a.set_ylim(0, len(GRID_FAM)); a.set_xticks(np.arange(len(GRID_SIZES)) + .5); a.set_xticklabels(['30', '100', '300', '900', '3k'], fontsize=5.6)
        a.set_yticks(np.arange(len(GRID_FAM)) + .5); a.set_yticklabels([l for l, _ in GRID_FAM][::-1] if j == 0 else []); a.tick_params(length=0, pad=2)
        for sp in a.spines.values(): sp.set_visible(False)
        a.set_title(t.replace(' ', '\n'), fontsize=7.2, color=INK, pad=3, linespacing=.95, fontweight='bold' if j == 0 else 'normal')
        if j == 2: a.set_xlabel('objects in the record', x=1.03)
    _spark_column(fig, gs[0, 6], [(len(GRID_FAM) - 1 - i, _typical(lambda r, f=fam: simulate.record('%s@%d' % (f, SPARK_N), r), range(FIRST, FIRST + 9))[0], None) for i, (_, fam) in enumerate(GRID_FAM)])      # a typical record of each family
    save(fig, 'fig6_a.pdf')
    fig = plt.figure(figsize=(W, 2.5)); gs = fig.add_gridspec(1, 7, left=.2, right=.995, top=.87, bottom=.12, wspace=.07, width_ratios=[1]*6 + [.72])      # (the same size as panel (a): the same rows)
    for j, (t, _) in enumerate(GRID_TESTS):
        a = fig.add_subplot(gs[0, j])
        for i, (lbl, fam, bg) in enumerate(GRID_PMAIN):
            for k, n in enumerate(GRID_SIZES):
                c = '%s@%d' % (fam, n); y = len(GRID_PMAIN) - 1 - i
                if c not in R[t]: a.add_patch(plt.Rectangle((k + .04, y + .05), .92, .9, facecolor='#f4f3f0', edgecolor='none')); continue
                v = R[t][c][0]/R[t][c][1]; bad = over(t, '%s@%d' % (bg, n))
                a.add_patch(plt.Rectangle((k + .04, y + .05), .92, .9, facecolor=NOTPOWER if bad else _ramp(v, POW), edgecolor='none'))
                a.text(k + .5, y + .5, '%.0f' % (100*v), ha='center', va='center', fontsize=5.6, color=INK2 if bad else ('white' if v > .55 else INK), fontstyle='italic' if bad else 'normal')
        a.set_xlim(0, len(GRID_SIZES)); a.set_ylim(0, len(GRID_PMAIN)); a.set_xticks(np.arange(len(GRID_SIZES)) + .5); a.set_xticklabels(['30', '100', '300', '900', '3k'], fontsize=5.6)
        a.set_yticks(np.arange(len(GRID_PMAIN)) + .5); a.set_yticklabels([l for l, _, _ in GRID_PMAIN][::-1] if j == 0 else []); a.tick_params(length=0, pad=2)
        for sp in a.spines.values(): sp.set_visible(False)
        a.set_title(t.replace(' ', '\n'), fontsize=7.2, color=INK, pad=3, linespacing=.95, fontweight='bold' if j == 0 else 'normal')
        if j == 2: a.set_xlabel('objects in the record', x=1.03)
    ex = []
    for i, (_, fam, _) in enumerate(GRID_PMAIN):                          # a typical record of each cell (SPARK_N objects), its planted system in blue
        x, lab, _, _ = _typical(lambda r, f=fam: _dense_labelled(f[:-len(':mix')] + ':0.2:0.01@%d' % SPARK_N, r, labels=True), range(FIRST, FIRST + 5)); ex.append((len(GRID_PMAIN) - 1 - i, x, lab))
    _spark_column(fig, gs[0, 6], ex)
    save(fig, 'fig6_b.pdf')
    KF = lambda f: f                                                 # the cells of panel (a): the records as drawn
    for t, _ in GRID_TESTS: print('grid: %-15s level cells %d (over the bound %d), power cells %d' % (t, sum(('%s@%d' % (KF(f), n)) in F[t] for _, f in GRID_FAM for n in GRID_SIZES),
                                  sum(over(t, '%s@%d' % (KF(f), n)) for _, f in GRID_FAM for n in GRID_SIZES), sum(('%s@%d' % (fam, n)) in R[t] for _, fam, _ in GRID_PMAIN for n in GRID_SIZES)))


# ------------------------------------------------------------------------------------------------------------------------- families
FAMILIES = [f for _, f in LEVEL] + ['a:RC@900'] + [f for _, f in POWER]      # one record of each (number FIRST); 'S:...': a power family with its system


def family_file(fam):
    """the file of a family's record: famS_<family>.pdf (':' and '@' as '_', '.' dropped: famS_S_a_L2_02_001_300.pdf)"""
    return 'famS_%s.pdf' % fam.replace(':', '_').replace('@', '_').replace('.', '')


def fig_families():
    """the simulated families of the level and power studies, one record each (the first of the studies, number FIRST), in the record
    style; for a power family 'S:...' (33_power_families, simulate.with_system) the planted system blue, with the lattice of its unit
    at the denominations drawn for that record"""
    out = {}
    for fam in FAMILIES:
        if fam.startswith('S:'):
            x, lab, u, _ = _dense_labelled(fam, FIRST); _, tr = simulate.record(fam, FIRST); dd = np.array(sorted(simulate.DEN_DOC))
            den = sorted({float(dd[np.argmin(np.abs(np.log(z/u) - np.log(dd)))]) for z in tr['system']})      # the denominations drawn for this record
        else:
            x, _ = simulate.record(fam, FIRST); x = np.asarray(x, float); lab = np.zeros(len(x), int); u = None; den = []
        lo, hi = np.quantile(x, .005)/1.1, np.quantile(x, .995)*1.1
        fig = plt.figure(figsize=(W*.955, 1.0)); a = fig.add_axes([.01, .27, .925, .6]); keep = (x >= lo) & (x <= hi)
        if largest_pile(x) > PILE_MAX: dissect_row(a, x[keep], lab[keep], [], lo, hi, xlabel='mass'); kind = 'density'
        else: top = strip(a, x[keep], [(OTHER, SYS1)[l] for l in lab[keep]], order=lab[keep]); a.set_ylim(-.8, max(top, 6) + .4); mass_axis(a, lo, hi, 'mass'); kind = 'dots'
        if u:
            for L in den:
                if lo <= u*L <= hi:
                    a.axvline(u*L, color=SYS1, lw=.5, alpha=.25, zorder=1)
                    a.plot([u*L, u*L], [1.03, 1.11], transform=a.get_xaxis_transform(), color=SYS1, lw=.9, zorder=3, clip_on=False)
        a.text(1.0, .5, 'n = %d' % len(x), transform=a.transAxes, ha='left', va='center', fontsize=6.5, color=MUTED)
        name = family_file(fam)
        save(fig, name); out[fam] = name; print('families: %-24s %s  n %d, %s%s' % (fam, name, len(x), kind, ', unit %.4g, denominations %s, %d objects of the system' % (u, list(den), lab.sum()) if u else ''), flush=True)
    return out


FIGURES = dict(fig1=fig1, records=fig_records, fig3=fig3, fig4=fig4, fig5=fig5, fig6=fig_grid, appendix=fig_appendix, leads=fig_leads, families=fig_families)

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0]); ap.add_argument('figures', nargs='*', help='the figures to draw (default: all): ' + ' '.join(FIGURES))
    which = ap.parse_args().figures or list(FIGURES); assert all(f in FIGURES for f in which), 'figures: ' + ' '.join(FIGURES); os.makedirs(OUT, exist_ok=True); lay = os.path.join(OUT, 'panel_layout.json')
    skipped = []
    for f in which:
        try: FIGURES[f]()
        except Missing as e: print('WARNING: %s not drawn: %s' % (f, e), flush=True); skipped.append(f)
    if skipped: print('WARNING: figures not drawn (their result is missing): %s' % ', '.join(skipped))
    json.dump({**(json.load(open(lay)) if os.path.exists(lay) else {}), **LAYOUT}, open(lay, 'w'), indent=1)
