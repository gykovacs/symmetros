"""THE HIGH-LEVEL INTERFACE: a record's unit systems in turn, their cells, a dissection and a figure.

    a = analyse(x, B=999, seed=...)          or analyse('meso_eba_diyala') for a named record (its declared seeds)
    a.systems                                the systems read, each a System (with several draws, a variant: by more than half of them, at units of one family)
    a.stopped                                the step that ended the sequence: dict(p, unit) (None if too few objects were left)
    a.table()                                one row per object: mass, its log value as the null reads it, system (0 = not attributed), group
    a.plot(ax=None, truth=None)              the dissected histogram (matplotlib)
    print(a)                                 a summary

A System: estimate and interval (the named unit refined, with its 95 % interval), p (the median over the draws), ps (every draw's), votes of draws, unit (the lattice's unit as found, at the group's median draw), named (the unit named among its aliases), units (per width), width, aliases (the
units that describe the same lattice, within the record's range), objects (indices into the sorted values), masses."""
from dataclasses import dataclass, field
import numpy as np
from .config import DEFAULT
from .lines import log_lines
from . import systems as _systems
from .inference import seed_of

DRAWS = 1            # the seeds a reading is taken over: one (declared; the written values need no latent draw, a seed only sets the copies).
                     # With a latent draw (Config(precision='neighbour')) take several, e.g. 8: a system then needs more than half of them
FAMILY = 0.02        # two draws' units are of one family when within the readings' tolerance of an alias, and at least within this (the bin)


@dataclass
class System:
    index: int; p: float; unit: float; named: float; units: list; width: float; aliases: list
    objects: np.ndarray = field(repr=False); masses: np.ndarray = field(repr=False)
    ps: list = field(repr=False, default=None); votes: int = 1; draws: int = 1; draw: int = 0
    estimate: float = float('nan'); interval: tuple = None        # the unit named, refined, and its 95 % interval (unit.py; analyse(intervals=True))

    def __str__(self):
        near = sorted(sorted(self.aliases, key=lambda a: abs(np.log(a/self.named)))[:7])
        est = '' if self.interval is None or self.estimate != self.estimate else '; estimate %.4g, 95 %% interval %.4g-%.4g' % (self.estimate, self.interval[0], self.interval[1])
        return 'system %d: p %.3f (read in %d of %d draws), unit %.4g (named %.4g%s; the same lattice: %s ...), tolerance %.1f %%, %d objects attributed' % (
            self.index, self.p, self.votes, self.draws, self.unit, self.named, est, ', '.join('%.4g' % a for a in near), 100*self.width, len(self.objects))


@dataclass
class Analysis:
    values: np.ndarray; latent: np.ndarray; systems: list; stopped: dict; reading: int; seed: int; B: int; name: str = None
    cfg: object = field(repr=False, default=DEFAULT); n_draws: int = 1; votes: int = 1

    def __str__(self):
        head = '%s (n %d, seed %d, %d draws of %d copies): %d system%s read' % (self.name or 'record', len(self.values), self.seed, self.n_draws, self.B, len(self.systems), '' if len(self.systems) == 1 else 's')
        tail = ('; the next step p %.3f (unit %.4g, read in %d of %d draws)' % (self.stopped['p'], self.stopped['unit'], self.stopped['votes'], self.stopped['draws'])) if self.stopped else '; too few objects left for a further step'
        return '\n'.join([head + tail] + ['  ' + str(s) for s in self.systems])

    def labels(self):
        lab = np.zeros(len(self.values), int)
        for s in self.systems: lab[s.objects] = s.index
        return lab

    def table(self):
        import pandas as pd
        t = pd.DataFrame(dict(mass=self.values, latent=self.latent, system=self.labels()))
        if self.name:
            from .data import table
            t['group'] = table(self.name)['group'].values
        return t

    def plot(self, ax=None, truth=None, title=None):
        from .plotting import dissected
        return dissected(self, ax=ax, truth=truth, title=title)


def aliases(unit, lo, hi, cfg=DEFAULT):
    """the units describing the same lattice (u x L and u / L for every line L), within [lo, hi]"""
    LV = log_lines(cfg.lineset); a = np.exp(np.unique(np.round(np.r_[np.log(unit) + LV, np.log(unit) - LV], 9)))
    return sorted(float(v) for v in a[(a >= lo) & (a <= hi)])


def same_family(u, v, tol, cfg=DEFAULT):
    """two units describe the same lattice: v within tol (log) of u x L or u / L for a line L (or of u)"""
    LV = log_lines(cfg.lineset); return bool(np.min(np.abs(np.log(v) - np.log(u) - np.r_[LV, -LV, 0.0])) < tol)


def _job(a):
    x, cfg, B, seed, max_systems, alpha = a; return _systems.sequence(x, cfg, B, seed, max_systems, alpha)


def consensus(runs, k, active, alpha, votes, cfg=DEFAULT):
    """step k over the draws still agreeing (active): the largest group of draws that read the step (p <= alpha) at units of one family.
    Returns (read, the group's draws, the step's p of every active draw that reached it)"""
    ps = [float(runs[d][0][k]['p']) for d in active if len(runs[d][0]) > k]; R = [d for d in active if len(runs[d][0]) > k and runs[d][0][k]['p'] <= alpha]; best = []
    for d in R:
        s = runs[d][0][k]; tol = lambda t: max(FAMILY, s['width'] if np.isfinite(s['width']) else 0, t['width'] if np.isfinite(t['width']) else 0)
        g = [e for e in R if same_family(s['unit'], runs[e][0][k]['unit'], tol(runs[e][0][k]), cfg)]
        if len(g) > len(best): best = g
    return len(best) >= votes, best, ps


def analyse(x, cfg=DEFAULT, B=999, seed=None, max_systems=2, alpha=.05, name=None, draws=DRAWS, votes=None, processes=1, intervals=False):
    """the systems of a record (values x, or the name of a record in the data, which then also sets its declared seeds).
    The reading is taken over `draws` draws (the declared 1): a system is read when more than half of the draws (`votes`) read
    it, at units of one family; the next system is then looked for among those draws.  draws=1: the reading at a single seed."""
    if isinstance(x, str):
        from .data import load
        name = x; x = load(name)
    if seed is None: seed = seed_of(name, 0) if name else 0
    votes = draws//2 + 1 if votes is None else votes; x = np.sort(np.asarray(x, float)); seeds = [int(seed) + 10**7*k for k in range(draws)]
    jobs = [(x, cfg, B, s, max_systems, alpha) for s in seeds]
    if processes == 1 or draws == 1: runs = [_job(j) for j in jobs]
    else:
        from .studies import pmap
        runs = pmap(_job, jobs, processes)
    a = assemble(x, runs, cfg, B, seed, max_systems, alpha, name, votes)
    if intervals:                                                       # every system's named unit, refined, with its interval (unit.py)
        from . import unit as _unit
        for s in a.systems: e, lo, hi = _unit.interval(a.values, s.named, cfg, seed=a.seed + s.index); s.estimate = e; s.interval = (lo, hi)
    return a


def assemble(x, runs, cfg=DEFAULT, B=999, seed=0, max_systems=2, alpha=.05, name=None, votes=None):
    """the Analysis from the draws' sequences (runs[k] = systems.sequence(x, cfg, B, seed + 10**7 k, ...)), e.g. computed in parallel"""
    draws = len(runs); votes = draws//2 + 1 if votes is None else votes; x = np.sort(np.asarray(x, float))
    lo, hi = float(x.min()), float(x.max()); out = []; active = list(range(draws)); stopped = None
    for k in range(max_systems + 1):
        read, group, ps = consensus(runs, k, active, alpha, votes, cfg)
        if not ps: break
        if not read or k == max_systems:
            d = min((e for e in active if len(runs[e][0]) > k), key=lambda e: abs(runs[e][0][k]['p'] - np.median(ps)))
            stopped = dict(p=float(np.median(ps)), unit=float(runs[d][0][k]['unit']), ps=ps, votes=len(group), draws=len(active)); break
        d = sorted(group, key=lambda e: runs[e][0][k]['p'])[(len(group) - 1)//2]; s = runs[d][0][k]; obj = np.asarray(s['held'], int)   # the group's median draw
        out.append(System(index=k + 1, p=float(np.median(ps + [1.0]*(len(active) - len(ps)))), unit=float(s['unit']), named=float(s['named']), units=[float(u) for u in s['units']],
                          width=float(s['width']), aliases=aliases(s['named'], lo, hi, cfg), objects=obj, masses=x[obj], ps=ps, votes=len(group), draws=len(active), draw=d))
        active = group
    d0 = out[0].draw if out else 0
    return Analysis(values=x, latent=runs[d0][1], systems=out, stopped=stopped, reading=runs[d0][2], seed=int(seed), B=B, name=name, cfg=cfg, n_draws=draws, votes=votes)
