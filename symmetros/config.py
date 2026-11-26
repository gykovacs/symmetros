"""Every option of the method, in one frozen dataclass; Config() is the declared form (the level-set null in fixed cells on 2 % bins,
the integrated profile; width_rule='mismatch' chooses the bin width from the record instead)."""
from dataclasses import dataclass, asdict
import math

BIN = math.log(1.02)                                # the declared bin width in log weight: 2 %


@dataclass(frozen=True)
class Config:
    # the null: level-set jitter (symmetros/null.py; docs/null.md) ------------------------------------------------------------------
    null: str = 'levelset'           # 'levelset': the level-set null (null.py, declared) | 'pattern_jitter': pattern jitter (pattern_jitter.py), its linkage = bin_width
    sampling: str = 'serial'         # the copies: 'serial' (Besag & Clifford 1989, serial): one chain of moves through the record, the record at a
                                     # uniformly random position, the copies its other states; exact, and with B copies the p-value hardly depends on the
                                     # seed | 'parallel' (Besag & Clifford 1989, parallel): one move to a common starting point, every copy one move from it
    serial_step: int = 10            # serial copies: the null moves between two recorded copies (exact for any number; with the cells fixed one move already draws the bin counts afresh from the record's class)
    bin_width: float = BIN           # the histogram's bins, in log weight (2 %): used as given when width_rule is 'fixed'
    width_rule: str = 'fixed'        # 'fixed': bin_width (declared) | 'mismatch': the bin width chosen from the record (symmetros/width.py; a data-dependent choice: not exact, never declared)
    width_top: float = 0.08          # the widest candidate bin (relative), just under half the closest spacing of two lines; candidates: / sqrt 2
    width_draws: int = 4             # latent draws per candidate width
    width_copies: int = 399          # copies per draw
    cell_fixed: bool = True          # the cells fixed, anchored at the parent's start (the bottom: the record's minimum), as pattern jitter's windows;
                                     # False: an offset drawn per copy and run
    cell_start: bool = False         # a moving run keeps its CENTRE in its cell; True: its start
    rigid_above: int = -6            # which level sets are held (null.rigidify).  -6: every level set moves except the root and the spines (touching the first
                                     # or last bin) on held ground; held parents touching an end keep their free children off the end bins.  0: an only child of
                                     # a held parent held too; -2: a level set moves iff its parent is immobile and it is not a spine
    anchor: float = 0.0              # the grid of bins and cells starts this fraction of a bin below the record's smallest value (declared 0: at it); the sensitivity study shifts it (06_sensitivity)
    grid_cell: float = 0.5           # every moved level set keeps its centre in its cell of a grid of this many octaves
    clip: bool = True                # the latent draw clipped to the written range
    min_bits: float = 7.0            # a record whose null cell holds fewer than 2**min_bits configurations is flagged "not readable"
    # the precision (symmetros/precision.py) ----------------------------------------------------------------------------------------
    precision: str = 'as written'    # 'as written' (declared): no latent draw, the written values themselves, on a fine log grid (a 200th of the bin)
                                     # | 'neighbour': a latent draw within the rounding intervals, digit tests decide the rounding classes | 'written': a latent
                                     #   draw, every value at its written step
    clear: float = 1e-3              # a digit test with p <= clear: the class IS rounded
    ambiguous: float = 0.05          # p in (clear, ambiguous]: the record is read both ways, the larger p reported
    # the statistic (symmetros/profile.py): the integrated alignment profile, units mixed, the null's cell as background ----------
    floor_bins: float = 0.5          # the narrowest tolerance of the profile, in bins of the null (the statistic must not look closer than the null holds)
    blind: bool = True               # the statistic sees the null's bin counts only (every row's objects spread evenly inside their bin before scoring); False: the positions as they are
    lineset: str = 'core'            # the multiples and fractions of the unit (symmetros/lines.py)
    soft: bool = True                # the excess averaged over the units within +-w of the unit
    bandwidth: float = 0.5           # the naming of a unit (naming.py): its background, the configuration's density smoothed by a Gaussian of this many octaves
    unit_step: float = 0.005         # the unit grid (log): 0.5 %
    unit_from: float = 0.125         # the smallest unit searched, as a share of the smallest value
    moves: int = 200                 # a further system (symmetros/systems.py): lazy moves from the record to the hub and from the hub to each copy (exact for any number; more moves,
                                     # more of the record re-placed in a copy)
    fast_further: bool = True        # the further step's selection check computed incrementally (fastsel.py): the same decisions bit for bit;
                                     # False: from scratch (systems.selection)
    units: tuple = None              # the unit given: (lo, hi) in the record's own measure, or several ranges ((lo, hi), ...) (their union); the maximum is taken over these units only
                                     # (None: the blind search, declared)

    @property
    def tau(self): return self.bin_width

    def asdict(self): return asdict(self)


DEFAULT = Config()
VARIANTS = {'declared': DEFAULT,                                                     # the forms the studies compare, by name (reproduce/*.py --variant)
            'pattern jitter': Config(null='pattern_jitter'),                        # the one-level member of the family: the baseline
            'own width': Config(width_rule='mismatch'),                             # the bin width chosen from the record (02_stability)
            'not blind': Config(blind=False),                                       # the statistic on the positions as they are, not the bin counts
            'bins 1 %': Config(bin_width=math.log(1.01)), 'bins 4 %': Config(bin_width=math.log(1.04)),     # other bin widths (02_stability)
            }
