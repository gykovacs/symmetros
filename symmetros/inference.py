"""THE TEST at one seed.  test(x, cfg, B, seed): for each precision reading of the record (precision.readings), the latent draw and B
copies under the null (cfg.null), the statistic of the record and of every copy (profile.py); with several readings the largest p
(valid whichever reading is true).  The test is randomized (the copies): every record's seeds are fixed in advance (seed_of); the declared form reads one draw
(analysis.analyse)."""
from dataclasses import dataclass, field
import zlib, numpy as np
from .config import DEFAULT
from dataclasses import replace
from . import precision, null, profile, width


@dataclass
class Result:
    p: float                 # the p-value (the largest over the precision readings)
    T: float                 # the record's score
    unit: float              # the unit found
    units: tuple             # (the unit found)
    width: float             # kept for the interface only: the profile integrates over the tolerances, so no single width is chosen
    log2cell: float          # the null cell's size in bits (the minimum over the readings)
    readable: bool           # log2cell >= cfg.min_bits
    readings: int            # the number of precision readings
    reading: int             # the reading the p comes from
    ambiguous: list          # the ambiguous rounding classes [(decimals, bit)]
    copies_median: float     # the median combined score of the copies
    latent: np.ndarray = field(repr=False, default=None)
    copies: np.ndarray = field(repr=False, default=None)
    bin: float = float('nan')         # the null's bin width used (relative)
    mismatch: list = field(repr=False, default=None)      # the width table [(d, mismatch, its p)] when the width was chosen from the record


def seed_of(name, draw=0):
    """the declared seed of a named record and latent draw"""
    return 6*10**8 + zlib.crc32(name.encode()) % 10**8 + 10**7*draw


def draw(x, cfg=DEFAULT, B=999, seed=0, reading=0, readings=None):
    """the latent draw of a record (one precision reading) and B copies under the null: (y, C, info); readings: precision.readings(x, cfg)
    if already computed"""
    x = np.sort(np.asarray(x, float)); rs = (readings or precision.readings(x, cfg))[0]; pr, D = rs[reading]
    rng = np.random.default_rng(int(seed)); y = precision.latent(x, D, pr, rng, cfg.clip); C, info = null.copies(y, cfg, B, rng)
    return y, C, info


def score(Y, cfg=DEFAULT):
    """the statistic of configurations Y (row 0 the record): (p, scores per row, [the unit of row 0], 0)"""
    p, Z, u = profile.score(Y, cfg); return p, Z, [u], 0


def test(x, cfg=DEFAULT, B=999, seed=0, keep=False):
    """the record's p at its seed: the largest p over the precision readings.  With cfg.width_rule 'mismatch' the null's bin width is
    first chosen from the record (width.choose, at the same seed); Result.bin is the width used (relative), Result.mismatch the table"""
    x = np.sort(np.asarray(x, float)); tab = None
    if cfg.width_rule == 'mismatch': d, tab = width.choose(x, cfg, seed); cfg = replace(cfg, bin_width=float(np.log1p(d)), width_rule='fixed')
    rs, amb = precision.readings(x, cfg); best = None; bits = []
    for r in range(len(rs)):
        y, C, info = draw(x, cfg, B, seed, r, (rs, amb)); p, Z, U, k = score(np.vstack([y[None, :], C]), cfg); bits.append(info['log2cell'])
        if best is None or p > best[0]: best = (p, Z, U, k, y, C, r)
    p, Z, U, k, y, C, r = best
    return Result(p=float(p), T=float(Z[0]), unit=U[k], units=tuple(U), width=float('nan'),
                  bin=float(np.expm1(cfg.tau)), mismatch=tab, log2cell=float(min(bits)),
                  readable=min(bits) >= cfg.min_bits, readings=len(rs), reading=r, ambiguous=amb, copies_median=float(np.median(Z[1:])),
                  latent=y if keep else None, copies=C if keep else None)
