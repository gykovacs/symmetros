"""the precision of the declared form: the written values on the fine grid"""
import numpy as np
from symmetros import precision, data, Config


def test_as_written_grid():
    """the declared form: one reading, the written values on the fine grid, none on a bin edge, moved by less than half a fine step"""
    cfg = Config(); g = cfg.tau/precision.FINE
    for nm in ('ur', 'europe', 'erechtheion'):
        x = np.sort(data.load(nm)); rs, amb = precision.readings(x, cfg); assert len(rs) == 1 and not amb
        y = precision.latent(x, rs[0][1], rs[0][0], np.random.default_rng(0)); f = ((y - y.min())/cfg.tau) % 1
        assert np.abs(y - np.log(x)).max() <= g/2 + 1e-12 and np.all((y == y.min()) | ((f > 1/(4*precision.FINE)) & (f < 1 - 1/(4*precision.FINE))))
