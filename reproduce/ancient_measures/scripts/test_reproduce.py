"""Tests of the reproduce scripts' own helpers (the package's tests are in the symmetros repository).
    pytest reproduce/ancient_measures/scripts/test_reproduce.py"""
import numpy as np
import symmetros
from symmetros import Config, simulate


def test_system_on_a_copied_background():
    """reproduce/_common.on_copy: fixed for a cell and a record number, the planted system's objects on the lattice of the unit, the
    background a copy (not the generated background itself)"""
    import os, sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.argv = sys.argv[:1]; import _common
    x, u = _common.on_copy('c:D:humps:0.2:0.02@300', 40000, Config()); x2, u2 = _common.on_copy('D:humps:0.2:0.02@300', 40000, Config())
    assert u == u2 and np.array_equal(x, x2) and 280 <= len(x) <= 300
    bg = simulate.record('D:humps:0:0.02@240', 40000)[0]; assert np.isin(np.round(x, 6), np.round(bg, 6)).mean() < .9
    xs, us = _common.on_copy('c:SP@300', 40000, Config()); assert us == simulate.record('SP@300', 40000)[1]['unit'] and 250 <= len(xs) <= 300
