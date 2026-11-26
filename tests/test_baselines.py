"""the quantogram tests (symmetros.baselines): a clear lattice is rejected by every one of them; each is a fixed function of its seed"""
import numpy as np
import pytest
from symmetros import baselines as bl

Q = bl.grid(2, 30, .1)


def _square(j): return dict(job=j, v=j[0]**2)


def lattice_record(seed=0):
    rng = np.random.default_rng(seed); return 10.0*rng.choice([1, 2, 3, 5, 10], 150)*(1 + rng.normal(0, .005, 150))


def test_lattice_rejected():
    x = lattice_record()
    for f in (bl.kendall, bl.cqa, bl.broadbent, bl.pakkanen):
        r = f(x, Q, 99, 1); assert r['p'] <= .05, f.__name__
        assert abs(r['q'] - 10.0) < .3 or abs(r['q']/10.0 - round(r['q']/10.0)) < .03 or abs(10.0/r['q'] - round(10.0/r['q'])) < .03, (f.__name__, r['q'])


def test_seeded():
    x = np.exp(np.random.default_rng(3).uniform(np.log(5), np.log(200), 120))
    for f in (bl.kendall, bl.cqa, bl.broadbent, bl.pakkanen):
        assert f(x, Q, 49, 7)['p'] == f(x, Q, 49, 7)['p'], f.__name__


def test_standardised_scan():
    """the blind form: each quantum's value against its distribution over record and copies; a lattice is still read at its quantum,
    the reading carries the edge flag, and the raw form is unchanged by the option"""
    rng = np.random.default_rng(3); x = 10.0*rng.integers(1, 30, 200)*(1 + rng.normal(0, .005, 200)); Q = bl.blind_grid(x)
    r = bl.kendall(x, Q, 99, 1, standardised=True)
    assert r['p'] <= .05 and not r['edge'] and any(abs(np.log(r['q']/(10.0*m))) < .02 for m in (1/3, 1/2, 1, 2, 3))
    a, b = bl.cqa(x, Q, 49, 2), bl.cqa(x, Q, 49, 2, standardised=False)
    assert a['p'] == b['p'] and a['q'] == b['q']


def test_study_signature(tmp_path, monkeypatch):
    """a resumed study refuses rows made under another signature"""
    import json
    from symmetros import studies
    monkeypatch.setattr(studies, 'RESULTS', str(tmp_path)); monkeypatch.setattr(studies, 'SIGNATURE', 'aaa')
    open(tmp_path / 's.partial.jsonl', 'w').write(json.dumps(dict(job=[1], v=1, _sig='bbb')) + '\n')
    with pytest.raises(RuntimeError): studies.run(_square, [[1], [2]], 's', processes=1)
