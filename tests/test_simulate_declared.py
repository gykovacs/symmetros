"""the simulated families pinned; the declarations:
the inscribed weights and the documented-unit check"""
import os, json, hashlib, numpy as np
from symmetros import simulate, declared
FIX = json.load(open(os.path.join(os.path.dirname(__file__), 'fixtures', 'simulate.json')))
h = lambda a: hashlib.sha1(np.round(np.asarray(a, float), 10).tobytes()).hexdigest()


def test_families_pinned():
    for fam, hs in FIX.items(): assert [h(simulate.record(fam, r)[0]) for r in range(3)] == hs, fam


def test_inscribed():
    I = declared.inscribed(); assert I['Aegean LBA']['n'] == 19 and abs(I['Aegean LBA']['median'] - 61.15) < .01 and I['Ur rows']['n'] == 27


def test_match():
    assert declared.match('harappa', 27.25)[0] and declared.match('ur', 8.29)[0]
    assert not declared.match('ur', 9.4)[0] and declared.match('no_such_record', 400)[0] is None


def test_realistic_calibrated_piles():
    """the calibrated realistic family's largest 2 % pile holds a few per cent of the record at every size, as in the published records"""
    for n in (100, 300, 3000):
        top = []
        for r in range(40):
            x, _ = simulate.record('RC@%d' % n, r); b = np.floor(np.log(x)/np.log(1.02)).astype(int); top.append(np.bincount(b - b.min()).max()/len(x))
        assert .02 <= np.median(top) <= .08, (n, np.median(top))


def test_humps_on_flat_sized():
    """hf@900 is the humps-on-a-flat-background family at its own seed stream; other sizes give records of that size"""
    for r in range(3): assert np.array_equal(simulate.record('hf', r)[0], simulate.record('hf@900', r)[0])
    assert abs(len(simulate.record('hf@100', 0)[0]) - 100) <= 2
