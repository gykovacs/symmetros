"""THE SIMULATED RECORDS of the level and power studies.  Every record is a deterministic function of (family, rep); the generators and
their random streams are fixed, so every saved number is reproduced.

    record(family, rep) -> (values, truth)   values sorted, > 0.5; truth: dict(unit=...) (0 for a family without a system), u2 for two
    seed(stream, family, rep)                 the declared seed of a record's test: 10**5 + crc32('<stream>/<family>/<rep>') % 10**6
    FAMILIES                                  every family with a one-line description

Written as real records are (record_steps: the precision by magnitude), unless the family says otherwise."""
import zlib, numpy as np

LOG2 = np.log(2.0)


def _rng(key): return np.random.default_rng(zlib.crc32(key.encode()))


def seed(stream, family, rep): return 10**5 + zlib.crc32(('%s/%s/%d' % (stream, family, rep)).encode()) % 10**6


def record_steps(x, rng):
    """written as real records are, the precision by magnitude: below 30 units most values to 0.01 and a share to 0.1; from 30 to 300
    most to 0.1, a share to 0.01 and a few to whole units; above 300 most to whole units and a share to 0.1"""
    u = rng.random(len(x)); x = np.asarray(x, float)
    small = np.where(u < 0.7, 0.01, 0.1); mid = np.where(u < 0.6, 0.1, np.where(u < 0.8, 0.01, 1.0)); big = np.where(u < 0.6, 1.0, 0.1)
    step = np.where(x < 30, small, np.where(x < 300, mid, big)); return np.maximum(np.round(x/step)*step, step)


_SHAPE = 'bell'                                   # the shape of the free piles and humps of the record being generated (set by record())


def _spread(rng, sd, m):
    """m offsets of spread sd for a free pile or hump (not a planted system's scatter): a symmetric bell, or ('a:' families) one-sided
    with a sharp edge and an exponential tail, the side drawn per pile.  Records with symmetric piles are the most symmetric members
    of their class (the null lets a pile's top slide off the middle of its base) and are over-read"""
    if _SHAPE == 'bell': return rng.normal(0, sd, m)
    if _SHAPE == 'ragged':                                            # ('r:' families) 2-4 sub-piles at random offsets: no single centre
        k = int(rng.integers(2, 5)); off = rng.normal(0, 1, k); off = (off - off.mean())/max(float(off.std()), 1e-9)*0.9; return sd*(off[rng.integers(0, k, m)] + rng.normal(0, 0.45, m))
    side = 1.0 if rng.random() < .5 else -1.0; return sd*side*(rng.exponential(1.0, m) - 1.0)


def _bg(n, rng): return rng.lognormal(np.log(15.0), rng.uniform(0.6, 1.2), n)


def _clusters(n, rng, k, share, cv_lo, cv_hi, sizes=None):
    c = np.exp(rng.uniform(np.log(2.0), np.log(400.0), k))
    nk = sizes if sizes is not None else np.maximum(2, np.round(rng.dirichlet(np.ones(k)*2.0)*share*n)).astype(int)
    cv = rng.uniform(cv_lo, cv_hi, k); x = [_bg(max(n - int(nk.sum()), 0), rng)]
    for j in range(k): x.append(c[j]*(1 + _spread(rng, cv[j], nk[j])))
    return np.concatenate(x)


DEN = (1/3, 1/2, 1, 2, 3, 5)                       # the planted denominations
# the documented survival pattern: the unbroken Ur weights by the denomination Hafford gives each (2012, appendix pp. 55-65, all 328
# printed rows; our tally), restricted to the denominations of the declared line set (lines.SETS['core']: 305 of the 328)
DEN_DOC = {1/12: 3, 1/10: 20, 1/8: 20, 1/6: 8, 1/5: 6, 1/4: 21, 1/3: 17, 1/2: 38, 2/3: 17, 1: 49, 1.5: 2, 2: 20, 3: 26, 4: 4, 5: 15, 10: 12, 20: 12,
           30: 7, 40: 3, 50: 1, 60: 2, 300: 2}


def _realistic_bg(n, rng):
    """the background of the calibrated realistic records (RC): a lognormal (log-sd 0.8-1.2, so that the central 90 %
    of a record spans about the factor of 65 that the published records' median spans) with a log-uniform tail of 10-30 %
    of the bare objects, and 35-75 % of the objects in 15-50 narrow piles (0.5-2 %), centres drawn from the background; scaled to a
    median of about 15 like the other backgrounds"""
    sd = rng.uniform(0.8, 1.2); mu = np.log(15.0); share = rng.uniform(0.35, 0.75)
    k = int(rng.integers(15, 51)); w = rng.dirichlet(np.ones(k)*2.0); sizes = rng.multinomial(int(round(share*n)), w); sizes = sizes[sizes >= 2]
    nb = n - int(sizes.sum()); nt = int(round(rng.uniform(0.1, 0.3)*nb)); bg = np.r_[rng.lognormal(mu, sd, nb - nt), np.exp(rng.uniform(mu - 3*sd, mu + 3*sd, nt))]
    centres = rng.lognormal(mu, sd, len(sizes)); cv = rng.uniform(0.005, 0.02, len(sizes))
    return np.concatenate([bg] + [c*(1 + _spread(rng, w_, s_)) for c, w_, s_ in zip(centres, cv, sizes)])


def _background(bgk, n, rng):
    """the background of a planted system: 'flat' smooth (L1), 'humps' broad humps (L2), 'piles' tight piles (L6), 'real' the calibrated
    realistic piles (RC)"""
    if bgk == 'flat': return _bg(n, rng)
    if bgk == 'humps': return _clusters(n, rng, int(rng.integers(3, 7)), 0.6, 0.03, 0.15)
    if bgk == 'piles': return _clusters(n, rng, int(rng.integers(4, 11)), 0.4, 0.01, 0.03)
    if bgk == 'real': return _realistic_bg(n, rng)
    raise ValueError(bgk)


def lp(cell, rep):
    """the level and power cells.  L1 smooth: a lognormal background (log-sd 0.6-1.2); L2 humps: 3-6 concentrations at
    log-uniform centres, widths 3-15 %, 60 % of the objects; L3 clumps: piles of 2-5 nearly tied values (0.2-1 %), one per 15 objects;
    L4 corrosion: L1 or L2 with a one-sided loss of 0-5 %; L5 habit: whole units, a third rounded to fives; L6 piles: 4-10 tight piles
    (1-3 %), 40 % of the objects.  P:<flat|humps>:<share>:<scatter>: a system (unit log-uniform 6..40, denominations 1/3 1/2 1 2 3 5)
    holding the share of the objects, on an L1, L2, L6 or RC background (flat, humps, piles, real).  cell = '<kind>@<n>'"""
    rng = _rng('LP1/%s/%d' % (cell, rep)); kind, n = cell.split('@'); n = int(n); truth = dict(unit=0.0)
    if kind == 'L1': x = _bg(n, rng)
    elif kind == 'L2': x = _clusters(n, rng, int(rng.integers(3, 7)), 0.6, 0.03, 0.15)
    elif kind == 'L3': k = max(2, n//15); x = _clusters(n, rng, k, 0, 0.002, 0.01, sizes=rng.integers(2, 6, k))
    elif kind == 'L4':
        x = _bg(n, rng) if rep % 2 == 0 else _clusters(n, rng, int(rng.integers(3, 7)), 0.6, 0.03, 0.15); x = x*(1 - rng.uniform(0, 0.05, len(x)))
    elif kind == 'L5':
        x = np.round(_bg(n, rng)); five = rng.random(len(x)) < 1/3; x[five] = np.round(x[five]/5)*5; x = x[x > 0.5]; return np.sort(x), truth
    elif kind == 'L6': x = _clusters(n, rng, int(rng.integers(4, 11)), 0.4, 0.01, 0.03)
    elif kind.startswith('P:'):
        _, bgk, w, sg = kind.split(':'); w = float(w); sg = float(sg); m = int(round(w*n)); u = float(np.exp(rng.uniform(np.log(6.0), np.log(40.0))))
        bg = _background(bgk, n - m, rng)
        x = np.concatenate([bg*(u/8.4), u*rng.choice(DEN, m)*(1 + rng.normal(0, sg, m))]); truth = dict(unit=u)
    elif kind.startswith('D:'):
        _, bgk, w, sg = kind.split(':'); w = float(w); sg = float(sg); m = int(round(w*n)); u = float(np.exp(rng.uniform(np.log(6.0), np.log(40.0))))
        bg = _background(bgk, n - m, rng)
        d = np.array(list(DEN_DOC)); pw = np.array(list(DEN_DOC.values()), float); pw /= pw.sum()
        z = u*rng.choice(d, m, p=pw)*(1 + rng.normal(0, sg, m)); x = np.concatenate([bg*(u/8.4), z]); truth = dict(unit=u, system=z)
    elif kind.startswith('NL:'):                                        # DENSE, NARROW records, like the ring and rib ingots: the bulk within
        parts = kind.split(':'); bgk = parts[1]; u = float(np.exp(rng.uniform(np.log(6.0), np.log(40.0))))   # about 1.6 octaves (the unit to three times it),
        m, sg = 0, 0.0                                                   # tens of objects per 2 %, without a system (a system: 'S:NL:...', with_system)
        nb = n - m; lo_, hi_ = np.log(u), np.log(3.0*u)
        nt = int(round(0.15*nb)); nb -= nt                               # a sparser tail as in real dense records: 3-8 piles, 1-3 % wide, holding
        kt = int(rng.integers(3, 9)); st = rng.multinomial(nt, rng.dirichlet(np.ones(kt)*2.0))     # 15 % of the background, placed log-uniformly from
        ct = np.exp(rng.uniform(hi_, hi_ + 4*np.log(2), kt)); wt = rng.uniform(0.01, 0.03, kt)      # the top of the bulk to four octaves above it
        tail = np.concatenate([c*(1 + _spread(rng, w_, s_)) for c, w_, s_ in zip(ct, wt, st)])
        if bgk == 'smooth': bg = np.exp(rng.uniform(lo_, hi_, nb))
        elif bgk == 'piles':
            k = int(rng.integers(4, 11)); share = 0.4; mp = int(round(share*nb)); sizes = rng.multinomial(mp, rng.dirichlet(np.ones(k)*2.0))
            centres = np.exp(rng.uniform(lo_, hi_, k)); cv = rng.uniform(0.01, 0.03, k)
            bg = np.concatenate([np.exp(rng.uniform(lo_, hi_, nb - mp))] + [c*(1 + _spread(rng, w_, s_)) for c, w_, s_ in zip(centres, cv, sizes)])
        else: raise ValueError(bgk)
        bg = np.concatenate([bg, tail])
        z = u*rng.choice([1.0, 1.5, 2.0, 3.0], m)*(1 + rng.normal(0, sg, m)); x = np.concatenate([bg, z]) if m else bg; truth = dict(unit=u if m else 0.0, system=z)
    else: raise ValueError(cell)
    x = x[x > 0.5]; return np.sort(record_steps(x, rng)), truth


def realistic(n, rep):
    """R@n: built from the records' own properties: a wide lognormal background (sd 1.2-1.8 in ln, centred at
    5-50 g) with a log-uniform tail (10-30 % of the bare objects), n/15 narrow piles (0.5-2 %) holding 35-75 % of the objects with centres
    drawn from the background, written as real records, 1-14 % of the objects above 5 g rounded to whole grams and 0-3 % to fives"""
    rng = _rng('RF2/R@%d/%d' % (n, rep))
    sd = rng.uniform(1.2, 1.8); mu = np.log(rng.uniform(5.0, 50.0)); share = rng.uniform(0.35, 0.75); k = max(2, n//15)
    m = int(round(share*n)); sizes = np.maximum(2, np.round(rng.dirichlet(np.ones(k)*2.0)*m)).astype(int); m = int(sizes.sum())
    nb = max(n - m, 0); nt = int(round(rng.uniform(0.1, 0.3)*nb)); bg = np.r_[rng.lognormal(mu, sd, nb - nt), np.exp(rng.uniform(mu - 3*sd, mu + 3*sd, nt))]
    centres = rng.lognormal(mu, sd, k); cv = rng.uniform(0.005, 0.02, k)
    x = np.concatenate([bg] + [c*(1 + _spread(rng, w, s)) for c, w, s in zip(centres, cv, sizes)]); x = x[x > 0.5]
    x = record_steps(x, rng)
    big = x > 5.0; r1 = big & (rng.random(len(x)) < rng.uniform(0.01, 0.14)); x[r1] = np.round(x[r1]); r5 = big & (rng.random(len(x)) < rng.uniform(0.0, 0.03)); x[r5] = np.round(x[r5]/5)*5
    x = x[x > 0.5]; return np.sort(x), dict(unit=0.0)



def realistic_calibrated(n, rep):
    """RC@n: the realistic records with piles that scale with the record, calibrated on the published records' pile profile
    (the largest 2 % pile holds 2-6 % of the objects at every size, as in 22 of the 25 published records; reproduce/21_record_facts.py): the same wide lognormal
    background with its log-uniform tail, 35-75 % of the objects in 15-50 narrow piles (0.5-2 %) whose sizes are a multinomial share of the
    record (piles of fewer than two objects join the background), centres drawn from the background, written as real records"""
    rng = _rng('RF3/R@%d/%d' % (n, rep))
    sd = rng.uniform(1.2, 1.8); mu = np.log(rng.uniform(5.0, 50.0)); share = rng.uniform(0.35, 0.75)
    k = int(rng.integers(15, 51)); w = rng.dirichlet(np.ones(k)*2.0)
    sizes = rng.multinomial(int(round(share*n)), w); sizes = sizes[sizes >= 2]; m = int(sizes.sum()); k = len(sizes)
    nb = n - m; nt = int(round(rng.uniform(0.1, 0.3)*nb)); bg = np.r_[rng.lognormal(mu, sd, nb - nt), np.exp(rng.uniform(mu - 3*sd, mu + 3*sd, nt))]
    centres = rng.lognormal(mu, sd, k); cv = rng.uniform(0.005, 0.02, k)
    x = np.concatenate([bg] + [c*(1 + _spread(rng, w_, s_)) for c, w_, s_ in zip(centres, cv, sizes)]); x = x[x > 0.5]
    x = record_steps(x, rng)
    big = x > 5.0; r1 = big & (rng.random(len(x)) < rng.uniform(0.01, 0.14)); x[r1] = np.round(x[r1]); r5 = big & (rng.random(len(x)) < rng.uniform(0.0, 0.03)); x[r5] = np.round(x[r5]/5)*5
    x = x[x > 0.5]; return np.sort(x), dict(unit=0.0)

def narrow(n, rep):
    """E3@n: a narrow lognormal record (log-sd 0.15, a span of about 0.8 in log)"""
    rng = _rng('EC1/E3@%d/%d' % (n, rep)); x = rng.lognormal(np.log(15.0), 0.15, n); return np.sort(record_steps(x, rng)), dict(unit=0.0)


def humps_on_flat(rep, n=900):
    """hf: the L2 humps (3-6 at log-uniform centres, widths 3-15 %, 60 % of the objects) on a log-uniform background over 8 octaves"""
    # n = 900: the stream key without the size
    rng = _rng('HF1/%d' % rep if n == 900 else 'HF1/%d/%d' % (n, rep)); k = int(rng.integers(3, 7)); c = np.exp(rng.uniform(np.log(2.0), np.log(400.0), k))
    nk = np.maximum(2, np.round(rng.dirichlet(np.ones(k)*2.0)*0.6*n)).astype(int); cv = rng.uniform(0.03, 0.15, k)
    x = [np.exp(rng.uniform(np.log(1.0), np.log(256.0), max(n - int(nk.sum()), 0)))]
    for j in range(k): x.append(c[j]*np.exp(_spread(rng, cv[j], nk[j])))
    x = np.concatenate(x); x = x[x > 0.5]; return np.sort(record_steps(x, rng)), dict(unit=0.0)


def gate(fam, rep):
    """the recording-practice families: flat_std@n (flat in log over 2.5-4 octaves from 2-20, one decimal), flat_ties@n
    (flat in log 8-85 written to whole units: heavy ties), round (multiples of ten, 50-500), g1 (whole units 1.3-14), tz (one decimal,
    1.3-14), mix (mixed precision by magnitude, a third above 5 written whole), dense<w> (3000 objects, a system holding w %, one decimal)"""
    rng = _rng('GL/%s/%d' % (fam, rep))
    if fam.startswith('flat'):
        kind, nn = fam.split('@'); nn = int(nn)
        if kind == 'flat_std': span = rng.uniform(2.5, 4.0)*LOG2; lo = np.log(rng.uniform(2, 20)); return np.round(np.exp(lo + rng.uniform(0, span, nn)), 1)
        return np.round(np.exp(np.log(8) + rng.uniform(0, np.log(85/8), nn)), 0)
    if fam == 'round': return np.round(np.exp(rng.uniform(np.log(50), np.log(500), 300))/10)*10
    if fam == 'g1': return np.round(np.exp(rng.uniform(np.log(1.3), np.log(14), 150)), 0)
    if fam == 'tz': return np.round(np.exp(rng.uniform(np.log(1.3), np.log(14), 150)), 1)
    if fam == 'mix':
        y = np.exp(rng.uniform(np.log(0.6), np.log(600), 300)); x = np.where(y < 10, np.round(y, 2), np.where(y < 100, np.round(y, 1), np.round(y, 0)))
        w = (y > 5) & (rng.random(len(y)) < 1/3); x[w] = np.round(y[w], 0); return x
    if fam.startswith('dense'):
        w = int(fam[5:])/100; rng = _rng('DP/%g/%d/%d' % (w, 1 + rep//15, rep % 15)); n = 3000
        u = np.exp(rng.uniform(np.log(6), np.log(40))); m = int(w*n); lat = u*rng.choice([1/3, 1/2, 1, 2, 3, 5], m)*(1 + rng.normal(0, .01, m))
        lo, hi = np.log(lat.min()) - .1, np.log(lat.max()) + .1
        return np.round(np.r_[np.exp(rng.uniform(lo, hi, n - m)), lat], 1), float(u)
    raise ValueError(fam)


def two_humps(n, rep, ratio=None):
    """H2@n: two humps at ratio 2 or 3 (alternating; centres c and r c, widths 3-10 %, 40 % of the objects) on a lognormal background.
    H2r@n (ratio='random'): the ratio log-uniform in 1.1-4"""
    if ratio == 'random':
        rng = _rng('NF/H2r/%d' % rep); c = np.exp(rng.uniform(np.log(3), np.log(100))); r = np.exp(rng.uniform(np.log(1.1), np.log(4)))
    else:
        rng = _rng('NF/H2@%d/%d' % (n, rep)); c = np.exp(rng.uniform(np.log(3), np.log(100))); r = (2, 3)[rep % 2]
    m = int(.4*n); m1 = int(rng.uniform(.3, .7)*m)
    x = np.concatenate([_bg(n - m, rng), c*(1 + _spread(rng, rng.uniform(.03, .10), m1)), r*c*(1 + _spread(rng, rng.uniform(.03, .10), m - m1))])
    x = x[x > .5]; return np.sort(record_steps(x, rng)), dict(unit=0.0)


def flat_wide(n, rep):
    """flatwide@n: flat in log over 8-15 octaves from 0.6-5, written as real records (the span of the real records)"""
    rng = _rng('FW/flatwide@%d/%d' % (n, rep)); s = rng.uniform(8, 15); lo = np.exp(rng.uniform(np.log(.6), np.log(5))); x = lo*2**rng.uniform(0, s, n)
    return np.sort(record_steps(x, rng)), dict(unit=0.0)


def mixed_widths(n, rep):
    """mixed@n: no system; 40 % a lognormal background, 35 % in 2-4 humps (log-sd 8-15 %), 25 % in 3-6 sharp piles (0.5-1 %), all
    placed independently (structure at widths a factor ~15 apart: the level family for a null with one resolution)"""
    rng = np.random.default_rng([zlib.crc32(b'mixed'), n, rep]); sd = rng.uniform(.6, 1.2); mu = np.log(15.0); nb = int(round(.4*n)); parts = [rng.normal(mu, sd, nb)]
    centre = lambda: rng.uniform(mu - 1.2*sd, mu + 1.2*sd); nh, npl = int(round(.35*n)), n - nb - int(round(.35*n)); kh, kp = int(rng.integers(2, 5)), int(rng.integers(3, 7))
    for m in np.diff(np.r_[0, np.sort(rng.choice(np.arange(1, nh), kh - 1, replace=False)), nh]): parts.append(centre() + _spread(rng, rng.uniform(.08, .15), m))
    for m in np.diff(np.r_[0, np.sort(rng.choice(np.arange(1, npl), kp - 1, replace=False)), npl]): parts.append(centre() + _spread(rng, rng.uniform(.005, .01), m))
    x = np.exp(np.concatenate(parts)); return np.sort(record_steps(x[x > .5], rng)), dict(unit=0.0)


def dense_on_lines(n, rep, sd=.25, unit=3.05):
    """denseL@n: a dense record with a system: a smooth bell of log-sd sd around 15 g (80 %) and 20 % on the multiples of the unit that
    belong to the line set and fall within two sd (3.05 g: 3, 4, 5, 6, 8 times), log-sd 1 %"""
    from .lines import log_lines
    rng = np.random.default_rng([int(sd*100), n, rep, 77]); mu = np.log(15.0); m = int(round(.2*n)); L = np.log(unit) + log_lines('core')
    L = L[(L > mu - 2*sd) & (L < mu + 2*sd)]; parts = [rng.normal(mu, sd, n - m), rng.choice(L, m) + rng.normal(0, .01, m)]
    return np.sort(record_steps(np.exp(np.concatenate(parts)), rng)), dict(unit=unit)


def system_and_free_piles(n, rep, parts=False):
    """SP@n: one planted system (20 %, the documented denominations, 1 % scatter) among free tight piles (40 % in 4-10 piles at random
    places, scatter 1-3 %) on the lognormal background: the hard case for a further-system test"""
    rng = np.random.default_rng([4242, rep]); u = float(np.exp(rng.uniform(np.log(6), np.log(40)))); m = int(.2*n); d = np.array(list(DEN_DOC)); pw = np.array(list(DEN_DOC.values()), float); pw /= pw.sum()
    k = int(rng.integers(4, 11)); mk = int(.4*n); nk = np.maximum(2, np.round(rng.dirichlet(np.ones(k)*2)*mk)).astype(int); c = np.exp(rng.uniform(np.log(2.0), np.log(400.0), k)); cv = rng.uniform(.01, .03, k)
    x = [rng.lognormal(np.log(15.), rng.uniform(.6, 1.2), max(n - m - int(nk.sum()), 0))]
    for j in range(k): x.append(c[j]*(1 + _spread(rng, cv[j], nk[j])))
    x = np.concatenate(x)*(u/8.4); y = u*rng.choice(d, m, p=pw)*(1 + rng.normal(0, .01, m))
    if parts: return x, y, u                                                 # (the background with its free piles, the system's objects, the unit: for a copied background)
    x = np.concatenate([x, y]); x = x[x > .5]; return np.sort(record_steps(x, rng)), dict(unit=u)


def two_sites(n, rep, shift):
    """TS<pct>@n: ONE standard kept at two places whose versions differ by shift (each object's place drawn with equal chances): 30 %
    of the objects on the documented denominations, 1 % scatter, lognormal background.  One unit system, but not one lattice: the
    stated limit of the further-system step"""
    rng = np.random.default_rng([77, rep]); m = int(round(.3*n)); u = float(np.exp(rng.uniform(np.log(6.0), np.log(40.0)))); d = np.array(list(DEN_DOC)); pw = np.array(list(DEN_DOC.values()), float); pw /= pw.sum()
    site = np.where(rng.random(m) < .5, 1.0, 1.0 + shift)
    x = np.concatenate([_bg(n - m, rng)*(u/8.4), u*site*rng.choice(d, m, p=pw)*(1 + rng.normal(0, .01, m))]); return np.sort(record_steps(x[x > .5], rng)), dict(unit=u, u2=0.0, shift=shift)


def two_systems(rep, n=300, share=.15, sg=.01):
    """two: two planted systems (units u1 log-uniform 6..40, u2 = u1 x r, r log-uniform 1.05..8, each 15 % of 300 objects, denominations
    1/3 1/2 1 2 3 5, 1 % scatter) on the lognormal background"""
    rng = _rng('TWO/%d' % rep); u1 = np.exp(rng.uniform(np.log(6), np.log(40))); r = np.exp(rng.uniform(np.log(1.05), np.log(8)))
    u2 = u1*r; m = int(share*n); bg = _bg(n - 2*m, rng)*(u1/8.4)
    x = np.concatenate([bg, u1*rng.choice(DEN, m)*(1 + rng.normal(0, sg, m)), u2*rng.choice(DEN, m)*(1 + rng.normal(0, sg, m))])
    x = x[x > .5]; return np.sort(record_steps(x, rng)), dict(unit=float(u1), u2=float(u2), r=float(r))


_GATE_CELL = {'L2': 'L2@900', 'Pf2': 'P:flat:0.2:0.01@300', 'Pf1': 'P:flat:0.1:0.01@300', 'Ph': 'P:humps:0.2:0.01@900'}

FAMILIES = {
    'L1@<n>': 'smooth: a lognormal background', 'L2@<n>': 'humps: 3-6 concentrations, widths 3-15 %, 60 % of the objects',
    'L3@<n>': 'clumps of 2-5 nearly tied values', 'L4@<n>': 'corrosion: L1 or L2 with a one-sided loss of 0-5 %',
    'L5@<n>': 'a rounding habit: whole units, a third rounded to fives', 'L6@<n>': 'tight piles: 4-10 piles of 1-3 %, 40 % of the objects',
    'P:<flat|humps|piles|real>:<share>:<scatter>@<n>, D:...': 'one planted system on a smooth, humped, piled or realistic background',
    'R900, R300': 'realistic piles (built from the records\' properties) at n 900, 300', 'E3': 'a narrow lognormal record (n 900)',
    'hf': 'humps on a flat background over 8 octaves (n 900)', 'flat_std@<n>, flat_ties@<n>': 'flat, one decimal / whole units (ties)',
    'round, g1, tz, mix': 'multiples of ten / whole units / one decimal / mixed precision', 'coarse': 'Pf2 written to whole units',
    'dense10, dense20': '3000 objects, a system holding 10 / 20 %', 'H2@<n>, H2r@<n>': 'two humps at ratio 2 or 3 / at a random ratio 1.1-4',
    'flatwide@<n>': 'flat over 8-15 octaves', 'SP@<n>': 'one system among free tight piles', 'TS<pct>@<n>': 'one standard at two places <pct> % apart', 'mixed@<n>': 'no system: humps and sharp piles placed independently on a background',
    'denseL@<n>': 'a dense bell with 20 % on the multiples 3-8 of a 3.05 g unit', 'two': 'two planted systems', 'L2, Pf2, Pf1, Ph': 'L2@900, P:flat:0.2:0.01@300, P:flat:0.1:0.01@300, P:humps:0.2:0.01@900'}


def with_system(cell, rep):
    """THE POWER DESIGN: 'S:<family>:<share>:<scatter>@n' = a record of the level family <family> (any of the level grid,
    'a:' one-sided, the dense 'NL:...' included), as drawn, of n - m objects, with a system of m = share*n objects added: a unit drawn
    log-uniformly between the background's lower and upper quartiles, 4-8 denominations of the Ur appendix (DEN_DOC) drawn by their
    frequencies among those that fall within the record's 5-95 % span (so that the system lies within the record), the objects spread
    over them by the same frequencies, each object off its denomination by a normal relative scatter, written
    as published values are (record_steps).  The same design for every family; nothing shaped by any null."""
    head, n = cell.split('@'); n = int(n); parts = head.split(':'); w, sg = float(parts[-2]), float(parts[-1]); fam = ':'.join(parts[1:-2])
    m = int(round(w*n)); bg, _ = record('%s@%d' % (fam, n - m), rep); rng = _rng('S/%s/%d' % (cell, rep))
    q = np.log(bg); u = float(np.exp(rng.uniform(np.quantile(q, .25), np.quantile(q, .75))))
    lo, hi = np.exp(np.quantile(q, .05)), np.exp(np.quantile(q, .95))       # the system lies within the record: 4-8 Ur denominations among
    d = np.array(list(DEN_DOC)); f = np.array(list(DEN_DOC.values()), float); ok = (u*d >= lo) & (u*d <= hi)   # those inside its 5-95 % span,
    d, f = d[ok], f[ok]; k = min(len(d), int(rng.integers(4, 9)))           # drawn without replacement by their frequencies, the objects spread
    pick = rng.choice(len(d), k, replace=False, p=f/f.sum()); d, f = d[pick], f[pick]      # over them by the same frequencies
    z = u*rng.choice(d, m, p=f/f.sum())*(1 + rng.normal(0, sg, m)); z = record_steps(z[z > 0.5], rng)
    return np.sort(np.concatenate([bg, z])), dict(unit=u, system=z)


def record(family, rep):
    """(values sorted and > 0.5, truth) of one record of a family (FAMILIES).  'a:<family>': the same family with one-sided free
    piles and humps, 'r:<family>': with ragged ones (_spread); the planted systems' scatter stays a bell"""
    global _SHAPE
    if family.startswith(('a:', 'r:')):
        _SHAPE = 'skew' if family[0] == 'a' else 'ragged'
        try: return record(family[2:], rep)
        finally: _SHAPE = 'bell'
    f = family
    if f.startswith('S:'): return with_system(f, rep)
    if f in _GATE_CELL: x, tr = lp(_GATE_CELL[f], rep)
    elif f[:2] in ('L1', 'L2', 'L3', 'L4', 'L5', 'L6') or f.startswith(('P:', 'D:', 'NL:')): x, tr = lp(f, rep)
    elif f in ('R900', 'R300'): x, tr = realistic(int(f[1:]), rep)
    elif f.startswith('R@'): x, tr = realistic(int(f[2:]), rep)
    elif f.startswith('RC@'): x, tr = realistic_calibrated(int(f[3:]), rep)
    elif f in ('E3', 'E3@900'): x, tr = narrow(900, rep)
    elif f == 'hf': x, tr = humps_on_flat(rep)
    elif f.startswith('hf@'): x, tr = humps_on_flat(rep, int(f[3:]))
    elif f == 'coarse': x, tr = lp('P:flat:0.2:0.01@300', rep); x = np.round(x[x > 8]); x = x[x >= 8]
    elif f.startswith('H2r@'): x, tr = two_humps(int(f[4:]), rep, 'random')
    elif f.startswith('H2@'): x, tr = two_humps(int(f[3:]), rep)
    elif f.startswith('flatwide@'): x, tr = flat_wide(int(f[9:]), rep)
    elif f == 'two': x, tr = two_systems(rep)
    elif f.startswith('SP@'): x, tr = system_and_free_piles(int(f[3:]), rep)
    elif f.startswith('TS'): a, b = f[2:].split('@'); x, tr = two_sites(int(b), rep, int(a)/100.0)
    elif f.startswith('mixed@'): x, tr = mixed_widths(int(f[6:]), rep)
    elif f.startswith('denseL@'): x, tr = dense_on_lines(int(f[7:]), rep)
    elif f.startswith('dense'): x, u = gate(f, rep); tr = dict(unit=u)
    else: x = gate(f, rep); tr = dict(unit=0.0)
    x = np.asarray(x, float); return np.sort(x[x > .5]), tr
