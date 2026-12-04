"""THE PAPER'S TABLES: every table body of the paper and its supplement from the saved results (no study is run), one file a table, each a complete
tabular (booktabs) for \\input.  -> ../output/tab_*.tex   (--out: another folder)

    tab_real        the published records at the three levels of reading (read, levels) with the documented-unit check (declared.match)
    tab_firm        how firm each first reading is: the paper's one-column table (stability, sensitivity); tab_firm_full: with the
                    p-value, the record's own width, placebo lines and surrogates (the supplement)
    tab_size        the level at every size (level, level_bell, level_ragged, copy_level, level_pattern_jitter, copy_level_pattern_jitter)
    tab_further     the further system on simulated records (systems)
    tab_mixtures    the further system on mixtures of real records (mixtures, read)
    tab_written     the condition of use of the written values (written)
    tab_surrogates  each record's own surrogates (surrogates, read)
    tab_carriers    the lines that carry each reading (carriers, read)
    tab_compare     the published records read by this test, by pattern jitter and by the four quantogram tests (read,
                    read_pattern_jitter, baselines)
    tab_told        the quantogram tests told the unit, beside this test told the same (told): the level families and the cells
                    of the final power design at 300 objects

Conventions.  The records are read with 1999 copies (01_read), the simulated records with 199.  A record is read when p <= .05 (one
seed: with serial copies every decision is the same at every seed; no seed study).  p: three decimals; shares: two decimals where every
cell of a table has the same number of records, counts read/records otherwise.  Bold in a level cell: more rejections than a test of
level .05 makes (above .05 + 1.96 sqrt(.05 .95/n)).  A result that is missing is warned about and its cells are dashes (a table whose
own result is missing is not written); a record without a regional series has dashes in those columns.  The records: declared.DECLARED,
then declared.BESIDE (and SET_ASIDE, empty), then declared.CONSTRUCTED."""
from _common import *
import json
import importlib, re, zlib
from fractions import Fraction

CFG = Config(); ALPHA = .05
SIZES = importlib.import_module('03_level').SIZES; FAMILIES = importlib.import_module('03_level').FAMILIES; PILED = importlib.import_module('03_level').PILED
ONE = importlib.import_module('05_systems').ONE; REGION = importlib.import_module('07_levels').REGION
FORMS = importlib.import_module('02_stability').FORMS; SETTINGS = list(importlib.import_module('06_sensitivity').FORMS)
MEDIANS = importlib.import_module('15_written').MEDIANS; GATE = importlib.import_module('15_written').GATE
FLAGGED = []                              # (no record is flagged: the bin widths of 1 and 4 % are a sensitivity check, reported beside)
MEASURE = {'g': ('g', 1.0), 'cm': ('cm', 1.0), '0.1 ft': ('ft', .1), 'grains': ('gr', 1.0)}       # records.json unit -> (printed, factor)
FAMILY = {'flat_std': 'flat', 'flatwide': 'flat, wide', 'L1': 'smooth', 'L2': 'broad humps', 'L6': 'tight piles', 'H2r': 'two humps',
          'hf': 'humps on a flat background', 'R': 'realistic piles', 'RC': 'realistic piles, calibrated', 'mixed': 'mixed widths',
          'NL:smooth': 'dense, smooth', 'NL:piles': 'dense, piles'}
ORDER = ['flat_std', 'flatwide', 'L1', 'L2', 'L6', 'H2r', 'hf', 'R', 'RC', 'mixed']                # the ten families of 03_level, in the tables' order
CELL = {'D:flat:0.2:0.01@300': r'smooth, a fifth, 1\,\% scatter', 'D:flat:0.1:0.01@300': r'smooth, a tenth, 1\,\% scatter', 'D:flat:0.2:0.03@300': r'smooth, a fifth, 3\,\% scatter',
        'D:humps:0.2:0.02@300': r'broad humps, a fifth, 2\,\% scatter', 'SP@300': r'among free tight piles, a fifth, 1\,\% scatter',
        'TS2@300': r'the two versions 2\,\% apart', 'TS5@300': r'the two versions 5\,\% apart', 'two': r'15\,\% each, the units at a ratio of 1.05--8'}      # the cells of 05_systems
COMPARE = [('kendall_all', 'Kendall', 'every mass'), ('cqa_all', 'jitter test (CQA)', 'every mass'), ('broadbent', 'uniform samples', 'every mass'),
           ('pakkanen', 'kernel replicas', 'every mass')]      # Table 5: every test blind, on every mass (08_baselines)
WRITTEN = {'round': 'multiples of ten', 'g1': 'whole units, values of 1.3--14', 'tz': 'one decimal, values of 1.3--14', 'mix': 'mixed precision',
           'flat_ties@300': 'whole units, flat over 8--85'}


# ---------------------------------------------------------------------------------------------------------------------- formats
def bound(n): return .05 + 1.96*np.sqrt(.05*.95/n)


def r3(p, places=3):
    """p rounded half up (a p-value of 91/2000 = .0455 is .046, not the float rounding's .045)"""
    from decimal import Decimal, ROUND_HALF_UP
    return str(Decimal(repr(round(float(p), 10))).quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP))      # (rounded to 10 places first: 9 x 0.0435 is 0.39149999... in floating point)


def pv(p): s = r3(p); return s[1:] if s[0] == '0' else '1'


def share(v): s = '%.2f' % v; return s[1:] if s[0] == '0' else '1'


def bold(s, yes): return r'\textbf{%s}' % s if yes else s


def p_read(p): return bold(pv(p), p <= ALPHA)


def count(k, n): return bold('%d/%d' % (k, n), k/n > bound(n)) if n else '--'


def num(v):
    """three significant figures (whole numbers from 1000 up)"""
    if v >= 999.5: return r3(v, 0).split('.')[0]
    return r3(v, max(0, 2 - int(np.floor(np.log10(v)))))                 # rounded half up, as the p-values


def unit(name, v, d=None):
    """v in the record's measure: three significant figures, or d decimals (those of its interval, where that needs more)"""
    m, f = MEASURE[data.meta(name)['unit']]; return r'%s\,%s' % (num(v*f) if d is None else '%.*f' % (d, v*f), m)


def interval(name, lo, hi):
    """lo--hi in the record's measure: the decimals of three significant figures, one more where the interval is narrower than five
    steps of the last place"""
    m, f = MEASURE[data.meta(name)['unit']]; d = decimals(name, lo, hi); return r'%.*f--%.*f\,%s' % (d, lo*f, d, hi*f, m)


def decimals(name, lo, hi):
    """(d3, d): the decimals of three significant figures and those the interval is printed with"""
    f = MEASURE[data.meta(name)['unit']][1]; lo, hi = lo*f, hi*f; d = max(0, 2 - int(np.floor(np.log10(hi)))); return d + bool((hi - lo)*10**d < 5)


def finer(name, r):
    """the decimals to print a unit with beside its interval r: None (three significant figures) unless the interval is printed finer"""
    f = MEASURE[data.meta(name)['unit']][1]; d = decimals(name, r['lo'], r['hi']); return d if d > max(0, 2 - int(np.floor(np.log10(r['hi']*f)))) else None


def line(l): return str(Fraction(l).limit_denominator(200))


CITE = {'petrie_gezer': 'petrie1926', 'ur': 'hafford2012', 'nippur': 'hafford2013', 'meso_mba_rest': 'ialongo2021pnas',
        'meso_eba_ebla': 'ialongo2021pnas', 'meso_eba_diyala': 'ialongo2021pnas',
        'aegean_eba': 'ialongo2021pnas', 'aegean_lba': 'ialongo2021pnas', 'harappa': 'ialongo2021pnas', 'europe': 'ialongolago2024',
        'kaupang': 'pedersen2008', 'inset_weights': 'hadley2025ads', 'rib_roman_weights': 'rib1991',
        'agora_lead_weights': 'langcrosby1964', 'erechtheion': 'pakkanen2007', 'stone_circles_A': 'barnatt1984',
        'bronze_rings_ribs': 'kuijpers2021', 'two_hn': 'ialongo2021pnas,hafford2013'}          # the one source of each record's data, cited beside its name in the tables (the constructed record: its two)
assert set(CITE) == set(ALL), ('CITE must cover exactly the records read', set(CITE) ^ set(ALL))


ROOT_RESULTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'results')


def cite(name): return r' \citep{%s}' % CITE[name]


def short(name): return declared.NAMES[name].replace('&', r'\&') + cite(name)


def dense(name): return SHORT.get(name, declared.NAMES[name]).replace('&', r'\&') + cite(name)      # one line: the short name and the one source (Tables 3-5)


def plain(name): return declared.NAMES[name].replace('&', r'\&')       # without the sources (the paper's tables: the sources are in the supplement's record entries, S8)


def tabular(spec, head, body):
    return '\n'.join([r'\begin{tabular}{%s}' % spec, r'\toprule'] + head + [r'\midrule'] + body + [r'\bottomrule', r'\end{tabular}']) + '\n'


def row(*c): return ' & '.join(str(x) for x in c) + r' \\'


def block(text, ncol): return r'\multicolumn{%d}{@{}l}{\emph{%s}} \\' % (ncol, text)


DASH = '--'


# ---------------------------------------------------------------------------------------------------------------------- the results
class Missing(Exception):
    """a result a table cannot do without: the table is not written"""


def need(name):
    rows = studies.load(name)
    if rows is None: raise Missing('results/%s.json is missing' % name)
    return rows


WARNED = set()


def opt(name):
    """the rows of an optional result: [] (with a warning, once) when it is missing; the cells it fills are dashes"""
    rows = studies.load(name)
    if rows is None:
        if name not in WARNED: print('WARNING: results/%s.json is missing: its cells are dashes' % name, flush=True); WARNED.add(name)
        return []
    return rows


def first_steps(name, rows=None):
    """{cell: {rep: the first step}} of a study of simulated records at one seed (rows dict(job=[cell, rep, 0], steps))"""
    T = {}
    for (c, rep), D in by_record(need(name) if rows is None else rows).items():
        assert len(D) == 1, (name, c, rep)
        T.setdefault(c, {})[rep] = D[0][0]
    return T


def truths(name): return {tuple(r['job'][:2]): r['truth'] for r in need(name)}


def real(name, optional=False):
    """{record: its steps} of a study of the records at one seed (rows dict(job=[record, 0], steps))"""
    return {k[0]: D[0] for k, D in by_record(opt(name) if optional else need(name)).items()}


def forms(name):
    """{(form, record): the first step} of 02_stability and 06_sensitivity ({} when missing)"""
    return {k: D[0][0] for k, D in by_record(opt(name)).items()}


def level_counts(name, rows=None):
    """{cell: (read, records)} as 03_level and 13_copy_level print them"""
    return {c: (sum(s['p'] <= ALPHA for s in S.values()), len(S)) for c, S in first_steps(name, rows).items()}


def further_counts():
    """{cell: the counts of 05_systems} (its classification of a further reading: the other planted system, the first lattice again, neither)"""
    rows = need('systems'); truth = truths('systems'); T = {}; LVA = np.r_[symmetros.lines.log_lines(CFG.lineset), -symmetros.lines.log_lines(CFG.lineset), 0.0]
    dist = lambda u, t: float(np.min(np.abs(np.log(u/t) - LVA))) if t > 0 and u == u and u > 0 else 9.0
    for (c, rep), D in by_record(rows).items():
        st = D[0]; t1, t2 = truth[(c, rep)]; t = T.setdefault(c, dict(records=0, first=0, first_in_family=0, step_run=0, second=0, other=0, first_again=0, neither=0)); t['records'] += 1
        if st[0]['p'] > ALPHA: continue
        t['first'] += 1; t['first_in_family'] += min(dist(st[0]['unit'], t1), dist(st[0]['unit'], t2)) < .03
        if len(st) < 2: continue
        t['step_run'] += 1
        if st[1]['p'] > ALPHA: continue
        t['second'] += 1; u = st[1]['unit']; o = (t2 if dist(st[0]['unit'], t1) <= dist(st[0]['unit'], t2) else t1) if t2 else 0.0
        if t2 and dist(u, o) < .03 and dist(u, o) <= dist(u, t1 + t2 - o): t['other'] += 1
        elif min(dist(u, t1), dist(u, t2)) < .03: t['first_again'] += 1
        else: t['neither'] += 1
    return T


def mixture_counts():
    """{(kind, a, b): the counts of 16_mixtures} (each parent's lattice: the unit read on the parent alone, results/read.json)"""
    U = {r['job'][0]: r['steps'][0]['unit'] for r in need('read') if r['steps'][0]['p'] <= ALPHA}; T = {}
    LVA = np.r_[symmetros.lines.log_lines(CFG.lineset), -symmetros.lines.log_lines(CFG.lineset), 0.0]; dist = lambda u, v: float(np.min(np.abs(np.log(v/u) - LVA))) if u == u and v == v and u > 0 and v > 0 else 9.0
    fam = lambda u, v: u == u and v == v and u > 0 and v > 0 and analysis.same_family(u, v, .03, CFG)
    for r in need('mixtures'):
        a, b = r['job'][:2]; st = r['steps']; ua, ub = U.get(a, float('nan')), U.get(b, float('nan')); same = (a, b) in declared.MIXED_SAME
        kind = 'one standard' if same else 'commensurable' if fam(ua, ub) else 'two standards'
        t = T.setdefault((kind, a, b), dict(mixtures=0, first=0, first_a=0, first_b=0, step_run=0, second=0, other=0, first_again=0, neither=0)); t['mixtures'] += 1
        if st[0]['p'] > ALPHA: continue
        u = st[0]['unit']; t['first'] += 1; ia, ib = fam(ua, u), fam(ub, u); t['first_a'] += ia; t['first_b'] += ib and not ia
        if len(st) < 2: continue
        t['step_run'] += 1
        if st[1]['p'] > ALPHA: continue
        t['second'] += 1; v = st[1]['unit']; o = ub if ia else ua if ib else float('nan')
        if not same and fam(o, v) and dist(o, v) <= dist(u, v): t['other'] += 1
        elif fam(u, v) or fam(ua, v) or fam(ub, v): t['first_again'] += 1
        else: t['neither'] += 1
    return T


def surrogate_counts(optional=False):
    """{record: {kind: (rejected, surrogates)}} as 10_surrogates prints them, and Ur's hump surrogates under the quantogram tests"""
    rows = opt('surrogates') if optional else need('surrogates'); T = {}
    for r in rows: t = T.setdefault(r['job'][1], {}).setdefault(r['job'][0], [0, 0]); t[0] += r['p'] <= ALPHA; t[1] += 1
    U = [r for r in rows if 'kendall' in r]
    return T, dict(n=len(U), kendall=sum(r['kendall'] <= ALPHA for r in U), cqa=sum(r['cqa'] <= ALPHA for r in U), ours=sum(r['p'] <= ALPHA for r in U))


def groups(R):
    """the three groups of records reported, each in the order of its first p ([] for an empty group); records without a reading
    in R are warned about and left out"""
    out = []
    for title, names in (('The published records', declared.DECLARED), ('Beside the set', declared.BESIDE + declared.SET_ASIDE), ('Constructed', declared.CONSTRUCTED)):
        lost = [n for n in names if n not in R]
        msg = 'WARNING: no reading for %s: left out' % ', '.join(lost)
        if lost and msg not in WARNED: print(msg, flush=True); WARNED.add(msg)
        out.append((title, sorted([n for n in names if n in R], key=lambda n: R[n][0]['p'])))
    return out


# ---------------------------------------------------------------------------------------------------------------------- the tables
def check(name, named):
    """the documented-unit check of a named unit, as text: agrees / not, with the documented value and the line it is taken at
    (declared.match against declared.UNITS)"""
    ok, text = declared.match(name, named)
    if ok is None: return 'none documented'
    mu, f = MEASURE[data.meta(name)['unit']]
    def one(text):
        m = re.match(r'^(\S+) x (\S+) \(', text); return m.group(2), '--'.join('%g' % round(float(v)*f, 6) for v in m.group(1).split('-'))
    if not ok: return r'not: $%s\times$ %s\,%s' % (*one(text), mu)
    fits = [one(t) for u in declared.UNITS[name] for a, t in [declared.match(name, named, units=[u])] if a]      # every documented unit the named unit fits (a record of two standards: both)
    fits = sorted(set(fits), key=lambda d: -float(d[1].split('--')[0]))[::-1] if len(fits) > 1 else fits
    return '; '.join(r'$%s\times$ %s\,%s' % (d, v, mu) for d, v in fits)      # the column 'agrees with': the line and the documented value


def tab_real():
    """the records at the three levels: level 1 blind with the general set (read); level 2 blind with the region's own series and
    level 3 the region's series with the documented unit given (levels, 07_levels.REGION).  A record with no region (not in REGION)
    has dashes at levels 2 and 3; a record whose region has no series of its own (line set 'core': the stone circles) has only level 3"""
    R = real('read'); LV = opt('levels'); L = {(k[1], k[2]): D[0][0] for k, D in by_record(LV).items() if k[0] == 'real'}; body = []

    def chance(name):
        """the chance that a unit drawn at random (log-uniform over the units the test searches for the record) passes the
        documented-unit check: how much an agreement says"""
        if not declared.UNITS.get(name): return ''
        x = data.load(name); rng = np.random.default_rng(zlib.crc32(name.encode())); lo, hi = np.log(x.min()*CFG.unit_from), np.log(x.max())
        return '%.0f\\,\\%%' % (100*np.mean([declared.match(name, float(np.exp(v)))[0] for v in rng.uniform(lo, hi, 4000)]))

    def likely(name, u):
        """a record that is not read: its most likely unit, given as the unit of the same lattice nearest the documented unit where
        one is documented (the profile's maximum is a lattice, not a unit), otherwise as found"""
        doc = declared.UNITS.get(name); return symmetros.unit.alias(u, float(np.sqrt(doc[0][0]*doc[0][1])), CFG) if doc else u

    UI = json.load(open(os.path.join(ROOT_RESULTS, 'unit_intervals.json'))) if os.path.exists(os.path.join(ROOT_RESULTS, 'unit_intervals.json')) else {}

    def named_with_interval(name, v, key=None):
        """the unit named and, in a smaller type, its 95 % resampling interval (27_unit_intervals: results/unit_intervals.json)"""
        r = UI.get(key or name)
        if not r: return unit(name, v)
        m, f = MEASURE[data.meta(name)['unit']]; d = decimals(name, r['lo'], r['hi'])
        return r'%s {\scriptsize %.*f--%.*f}' % (unit(name, v, d), d, r['lo']*f, d, r['hi']*f)      # the unit named to the decimals of its interval

    def system(name, label, n, s):
        rd = s['p'] <= ALPHA; other = rd and abs(np.log(s['unit']/s['named'])) > 1e-6
        c = [label, n, p_read(s['p']), named_with_interval(name, s['named']) if rd else '(%s)' % unit(name, likely(name, s['unit'])), unit(name, s['unit']) if other else '', check(name, s['named']) if rd else '', chance(name) if rd else '']
        for lvl in (2, 3):
            q = L.get((name, lvl))                                  # (None: no region, no series of its own at level 2, or the result missing: a dash)
            c.append(DASH if q is None else p_read(q['p']))
            if lvl == 2: c.append(DASH if q is None else unit(name, q.get('named') or q['unit']) if q['p'] <= ALPHA else '(%s)' % unit(name, likely(name, q['unit'])))      # the unit named, as at level 1; not read: the most likely, in parentheses
        return row(*c)

    for i, (title, names) in enumerate(groups(R)):
        if not names: continue
        body += ([r'\midrule'] if i else []) + [block(title, 10)]
        for name in names:
            body.append(system(name, dense(name) + (r'$^\dagger$' if name in FLAGGED else ''), len(data.load(name)), R[name][0]))
            if name in declared.CONSTRUCTED and len(R[name]) > 1:
                s = R[name][1]; rd = s['p'] <= ALPHA; other = rd and abs(np.log(s['unit']/s['named'])) > 1e-6
                body.append(row(r'\quad its further system', '', p_read(s['p']), named_with_interval(name, s['named'], name + ' further') if rd else '', unit(name, s['unit']) if other else '', check(name, s['named']) if rd else '', chance(name) if rd else '', '', '', ''))
    head = [" & & \\multicolumn{5}{c}{blind} & \\multicolumn{2}{c}{the region's series} & told the unit \\\\", r'\cmidrule(lr){3-7}\cmidrule(lr){8-9}\cmidrule(l){10-10}',
            row('record', 'objects', '$p$', 'unit named', 'unit found', 'agrees with', 'by chance', '$p$', 'unit', '$p$')]
    D = [n for n in declared.DECLARED if n in R]; S = {lvl: [n for n in D if (R[n][0] if lvl == 1 else L.get((n, lvl), dict(p=9)))['p'] <= ALPHA] for lvl in (1, 2, 3)}
    print('tab_real: of the declared %d, read at level 1: %d, at level 2: %d of %d, at level 3: %d of %d; the regions (07_levels.REGION) not in results/levels.json: %s' % (
        len(D), len(S[1]), len(S[2]), sum((n, 2) in L for n in D), len(S[3]), sum((n, 3) in L for n in D),
        [n for n in REGION if (n, 3) not in L] or 'none'))
    return tabular('@{}lrrllllrlr@{}', head, body)


def tab_firm(full=False):
    """how firm each first reading is.  The paper's table (one column wide): p with the bins at 1 % and 4 %, changed settings read;
    full=True (the supplement): also the p-value, p at the record's own width, the placebo lines, the record's own surrogates.  A missing study:
    dashes in its columns"""
    R = real('read'); ST = forms('stability'); SE = forms('sensitivity'); PL = {r['job'][1]: r for r in opt('placebo') if r['job'][0] == 'real'}; SU, _ = surrogate_counts(optional=True); body = []
    nc = 9 if full else 4

    def records(names):
        for name in names:
            ks = [SE[(f, name)]['p'] <= ALPHA for f in SETTINGS if (f, name) in SE]; k = '%d/%d' % (sum(ks), len(SETTINGS)) if len(ks) == len(SETTINGS) else DASH
            su = SU.get(name); lab = dense(name)      # the names of the paper's Table 3 (tab_real), in both forms + (r'$^\dagger$' if name in FLAGGED else '')
            bins = [p_read(ST[(f, name)]['p']) if (f, name) in ST else DASH for f in FORMS]
            if full: body.append(row(lab, p_read(R[name][0]['p']), *bins, k, pv(PL[name]['p_mean']) if name in PL else DASH, *([count(*su[kd]) if kd in su else DASH for kd in ('flat', 'humps')] if su else [DASH, DASH])))
            else: body.append(row(lab, *bins[:2], k))
    for i, (title, names) in enumerate(groups(R)[:2]):
        if names: body += ([r'\midrule'] if i else []) + [block(title, nc)]; records(names)
    if full:
        head = [r' & & \multicolumn{3}{c}{$p$ with the bins at} & settings & placebo & \multicolumn{2}{c}{own surrogates read} \\', r'\cmidrule(lr){3-5}\cmidrule(l){8-9}',
                row('record', '$p$', r'1\,\%', r'4\,\%', 'own width', 'read', 'lines, $p$', 'flat', 'humped')]
        return tabular('@{}lrrrrrrrr@{}', head, body)
    head = [r' & \multicolumn{2}{c}{$p$, bins of} & settings \\', r'\cmidrule(lr){2-3}', row('record', r'1\,\%', r'4\,\%', 'read')]
    return tabular('@{}lrrr@{}', head, body)


SHORT = {'meso_mba_rest': 'Mesopotamia MBA, other sites', 'meso_mba': 'Mesopotamia MBA, whole', 'meso_eba': 'Mesopotamia EBA, whole', 'rib_roman_weights': 'Roman Britain',
         'agora_lead_weights': 'Athenian Agora', 'ans_aes_grave_rome': 'Rome, cast coins', 'british_irish_gold': 'British and Irish gold', 'bronze_rings_ribs': 'ring and rib ingots',
         'erechtheion': 'Erechtheion', 'stone_circles_A': 'stone circles'}        # shorter names for the one-column table


def tab_size():
    """the level at every size: 03_level (one-sided, symmetric, ragged piles), 13_copy_level (records replaced by a copy), and pattern
    jitter on the one-sided piles and on the copies; a block whose result is missing is left out (with a warning)"""
    blocks = [('Piles and humps one-sided', 'level', 'a:'), ('Piles and humps symmetric', 'level_bell', ''), ('Piles ragged', 'level_ragged', 'r:'),
              ('Records replaced by one of their own copies', 'copy_level', ''), ('Pattern jitter, one-sided piles', 'level_pattern_jitter', 'a:'),
              ('Pattern jitter, records replaced by a copy', 'copy_level_pattern_jitter', '')]
    body = []
    for title, name, pre in blocks:
        rows = opt(name)
        if not rows: continue
        T = level_counts(name, rows); cell = lambda f, n: '%s%s@%d' % (pre if f in PILED else '', f, n); fams = [f for f in ORDER if any(cell(f, n) in T for n in SIZES)]
        extra = set(T) - {cell(f, n) for f in fams for n in SIZES}
        if extra: print('WARNING: tab_size: cells of results/%s.json not in the table: %s' % (name, sorted(extra)), flush=True)
        body += ([r'\midrule'] if body else []) + [block(title, 7)]
        for f in fams:
            c = [T.get(cell(f, n)) for n in SIZES]; body.append(row(FAMILY[f], *[count(*t) if t else DASH for t in c], count(sum(t[0] for t in c if t), sum(t[1] for t in c if t))))
        col = [[T[cell(f, n)] for f in fams if cell(f, n) in T] for n in SIZES]; k, m = sum(t[0] for t in T.values()), sum(t[1] for t in T.values())
        body.append(row('all', *[count(sum(t[0] for t in c), sum(t[1] for t in c)) if c else DASH for c in col], count(k, m)))
        print('tab_size: %-44s read %d of %d (%.3f)' % (title, k, m, k/m))
    if not body: raise Missing('no level result (level, level_bell, level_ragged, copy_level and their pattern-jitter forms)')
    return tabular('@{}lrrrrrr@{}', [row('objects', *SIZES, 'all')], body)


def tab_further():
    T = further_counts(); cols = ['records', 'first', 'step_run', 'second']; body = []
    name = lambda c: c[2:] if c.startswith('c:') else c
    zero = dict(records=0, first=0, first_in_family=0, step_run=0, second=0, other=0, first_again=0, neither=0)
    for c in ONE + ['two']:
        if c not in T: print('WARNING: tab_further: no records of %s in results/systems.json' % c, flush=True); T[c] = dict(zero)

    def line_of(label, t, other): return row(label, *[t[q] for q in cols], t['other'] if other else DASH, t['first_again'], t['neither'])
    one = [c for c in ONE if not c.startswith('TS')]; body.append(block('One system (a further reading is false)', 8))
    for c in one: body.append(line_of(CELL[name(c)], T[c], False))
    S = {q: sum(T[c][q] for c in one) for q in zero}; body.append(line_of('all', S, False))
    body += [r'\midrule', block('One standard at two places', 8)] + [line_of(CELL[c], T[c], False) for c in ONE if c.startswith('TS')]
    body += [r'\midrule', block('Two systems', 8), line_of(CELL['two'], T['two'], True)]
    head = [r' & & first & reached & further & \multicolumn{3}{c}{of which} \\', r'\cmidrule(l){6-8}', row('', 'records', 'read', 'the step', 'read', 'the other system', 'the first again', 'neither')]
    from scipy.stats import binomtest
    ci = binomtest(S['second'], max(S['step_run'], 1)).proportion_ci(0.95, method='exact')
    print('tab_further: one system: a further system read in %d of %d records that reached the step (exact 95 %% interval %.1f-%.1f %%); two systems: %d of %d, the other planted system %d' % (
        S['second'], S['step_run'], 100*ci.low, 100*ci.high, T['two']['second'], T['two']['step_run'], T['two']['other']))
    return tabular('@{}lrrrrrrr@{}', head, body)


def tab_mixtures():
    T = mixture_counts(); cols = ['mixtures', 'first', 'first_a', 'first_b', 'step_run', 'second', 'other', 'first_again', 'neither']; body = []
    titles = {'two standards': 'Two standards', 'commensurable': 'Two standards whose units are one lattice', 'one standard': 'One standard (a further reading is false)'}
    for kind in ('two standards', 'commensurable', 'one standard'):
        K = sorted(k for k in T if k[0] == kind)
        if not K: continue
        body += ([r'\midrule'] if body else []) + [block(titles[kind], 10)]
        for k in K: body.append(row('%s + %s' % (declared.NAMES[k[1]], declared.NAMES[k[2]]), *[T[k][q] if q != 'other' or kind != 'one standard' else DASH for q in cols]))
        S = {q: sum(T[k][q] for k in K) for q in cols}; body.append(row('all', *[S[q] if q != 'other' or kind != 'one standard' else DASH for q in cols]))
        print('tab_mixtures: %-14s' % kind, S)
    head = [r' & & \multicolumn{3}{c}{first read} & reached & further & \multicolumn{3}{c}{of which} \\', r'\cmidrule(lr){3-5}\cmidrule(l){8-10}',
            row('the two records', 'mixtures', 'all', 'the first', 'the second', 'the step', 'read', 'the other', 'the first again', 'neither')]
    return tabular('@{}lrrrrrrrrr@{}', head, body)


def tab_written():
    S = {}
    for r in need('written'): t = S.setdefault(r['job'][0], [0, 0, 0.0]); t[0] += 1; t[1] += r['steps'][0]['p'] <= ALPHA; t[2] += r['distinct']/r['n']
    n = {t[0] for t in S.values()}; assert len(n) == 1, n; n = n.pop(); body = [block('A smooth record written to whole steps, its median at', 3)]
    cellw = lambda t: [bold(t[1], t[1]/n > bound(n)), '%.2f' % (t[2]/n)] if t else [DASH, DASH]
    for m in MEDIANS: body.append(row('%d steps' % m, *cellw(S.get('median=%d' % m))))
    body += [r'\midrule', block('Recording families', 3)]
    for g in GATE: body.append(row(WRITTEN[g], *cellw(S.get(g))))
    return tabular('@{}lrr@{}', [row('', 'read, of %d' % n, 'distinct values per object')], body)


def tab_surrogates():
    T, U = surrogate_counts(); R = real('read'); names = [n for n in sorted(declared.DECLARED, key=lambda n: R[n][0]['p'] if n in R else 9) if n in T]; body = []
    if set(T) - set(names): print('WARNING: tab_surrogates: records in results/surrogates.json not declared: %s' % sorted(set(T) - set(names)), flush=True)
    for name in names: body.append(row(short(name) + (r'$^\dagger$' if name in FLAGGED else ''), *[count(*T[name][kd]) if kd in T[name] else DASH for kd in ('flat', 'humps')]))
    S = {kd: (sum(T[n][kd][0] for n in names if kd in T[n]), sum(T[n][kd][1] for n in names if kd in T[n])) for kd in ('flat', 'humps')}; body += [r'\midrule', row('all', *[count(*S[kd]) for kd in ('flat', 'humps')])]
    if U['n']: body += [r'\midrule', row("Ur's humped surrogates: Kendall's test", '', count(U['kendall'], U['n'])), row(r'\quad the jitter test', '', count(U['cqa'], U['n'])), row(r'\quad this test', '', count(U['ours'], U['n']))]
    print('tab_surrogates: flat %d of %d, humped %d of %d, together %d of %d' % (S['flat'] + S['humps'] + (S['flat'][0] + S['humps'][0], S['flat'][1] + S['humps'][1])))
    return tabular('@{}lrr@{}', [row('surrogates of', 'lattice-free', 'humped')], body)


def tab_carriers():
    C = {r['job'][0]: r for r in need('carriers')}; R = real('read'); body = []
    for _, names in groups(R):
        names = [n for n in names if n in C]
        if names and body: body.append(r'\addlinespace')
        for n in names:
            r = C[n]; body.append(row(short(n) + (r'$^\dagger$' if n in FLAGGED else ''), unit(n, r['unit']), r['lines_in_range'], r['lines_with_excess'], r['lines_for_80pc'],
                                      ', '.join('%s (%d, %.1f)' % (line(l), N, E) for l, N, E in r['top'][:3])))
    head = [r' & & \multicolumn{3}{c}{lines} & \\', r'\cmidrule(lr){3-5}', row('record', 'unit', 'in range', 'with excess', r'carrying 80\,\%', 'the three largest: line (objects, expected)')]
    return tabular('@{}lrrrrl@{}', head, body)


GREY = r'\textcolor{gray}{%s}'
CLUSTERED_300 = ['a:%s@300' % f for f in ('L2', 'L6', 'hf', 'H2r', 'R', 'RC', 'mixed')]       # the families with concentrations, at 300 objects (Fig. 5a)


def level_clustered():
    """each test's level on the families with concentrations at 300 objects, as drawn: the range of its cells, in per cent (this test
    and pattern jitter: results/level*.json; the quantogram tests: results/baselines.json)"""
    out = {}
    for k, f in (('ours', 'level'), ('pj', 'level_pattern_jitter')):
        R = opt(f) or []; v = [np.mean([r['steps'][0]['p'] <= ALPHA for r in R if r['job'][0] == c]) for c in CLUSTERED_300 if any(r['job'][0] == c for r in R)]
        if v: out[k] = '%.0f--%.0f\,\%%' % (100*min(v), 100*max(v))
    B = [r for r in (opt('baselines') or []) if r['job'][0] == 'sim']
    for k, _, _ in COMPARE:
        v = [np.mean([r[k]['p'] <= ALPHA for r in B if r['job'][1] == c]) for c in CLUSTERED_300 if any(r['job'][1] == c for r in B)]
        if v: out[k] = '%.0f--%.0f\,\%%' % (100*min(v), 100*max(v))
    return out


def tab_compare():
    """the records read by this test (read), pattern jitter (read_pattern_jitter) and the quantogram tests (baselines, 'real' rows);
    a missing result: dashes in its columns, and its counts are dashes"""
    R = real('read'); RJ = real('read_pattern_jitter', optional=True); B = {r['job'][1]: r for r in opt('baselines') if r['job'][0] == 'real'}
    K = ['ours', 'pj'] + [k for k, _, _ in COMPARE]; body = []
    have = {'ours': True, 'pj': bool(RJ), **{k: bool(B) for k, _, _ in COMPARE}}
    det = {k: [] for k in K}; agr = {k: [0, 0] for k in K}                              # over the declared set (no record flagged)

    def cell(name, k, summary):
        mu, f = MEASURE[data.meta(name)['unit']]
        if k in ('ours', 'pj'):                                       # read: the unit named; not read: the unit of the same lattice nearest the documented unit, as in Table 3
            if name not in (R if k == 'ours' else RJ): return [DASH, '']
            s = (R if k == 'ours' else RJ)[name][0]; p = s['p']; doc = declared.UNITS.get(name)
            v = s['named'] if p <= ALPHA else (symmetros.unit.alias(s['unit'], float(np.sqrt(doc[0][0]*doc[0][1])), CFG) if doc else s['unit']); text = num(v*f)
        elif name not in B or k not in B[name]: return [DASH, '']                    # (told the unit: the record has no single documented unit; or no result)
        else:
            p = B[name][k]['p']; v = B[name][k]['q']; edge = B[name][k].get('edge', False); text = 'edge' if edge else num(v*f)   # the quantum at the highest standardised value, three figures; at the window's edge, none
        if p > ALPHA: return [pv(p), '(%s)' % text] if k in ('ours', 'pj') else [GREY % pv(p), GREY % ('(%s)' % text)]
        ok = declared.match(name, v)[0]
        if ok is not None and k not in ('ours', 'pj') and edge: ok = False             # an edge maximum names no quantum: it does not agree
        if summary and name not in FLAGGED:
            det[k].append(name)
            if ok is not None: agr[k][1] += 1; agr[k][0] += bool(ok)
        out = [bold(pv(p), True) + (r'$^\dagger$' if k == 'ours' and name in FLAGGED else ''), text + ('' if ok is None else '$^{+}$' if ok else '$^{-}$')]
        return out if k in ('ours', 'pj') else [GREY % c for c in out]            # a test that does not hold its level on clustered records: its readings grey, no evidence

    G = groups(R)
    for i, (title, names) in enumerate(G[:2]):
        if not names: continue
        if i: body.append(r'\midrule')
        for name in names:
            mu = MEASURE[data.meta(name)['unit']][0]; body.append(row(dense(name) + ('' if mu == 'g' else ', ' + mu), *[c for k in K for c in cell(name, k, i == 0)]))
    n = len(G[0][1])
    lev = level_clustered()
    body += [r'\midrule', '% every record counted for every test; the quantogram tests, which do not hold their level, are not counted',
             row('read (of %d)' % (n - len(FLAGGED)), *[r'\multicolumn{2}{c}{%s}' % (len(det[k]) if have[k] and k in ('ours', 'pj') else DASH) for k in K]),
             row('unit agrees (of those read that have a documented unit, the yard included)', *[r'\multicolumn{2}{c}{%s}' % ('%d of %d' % tuple(agr[k]) if have[k] and k in ('ours', 'pj') else DASH) for k in K]),
             row(r'level on clustered records without a system, 300 objects, blind', *[r'\multicolumn{2}{c}{%s}' % lev.get(k, DASH) for k in K])]
    names_ = ['this test', 'pattern jitter'] + [t for _, t, _ in COMPARE]
    head = [row('', *[r'\multicolumn{2}{c}{%s}' % t for t in names_]),
            ''.join(r'\cmidrule(%s){%d-%d}' % ('lr' if i < len(names_) - 1 else 'l', 2 + 2*i, 3 + 2*i) for i in range(len(names_))),
            row('record', *(['$p$', 'unit']*2 + ['$p$', '$q$']*len(COMPARE)))]
    print('tab_compare: detected of %d:' % n, {k: len(det[k]) for k in K if have[k]}, ' unit agrees:', {k: '%d of %d' % tuple(agr[k]) for k in K if have[k]})
    return tabular('@{}l' + 'r@{\\enskip}l'*len(K) + '@{}', head, body)


LEADS_RECORDS = [(n, declared.NAMES[n]) for n in ('meso_mba_rest', 'meso_eba_diyala', 'ur', 'nippur', 'harappa', 'europe', 'kaupang', 'aegean_lba',
                                                   'stone_circles_A', 'inset_weights', 'petrie_gezer')]
LEADS_UNIT = {(9.2, 9.4): 'Levantine shekel', (54.0, 68.0): 'Aegean unit', (445.0, 445.0): 'mina', (27.2, 27.2): 'the yard'}


def tab_leads():
    """Supplementary table: every split of the records read in parts (26_leads: results/leads.json, leads_holm.json), one row per part:
    objects; blind, the p-value and the unit named; told the documented unit, the p-value and the unit named; Holm's adjusted p-values
    within the record (blind, told).  A part told a second unit (the Aegean wrecks and sites) has a second row for it.  Bold: read"""
    L = {(r['job'][0], None if r['job'][1] is None else tuple(r['job'][1])): r for r in need('leads')}
    H = {(h['part'], None if h['told'] is None else tuple(h['told'])): h for h in json.load(open(os.path.join(ROOT_RESULTS, 'leads_holm.json')))['holm']}
    fmt = lambda v: '1' if v >= 1 else r3(v).lstrip('0')                 # three decimals, rounded half up, as every table
    pv = lambda r: p_read(r['p'])
    adj = lambda v: bold(fmt(v), v <= ALPHA)                             # an adjusted p-value, bold where it stays at or below .05
    def unit(r, f): return num(r['named']*f) if r['p'] <= ALPHA and r['named'] else '--'
    PARTS = importlib.import_module('26_leads').parts()
    def agree(rec, r):                                                    # a blind reading's unit against the record's documented units: + / -
        ok = declared.match(rec, r['named'])[0] if declared.UNITS.get(rec) and r['p'] <= ALPHA and r['named'] else None
        return '' if ok is None else ('$^{+}$' if ok else '$^{-}$')
    def chance(n, rec):                                                   # the chance that a unit drawn at random over the part's search range agrees
        if not declared.UNITS.get(rec): return '--'
        x = PARTS[n][1]; rng = np.random.default_rng(zlib.crc32(n.encode())); lo, hi = np.log(x.min()*CFG.unit_from), np.log(x.max())
        return '%.0f\\,\\%%' % (100*np.mean([declared.match(rec, float(np.exp(v)))[0] for v in rng.uniform(lo, hi, 2000)]))
    body = []
    for rec, title in LEADS_RECORDS:
        names = sorted({n for n, _ in L if L[(n, _)]['record'] == rec}, key=lambda n: (n.split(' | ')[1] != 'whole', n.split(' | ')[1], n))
        if not names: continue
        if body: body.append(r'\addlinespace')
        body.append(block(title, 11)); f = 0.1 if rec.startswith('stone') else 1.0
        for n in names:
            _, field, val = n.split(' | '); lab = r'\quad %s: %s' % (field, val.replace('_', ' ').replace('Kultepe', r'K\"ultepe').replace('Gelydonia', 'Gelidonya').replace('Khafajeh', 'Khafajah').replace('Chanhu-Daro', 'Chanhu-daro'))
            b = L.get((n, None)); told = sorted([t for (m, t) in L if m == n and t is not None])
            for k, t in enumerate(told or [None]):
                r = L[(n, t)] if t is not None else None
                tl = '' if t is None or len(told) < 2 else 'told the %s' % LEADS_UNIT.get(t, '%g' % t[0])
                cells = [lab if k == 0 else r'\quad\quad ' + tl, (b or r)['n'] if k == 0 else '']
                cells += ([pv(b), unit(b, f) + agree(rec, b), chance(n, rec) if b['p'] <= ALPHA else ''] if (b and k == 0) else ['', '', ''])
                cells += ([pv(r), unit(r, f)] if r else ['--', '--'])
                for key in ('holm', 'holm_all'):
                    cells += [adj(H[(n, None)][key]) if (b and k == 0) else '', adj(H[(n, t)][key]) if r else '']
                body.append(row(*cells))
    head = [row('part', 'objects', r'\multicolumn{3}{c}{blind}', r'\multicolumn{2}{c}{told}', r'\multicolumn{2}{c}{Holm, record}', r'\multicolumn{2}{c@{}}{Holm, all 95}'),
            row('', '', '$p$', 'unit', 'by chance', '$p$', 'unit', 'blind', 'told', 'blind', 'told')]
    return tabular('@{}lrrrrrrrrrr@{}', head, body)

BGL = dict(flat='smooth', humps='broad humps', piles='tight piles', real='realistic piles')


def grid_label(c):
    """the label of a cell of the power design, 'S:<family>:<share>:<scatter>@<n>' (33_power_families)"""
    k = c.split('@')[0].split(':'); assert k[0] == 'S', c; f = ':'.join(k[1:-2]); f = f[2:] if f.startswith('a:') else f
    return r'%s, %s, %s\,\%% scatter' % (FAMILY.get(f, f), {'0.2': 'a fifth', '0.1': 'a tenth'}[k[-2]], {'0.01': '1', '0.03': '3'}[k[-1]])


def tab_told():
    """the quantogram tests told the unit (18_told: Kendall's test and the jitter test with the masses and quanta chosen around an
    expected unit), beside this test told the same unit: records read of 100, by family and by cell of the final power design (300
    objects).  Each test searches as designed (this test the units within 2 % of the told unit; the quantogram tests 0.5-1.5 times it),
    and every test is counted by one rule: a reading AT THE UNIT is one whose unit or highest peak lies within 3 % (the tolerance of the
    blind power grid, 42_power_compare) of the told unit, its half or its double, the members of its alias group nearest to it (this
    test's always does; the whole lattice is not used, since nearly every quantum in 0.5-1.5 u lies within 3 % of one of its lines);
    beside it, for the quantogram tests, every rejection of their null, wherever the peak lies.  A cell
    without rows: dashes"""
    T = need('told'); fam = lambda c: c.split('@')[0]; body = []
    def rows(cells, level):
        for c in cells:
            R = [r for r in T if r['job'][0] == c]; q = lambda t: [r[t] for r in R if t in r]
            lab = FAMILY.get(fam(c)[2:] if fam(c).startswith('a:') else fam(c), fam(c)) if level else grid_label(c)
            if not R: print('WARNING: tab_told: no records of %s in results/told.json' % c, flush=True); body.append(row(lab, *[DASH]*5)); continue
            at = lambda r, t: r[t] <= ALPHA and (t == 'this test' or min(abs(np.log(r[t + '_q']/(m*r['unit']))) for m in (0.5, 1.0, 2.0)) <= np.log(1.03))
            fmt = (lambda k, n: count(k, n)) if level else (lambda k, n: '%d/%d' % (k, n))
            cells = []
            for t, every in (('this test', False), ('kendall', False), ('kendall', True), ('cqa', False), ('cqa', True)):
                cells.append(fmt(sum((r[t] <= ALPHA) if every else at(r, t) for r in R if t in r), len(q(t))) if q(t) else DASH)
            body.append(row(lab, *cells))
    told = importlib.import_module('18_told')
    body.append(block('Without a unit system: an expected unit that is not there', 6)); rows(told.LEVEL, True)
    body += [r'\midrule', block('With one system: told its unit', 6)]; rows(told.POWER, False)
    head = [r' & level-set jitter & \multicolumn{2}{c}{Kendall} & \multicolumn{2}{c@{}}{jitter test} \\',
            row('', 'at the unit', 'at the unit', 'rejects', 'at the unit', 'rejects')]
    return tabular('@{}lrrrrr@{}', head, body)


TABLES = dict(tab_real=tab_real, tab_firm=tab_firm, tab_firm_full=lambda: tab_firm(full=True), tab_size=tab_size, tab_further=tab_further, tab_mixtures=tab_mixtures,
              tab_written=tab_written, tab_surrogates=tab_surrogates, tab_carriers=tab_carriers, tab_compare=tab_compare, tab_leads=tab_leads, tab_told=tab_told)

if __name__ == '__main__':
    A = args(__doc__, out=os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'output'))
    skipped = []
    for name, f in TABLES.items():
        try: text = f()
        except Missing as e: print('WARNING: %s not written: %s' % (name, e), flush=True); skipped.append(name); continue
        os.makedirs(A.out, exist_ok=True); open(os.path.join(A.out, name + '.tex'), 'w').write(text); print('== %s.tex\n%s' % (name, text))
    if skipped: print('WARNING: tables not written (their own result is missing): %s' % ', '.join(skipped))
