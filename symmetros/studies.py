"""RUNNING STUDIES: many tests in parallel, results saved as JSON.

    pmap(f, jobs, processes)      f over jobs in a process pool (one compiled thread per worker), results in the order of jobs
    run(f, jobs, name)            a resumable study: results/<name>.partial.jsonl as results arrive, results/<name>.json at the end;
                                  every row carries the study's SIGNATURE (the package version, the form of the method and the script's
                                  settings; set by reproduce/_common.args), and a resumed study refuses rows of another signature
    save(name, rows), load(name)  results/<name>.json (the folder: SYMMETROS_RESULTS, default ./results)
    wilson(k, n)                  the 95 % Wilson interval of a proportion"""
import os, json, time, numpy as np

SIGNATURE = None                                                          # the signature of the running study (reproduce/_common.args)
RESULTS = os.environ.get('SYMMETROS_RESULTS', os.path.join(os.getcwd(), 'results'))


def _init():
    import numba
    numba.set_num_threads(1)


def pmap(f, jobs, processes=None, label='', every=200, partial=None, append=False, sig=None):
    """f over jobs in a pool; prints progress every `every` jobs.  partial: a path; every result is appended to it as one JSON line
    the moment it arrives (read it with read_partial), so a long study can be looked at while it runs"""
    import multiprocessing as mp
    jobs = list(jobs); processes = processes or max(1, (os.cpu_count() or 2) - 1); out = [None]*len(jobs); t0 = time.time()
    fh = open(partial, 'a' if append else 'w') if partial else None        # append: a resumed study keeps what it has
    with mp.get_context('fork').Pool(processes, initializer=_init) as pool:
        for c, (i, r) in enumerate(pool.imap_unordered(_indexed, [(f, i, j) for i, j in enumerate(jobs)], chunksize=1)):
            if sig is not None and isinstance(r, dict): r['_sig'] = sig
            out[i] = r
            if fh: fh.write(json.dumps(r, default=_json) + '\n'); fh.flush()
            if every and (c + 1) % every == 0: print('  %s %d / %d, %.0f s' % (label, c + 1, len(jobs), time.time() - t0), flush=True)
    if fh: fh.close()
    if label: print('%s done: %d jobs, %.0f s' % (label, len(jobs), time.time() - t0), flush=True)
    return out


def run(f, jobs, name, processes=None, every=50, key=lambda r: r['job']):
    """f over jobs, resumable: every result (a dict whose 'job' entry repeats its job) is appended to results/<name>.partial.jsonl as
    it arrives; jobs already there are not run again; the whole is saved to results/<name>.json and returned"""
    part = path(name).replace('.json', '.partial.jsonl'); have = read_partial(part)
    other = [r for r in have if SIGNATURE is not None and r.get('_sig', SIGNATURE) != SIGNATURE]
    if other: raise RuntimeError('%s: %d saved rows were made by another form of the method or other settings (signature %s, not %s): move %s aside to rerun'
                                 % (name, len(other), other[0]['_sig'], SIGNATURE, part))
    if any('_sig' not in r for r in have): print('  %s: %d saved rows carry no signature: reused' % (name, sum('_sig' not in r for r in have)), flush=True)
    seen = {json.dumps(key(r), default=_json) for r in have}
    todo = [j for j in jobs if json.dumps(j, default=_json) not in seen]
    if have: print('  %s: %d of %d jobs already done' % (name, len(jobs) - len(todo), len(jobs)), flush=True)
    rows = have + (pmap(f, todo, processes, name, every, partial=part, append=True, sig=SIGNATURE) if todo else []); save(name, rows); return rows


def read_partial(p):
    """the results a running pmap has written so far (a list of per-job results)"""
    if not os.path.exists(p): return []
    out = []
    for line in open(p):
        line = line.strip()
        if line:
            try: out.append(json.loads(line))
            except ValueError: pass                                            # a line being written
    return out


def _indexed(a):
    f, i, j = a; return i, f(j)


def path(name): os.makedirs(RESULTS, exist_ok=True); return os.path.join(RESULTS, name + '.json')


def save(name, rows):
    json.dump(rows, open(path(name), 'w'), default=_json); return path(name)


def load(name):
    p = path(name); return json.load(open(p)) if os.path.exists(p) else None


def _json(o):
    if isinstance(o, np.integer): return int(o)
    if isinstance(o, np.floating): return float(o)
    if isinstance(o, np.ndarray): return o.tolist()
    raise TypeError(type(o))


def wilson(k, n, z=1.96):
    if n == 0: return (np.nan, np.nan)
    s = k/n; den = 1 + z*z/n; c = (s + z*z/(2*n))/den; h = z*np.sqrt(s*(1 - s)/n + z*z/(4*n*n))/den; return max(c - h, 0.0), min(c + h, 1.0)
