"""THE CHANCE OF AGREEMENT (the paper's 'about one in 600', Section 4.2, Supplement S8): the chance that units drawn at random would
agree with the documented units of the seven records read whose units rest on texts or marks (Supplementary Table S12).  For each
record, the share of 4000 units drawn log-uniform over the units the test searches for it (from cfg.unit_from times the smallest value
to the largest) that pass the documented-unit check (declared.match: within 2 % of the documented unit times a line of the general set
or its reciprocal).  The product over the standards rests on three assumptions, stated with the number:
  1. one record per standard: of the records of one standard (the Mesopotamian shekel: Ur, Nippur, the other MBA sites, the Diyala)
     the one most likely to agree by chance is taken, the others counting for nothing (the records of one standard are not
     independent evidence of it);
  2. independence across the four standards: the chances are multiplied;
  3. conditional on being read: the chance is that of agreeing, given that a record is read, not of being read and agreeing.
Also the product by record (every record counted) and the product without the two records read at the threshold (Gezer, the Diyala).
-> results/agreement_chance.json"""
from _common import *
import json, zlib
CFG = Config(); ROOT_RESULTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'results')
TEXTS = {'Mesopotamian shekel': ['ur', 'nippur', 'meso_mba_rest', 'meso_eba_diyala'], 'Roman pound': ['rib_roman_weights'],
         'Solonian stater': ['agora_lead_weights'], 'Egyptian qedet or Judahite shekel (Gezer)': ['petrie_gezer']}     # the records read whose units rest on texts or marks, by standard
THRESHOLD = ('petrie_gezer', 'meso_eba_diyala')                                     # the two records read at the threshold (p = 0.046, 0.048)


def chance(name):
    x = data.load(name); rng = np.random.default_rng(zlib.crc32(name.encode())); lo, hi = np.log(x.min()*CFG.unit_from), np.log(x.max())
    return float(np.mean([declared.match(name, float(np.exp(v)))[0] for v in rng.uniform(lo, hi, 4000)]))


if __name__ == '__main__':
    C = {n: chance(n) for g in TEXTS.values() for n in g}; by_record = float(np.prod(list(C.values())))
    by_standard = float(np.prod([max(C[n] for n in g) for g in TEXTS.values()]))
    by_standard_wo = float(np.prod([max(C[n] for n in g if n not in THRESHOLD) for g in TEXTS.values() if any(n not in THRESHOLD for n in g)]))
    json.dump(dict(chances=C, standards=TEXTS, product_by_record=by_record, product_by_standard=by_standard, product_by_standard_without_threshold=by_standard_wo,
                   threshold_records=list(THRESHOLD), assumptions=['one record per standard, the one most likely to agree by chance', 'independence across standards',
                                                                  'conditional on being read']), open(os.path.join(ROOT_RESULTS, 'agreement_chance.json'), 'w'), indent=1)
    print('chance that random units agree on the seven text-documented records: by record %.2g, by standard %.2g (one in %.0f), without the threshold records %.2g (one in %.0f)'
          % (by_record, by_standard, 1/by_standard, by_standard_wo, 1/by_standard_wo))
