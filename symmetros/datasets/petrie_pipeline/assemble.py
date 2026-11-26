"""assemble the parsed registers into the record: Petrie's numbers reconstructed (the full number at each ten, the last digit elsewhere), the plate
and standard from the page, grams from grains.  usage: python assemble.py out.csv parsed1.csv [parsed2.csv ...]"""
import sys, re, json, numpy as np, pandas as pd

PLATES = {87: ('XXVII', 'Peyem'), 88: ('XXVIII', 'Peyem, Daric'), 89: ('XXIX', 'Daric'), 90: ('XXX', 'Daric'), 91: ('XXXI', 'Stater'), 92: ('XXXII', 'Stater'),
          93: ('XXXIII', 'Qedet'), 94: ('XXXIV', 'Qedet'), 95: ('XXXV', 'Qedet'), 96: ('XXXVI', 'Qedet'), 97: ('XXXVII', 'Qedet, Necef'), 98: ('XXXVIII', 'Necef'),
          99: ('XXXIX', 'Khoirine'), 100: ('XL', 'Beqa'), 101: ('XLI', 'Beqa, Addenda'), 102: ('XLII', 'Sela')}

def numbers(df):
    """Petrie's running number per row from the NO cell readings: a 4-digit value in 2000..4800 sets the ten; a single digit continues it"""
    out = []; ten = None; last = None
    for _, r in df.iterrows():
        cands = [re.sub(r'\D', '', s) for s in str(r.no_raw).split('|')] if isinstance(r.no_raw, str) else []
        cands = [c for c in cands if c]; no = None
        full = [int(c) for c in cands if len(c) == 4 and 2000 <= int(c) <= 4800 and (ten is None or 0 <= int(c) - ten <= 40)]
        if full: no = full[0]; ten = no - no % 10
        elif ten is not None:
            ones = [int(c[-1]) for c in cands if len(c) == 1]
            if ones and (last is None or ten + ones[0] > last): no = ten + ones[0]
        if no is not None: last = no
        out.append(no)
    return out

if __name__ == '__main__':
    out_path = sys.argv[1]; df = pd.concat([pd.read_csv(p) for p in sys.argv[2:]], ignore_index=True).sort_values(['page', 'block', 'row']).reset_index(drop=True)
    df['petrie_no'] = numbers(df); df['plate'] = df.page.map(lambda p: PLATES.get(p, ('', ''))[0]); df['standard'] = df.page.map(lambda p: PLATES.get(p, ('', ''))[1])
    ok = df[df.ok].copy(); ok['numbered'] = ok.numbered.fillna(True).astype(bool)
    cols = ['petrie_no', 'numbered', 'plate', 'standard', 'page', 'block', 'row', 'grains', 'multiple', 'unit', 'grams', 'how']
    ok[cols].rename(columns={'unit': 'unit_grains'}).to_csv(out_path, index=False)
    print('rows', len(df), 'accepted', len(ok), 'numbered', int(ok.numbered.sum()), 'with number read', int(ok.petrie_no.notna().sum()))
    print(ok.groupby('page').size().to_dict())
    print(ok[ok.numbered].grams.describe().round(2).to_dict())
