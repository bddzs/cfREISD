"""Compare a locally produced ranking against the three artificial control rows."""
import csv, math, sys
from pathlib import Path
def load(path):
    with Path(path).open(encoding='utf-8-sig') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))
actual=load(sys.argv[1])
expected=load(Path(__file__).with_name('example-ranking.tsv'))
if len(actual)!=3 or len(expected)!=3: raise SystemExit('Expected three candidates')
for a,b in zip(actual,expected):
    for key,ref in b.items():
        v=a.get(key,'')
        if v==ref: continue
        try: match=math.isclose(float(v),float(ref),rel_tol=1e-8,abs_tol=1e-9)
        except ValueError: match=False
        if not match: raise SystemExit('Difference at rank '+b['rank']+', column '+key)
print('PASS: 3 synthetic ranking rows match, including all score columns.')
