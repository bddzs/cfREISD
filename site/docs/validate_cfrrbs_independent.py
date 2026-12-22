"""Verify browser coverage results independently from original hg38 reference & annotations.

Usage: python validate_cfrrbs_independent.py coverage.cov.gz hg38.fa.gz
          cpgIslandExt.txt.gz gencode.v49.annotation.gtf.gz plasma-example.json out.json
Requires Python 3 and NumPy. Evaluates the canonical human nuclear chromosomes.
"""
from array import array
from collections import defaultdict
import gzip
import json
from pathlib import Path
import sys
import numpy as np

cov, fasta, islands, gtf, example, outfile = map(Path, sys.argv[1:])
canon = {f'chr{i}' for i in range(1, 23)} | {'chrX', 'chrY'}
read_positions = defaultdict(lambda: array('I'))
read_counts = defaultdict(lambda: array('I'))
rows = skipped = 0
with gzip.open(cov, 'rt') as handle:
    for line in handle:
        if not line.strip() or line.startswith('#'):
            continue
        chrom, first, last, percent, met, unmet = line.split()
        assert first == last and int(first) >= 1
        if not chrom.startswith('chr'):
            chrom = 'chr' + chrom
        rows += 1
        if chrom not in canon:
            skipped += 1
            continue
        read_positions[chrom].append(int(first)-1)
        read_counts[chrom].append(int(met)+int(unmet))

features = {'islands': defaultdict(list), 'promoters': defaultdict(list)}
with gzip.open(islands, 'rt') as handle:
    for line in handle:
        fields = line.rstrip().split('\t')
        if fields[1] in canon:
            features['islands'][fields[1]].append((int(fields[2]), int(fields[3])))
with gzip.open(gtf, 'rt') as handle:
    for line in handle:
        if line.startswith('#'):
            continue
        chrom, src, kind, first, last, score, strand, phase, tags = line.split('\t')
        if chrom in canon and kind == 'gene' and 'gene_type "protein_coding";' in tags:
            if strand == '+':
                tss = int(first) - 1
                interval = (tss - 1000, tss + 500)
            else:
                assert strand == '-'
                tss = int(last) - 1
                interval = (tss - 499, tss + 1001)
            features['promoters'][chrom].append(interval)

def canonical_fasta():
    name, raw = None, bytearray()
    with gzip.open(fasta, 'rb') as handle:
        for line in handle:
            if line.startswith(b'>'):
                if name in canon:
                    yield name, raw
                name = line[1:].split()[0].decode()
                raw = bytearray()
            elif name in canon:
                raw.extend(line.strip().upper())
        if name in canon:
            yield name, raw

cases = [(5, 3), (1, 1), (10, 5)]
hits = {case:dict.fromkeys(['dyads','islands','promoters'], 0) for case in cases}
den = {'dyads': 0, **{typ: sum(map(len, groups.values())) for typ, groups in features.items()}}
matched = offref = 0
seen_chrom = set()
for chrom, raw in canonical_fasta():
    assert chrom not in seen_chrom
    seen_chrom.add(chrom)
    den['dyads'] += raw.count(b'CG')
    pos = np.asarray(read_positions[chrom], dtype=np.int64)
    d = np.asarray(read_counts[chrom], dtype=np.int64)
    nts = np.frombuffer(raw, dtype='u1')
    assert np.all((pos >= 0) & (pos < len(raw)))
    on_c = ((pos+1 < len(raw)) & (nts[pos] == ord('C'))
            & (nts[np.minimum(pos+1, len(raw)-1)] == ord('G')))
    on_g = ((pos > 0) & (nts[pos] == ord('G'))
            & (nts[np.maximum(pos-1, 0)] == ord('C')))
    keeps = on_c | on_g
    matched += int(np.count_nonzero(keeps))
    offref += int(np.count_nonzero(~keeps))
    dyads = pos[keeps] - on_g[keeps].astype(np.int64)
    d = d[keeps]
    if not len(d):
        continue
    order = np.argsort(dyads,kind='stable')
    starts, boundaries = np.unique(dyads[order],return_index=True)
    depths = np.add.reduceat(d[order],boundaries)
    for case in cases:
        depth, minimum = case
        called = starts[depths >= depth]
        hit = hits[case]
        hit['dyads'] += len(called)
        for typ, groups in features.items():
            regions = np.asarray(groups[chrom],dtype=np.int64)
            if not len(regions):
                continue
            left = np.maximum(0, regions[:,0])
            right = np.minimum(len(raw), regions[:,1])
            nr = np.searchsorted(called,right-1) - np.searchsorted(called,left)
            hit[typ] += int(np.count_nonzero(nr >= minimum))
assert seen_chrom == canon
independent = [{'assembly':'hg38','depth':d,'minSites':m,'rows':rows,'matched':matched,
                'offRef':offref,'noncanonical':skipped,'hit':hits[d,m],'den':den}
               for d,m in cases]
outfile.write_text(json.dumps(independent,indent=2)+'\n')
if not example.exists():
    raise SystemExit('Independent result saved. Run the browser calculation to enable comparison.')
expected = json.loads(example.read_text())['results']
for item in independent:
    candidates=[x for x in expected if (x['depth'],x['minSites']) == (item['depth'],item['minSites'])]
    assert len(candidates)==1
    assert all(candidates[0][k] == v for k,v in item.items()), (item,candidates[0])
print('Exact match for rows, filtering, denominators and all nine numerator counts.')
