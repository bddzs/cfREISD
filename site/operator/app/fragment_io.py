"""Adapt canonical, zero-based BED3 rows to the indexed V5 reader."""
from pathlib import Path
import os

CANONICAL_ORDER={f'chr{i}':i for i in range(1,23)}|{'chrX':23,'chrY':24}

def indexed_path(plain_path):
    return Path(str(plain_path)+'.gz')

def prepare_indexed_bed(plain_path):
    """Sort without deduplication, BGZF-compress, and create a .tbi index.

    Input coordinates remain 0-based, half-open. Sorting changes row order;
    it never merges equal physical fragment records or changes coordinates.
    """
    import pysam
    plain=Path(plain_path)
    records=[]
    with plain.open(encoding='utf-8') as handle:
        for line_number,line in enumerate(handle,1):
            fields=line.rstrip('\r\n').split('\t')
            if len(fields)!=3 or fields[0] not in CANONICAL_ORDER:
                raise ValueError(f'Expected canonical BED3 at line {line_number}.')
            try:start,end=int(fields[1]),int(fields[2])
            except ValueError:raise ValueError(f'Invalid BED coordinates at line {line_number}.') from None
            if start<0 or end<=start:raise ValueError(f'Invalid BED interval at line {line_number}.')
            records.append((fields[0],start,end))
    if not records:raise ValueError('No fragment rows to index.')
    records.sort(key=lambda r:(CANONICAL_ORDER[r[0]],r[1],r[2]))
    temporary=plain.with_name(plain.name+'.sorting')
    try:
        with temporary.open('w',encoding='utf-8',newline='') as handle:
            for chrom,start,end in records:handle.write(f'{chrom}\t{start}\t{end}\n')
        os.replace(temporary,plain)
    finally:
        if temporary.exists():temporary.unlink()
    compressed=indexed_path(plain)
    pysam.tabix_compress(str(plain),str(compressed),force=True)
    pysam.tabix_index(str(compressed),preset='bed',zerobased=True,force=True)
    if not Path(str(compressed)+'.tbi').is_file():raise RuntimeError('Tabix index was not created.')
    with pysam.TabixFile(str(compressed)) as tabix:
        if not tabix.contigs:raise RuntimeError('The indexed fragment file has no contigs.')
    return compressed
