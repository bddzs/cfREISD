"""Bounded 0-based half-open sequence lookup on indexed, uncompressed UCSC FASTA."""
import json
import os
from pathlib import Path
from threading import Lock

from jobs import Problem

CANONICAL = json.loads(Path(__file__).with_name('canonical_lengths.json').read_text())


class ReferenceStore:
    def __init__(self, paths):
        self.paths = paths
        self.refs = {}
        self.lock = Lock()

    def reference(self, assembly):
        with self.lock:
            if assembly in self.refs:
                return self.refs[assembly]
            if not self.paths.get(assembly):
                raise Problem(503, 'The requested FASTA is not configured.')
            path=Path(self.paths[assembly]); rows={}
            try:
                for line in Path(str(path)+'.fai').read_text().splitlines():
                    name, length, offset, bases, width, *_ = line.split('\t')
                    if name in CANONICAL[assembly]:
                        if name in rows: raise ValueError('Duplicate reference name')
                        rows[name]=tuple(map(int,(length,offset,bases,width)))
                if {k:r[0] for k,r in rows.items()} != CANONICAL[assembly]:
                    raise ValueError('Chromosome lengths differ from reference assembly')
                size=path.stat().st_size
                if any(bases<=0 or width<bases or offset<=0 or offset+(length-1)//bases*width+(length-1)%bases>=size for length,offset,bases,width in rows.values()):
                    raise ValueError('Unexpected FAI layout')
                fd=os.open(path,os.O_RDONLY)
                if os.pread(fd,1,0)!=b'>':
                    os.close(fd);raise ValueError('Plain FASTA required')
            except (OSError, ValueError):
                raise Problem(503,'The configured reference FASTA or index failed validation.') from None
            self.refs[assembly]=(fd,rows)
            return fd,rows

    def sequences(self, obj):
        if not isinstance(obj,dict) or obj.get('assembly') not in CANONICAL or set(obj)!={'assembly','intervals'}:
            raise Problem(400,'Provide an assembly and a list of BED intervals.')
        assembly=obj['assembly']; intervals=obj['intervals']; total=0
        if not isinstance(intervals,list) or not 1<=len(intervals)<=20000:
            raise Problem(400,'Submit 1–20,000 intervals.')
        for v in intervals:
            if not isinstance(v,list) or len(v)!=3 or type(v[0]) is not str or v[0] not in CANONICAL[assembly] or type(v[1]) is not int or type(v[2]) is not int:
                raise Problem(400,'An interval needs a canonical chromosome and integer coordinates.')
            c,a,b=v
            if not 0<=a<b<=CANONICAL[assembly][c] or b-a>10012:
                raise Problem(400,'Coordinates fall outside the chromosome or exceed 10,012 bp including flanks.')
            total+=b-a
        if total>8240000: raise Problem(413,'The selected intervals exceed 8,240,000 bases including flanks.')
        fd, rows=self.reference(assembly);result=[]
        for chrom, start, end in intervals:
            _,offset,bases,width=rows[chrom]
            left=offset+(start//bases)*width+start%bases
            right=offset+((end-1)//bases)*width+(end-1)%bases+1
            seq=os.pread(fd,right-left,left).replace(b'\n',b'').replace(b'\r',b'').upper()
            if len(seq)!=end-start or seq.strip(b'ACGTRYSWKMBDHVN'):
                raise Problem(503,'The reference sequence is inconsistent with its index.')
            result.append(seq.decode('ascii'))
        return {'assembly':assembly,'sequences':result}

    def close(self):
        for fd,_ in self.refs.values(): os.close(fd)
