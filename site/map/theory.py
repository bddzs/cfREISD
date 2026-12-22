"""Run exact bidirectional remapping of simulated restriction fragments."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'cloud'))
from jobs import checked_request


def native(*args):
    subprocess.run([os.environ.get('CFREISD_MAP_BINARY', str(HERE/'exactmap')), *map(str,args)],check=True)


def build(assembly, fasta, root):
    expected=json.loads((HERE/(assembly+'.json')).read_text())['records']
    root.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=root) as tmp:
        cache=Path(tmp)/'index'
        cache.mkdir()
        native('index',fasta,cache)
        with (cache/'genome.bin').open('rb') as stream:
            seen=set()
            for line in (cache/'contigs.tsv').read_text().splitlines():
                chrom,offset,length=line.split()
                entry=expected.get(chrom)
                if not entry or int(length)!=entry['length'] or stream.tell()!=int(offset):
                    raise ValueError('Incorrect reference sequence: '+chrom)
                for i,digest in enumerate(entry['sha256']):
                    seq=stream.read(min(4194304,int(length)-4194304*i))
                    if hashlib.sha256(seq).hexdigest()!=digest: raise ValueError('FASTA mismatch: '+chrom)
                seen.add(chrom)
            if seen!=expected.keys(): raise ValueError('Incomplete reference assembly')
        (cache/'manifest.json').write_text(json.dumps({'assembly':assembly,'contigs':len(expected)}))
        cache.rename(root/assembly)


def analyze(request, output, root):
    p=checked_request(request)
    assembly=p['assembly']
    cache=root/assembly
    if json.loads((cache/'manifest.json').read_text())['assembly']!=assembly: raise ValueError('Assembly mismatch')
    canon=[f'chr{i}' for i in range(1,23 if assembly=='hg38' else 20)]+['chrX','chrY']
    with TemporaryDirectory(dir=output.parent) as temp:
        tmp=Path(temp)
        (tmp/'enz').write_text('\n'.join(e['recognition_sequence'] for e in p['enzymes'])+'\n')
        (tmp/'canon').write_text('\n'.join(canon)+'\n')
        native('digest',cache,tmp/'enz',tmp/'canon',p['min_bp'],p['max_bp'],p['ends'],p['limit'],p['seed'],tmp/'sample',tmp/'count')
        rows=[line.split('\t') for line in (tmp/'sample').read_text().splitlines()]
        (tmp/'queries').write_text(''.join(row[5]+'\n' for row in rows))
        native('map',cache,tmp/'queries',tmp/'hits')
        hits=[line.split('\t') for line in (tmp/'hits').read_text().splitlines()]
        if len(rows)!=len(hits): raise ValueError('Incomplete mapping')
        counts=dict.fromkeys(['unique','multiple','ambiguous','unmapped'],0)
        with (output.parent/'fragments.tsv').open('w') as f:
            writer=csv.writer(f,delimiter='\t',lineterminator='\n')
            writer.writerow('chrom start end left_cut right_cut sequence status loci first_locus second_locus'.split())
            for row,hit in zip(rows,hits):
                writer.writerow(row+hit);counts[hit[0]]+=1
        n=len(rows)
        data=dict(assembly=assembly,parameters=p,eligible=int((tmp/'count').read_text()),sampled=n,counts=counts,
                  search_contigs=len((cache/'contigs.tsv').read_text().splitlines()),
                  mapping_rate=(counts['unique']+counts['multiple'])/n if n else None,
                  unique_rate=counts['unique']/n if n else None)
        output.write_text(json.dumps(data,indent=2))
        labels=' · '.join(f'{k}: {v}' for k,v in counts.items())
        with (output.parent/'summary.svg').open('w') as f:
            f.write('<svg xmlns="http://www.w3.org/2000/svg" width="800" height="112"><rect width="100%" height="100%" fill="white"/><g font-family="sans-serif" fill="#184937"><text x="20" y="38" font-size="21">Theoretical exact mapping · '+assembly+'</text><text x="20" y="78">'+labels+'</text></g></svg>')


if __name__=='__main__':
    if sys.argv[1:2]==['index']:
        p=argparse.ArgumentParser()
        p.add_argument('assembly',choices=['hg38','mm10']);p.add_argument('fasta',type=Path);p.add_argument('root',type=Path)
        args=p.parse_args(sys.argv[2:]);build(args.assembly,args.fasta,args.root)
    else:
        p=argparse.ArgumentParser()
        for k in ('input','output','data-root'):p.add_argument('--'+k,type=Path,required=True)
        args=p.parse_args();analyze(json.loads(args.input.read_text()),args.output,args.data_root)
