"""Offline exhaustive mappability across all eligible theoretical fragments of one assembly."""
import argparse
from collections import Counter
import csv
import gzip
from itertools import islice
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from theory import native, checked_request


def exhaust(request,root,destination,batch=2000):
    p=checked_request(request)
    cache=root/p['assembly']
    if json.loads((cache/'manifest.json').read_text())['assembly']!=p['assembly']:raise ValueError('Assembly mismatch')
    if destination.exists():raise FileExistsError('Use a fresh output directory')
    destination.parent.mkdir(exist_ok=True,parents=True)
    canon=[f'chr{i}' for i in range(1,23 if p['assembly']=='hg38' else 20)]+['chrX','chrY']
    with TemporaryDirectory(dir=destination.parent) as temp:
        tmp=Path(temp);delivery=tmp/'complete';delivery.mkdir()
        (tmp/'canon').write_text('\n'.join(canon)+'\n')
        (tmp/'enzymes').write_text('\n'.join(e['recognition_sequence'] for e in p['enzymes'])+'\n')
        native('digest',cache,tmp/'enzymes',tmp/'canon',p['min_bp'],p['max_bp'],p['ends'],0,1,tmp/'parents',tmp/'count')
        counts=Counter(unique=0,multiple=0,ambiguous=0,unmapped=0)
        with (tmp/'parents').open() as src,gzip.open(delivery/'fragments.tsv.gz','wt') as out:
            writer=csv.writer(out,delimiter='\t',lineterminator='\n')
            writer.writerow('chrom start end left_cut right_cut sequence status loci first_locus second_locus'.split())
            while rows:=list(islice(src,batch)):
                records=[row.rstrip('\n').split('\t') for row in rows]
                (tmp/'queries').write_text(''.join(row[-1]+'\n' for row in records))
                native('map',cache,tmp/'queries',tmp/'hits')
                hits=(tmp/'hits').read_text().splitlines()
                for record,hit in zip(records,hits,strict=True):
                    data=hit.split('\t');counts[data[0]]+=1;writer.writerow(record+data)
        n=sum(counts.values())
        assert n==int((tmp/'count').read_text())
        p.pop('limit');p.pop('seed')
        obj=dict(assembly=p['assembly'],scope='all_eligible',parameters=p,eligible=n,mapped=counts['unique']+counts['multiple'],
                 counts=counts,unique_rate=counts['unique']/n if n else None,
                 mapping_rate=(counts['multiple']+counts['unique'])/n if n else None)
        (delivery/'result.json').write_text(json.dumps(obj,indent=2))
        delivery.rename(destination)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--assembly',choices=['hg38','mm10'],required=True)
    cli.add_argument('--enzymes',nargs='+',required=True)
    cli.add_argument('--min-bp',type=int,default=100);cli.add_argument('--max-bp',type=int,default=250)
    cli.add_argument('--ends',choices=['both_end','single_end'],default='both_end')
    cli.add_argument('--data-root',required=True,type=Path);cli.add_argument('--output',required=True,type=Path)
    args=cli.parse_args()
    exhaust(dict(assembly=args.assembly,enzymes=args.enzymes,min_bp=args.min_bp,max_bp=args.max_bp,ends=args.ends),args.data_root,args.output)
