"""Install a verified UCSC assembly and its two indices into the portable data volume."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen
import fcntl
import pysam

root=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser()
parser.add_argument('assembly',choices=['hg38','mm10'])
parser.add_argument('--source',type=Path,help='Existing UCSC FASTA, plain or gzip. Otherwise download the published file.')
args=parser.parse_args()
a=args.assembly
data=Path(os.environ.get('CFREISD_DATA',root/'runtime')).resolve()
data.mkdir(mode=0o700,parents=True,exist_ok=True)
locks=(data/(a+'.install.lock')).open('a');fcntl.flock(locks,fcntl.LOCK_EX)
fadir=data/'fasta';fadir.mkdir(exist_ok=True)
refs=data/'refs';refs.mkdir(exist_ok=True)
fa=fadir/(a+'.fa')
manifest=json.loads((root/'map'/(a+'.json')).read_text())
with TemporaryDirectory(dir=data) as temp:
    tmp=Path(temp)
    if not fa.exists():
        source=args.source
        if not source:
            source=tmp/'source.fa.gz'
            with urlopen(manifest['fasta_url'],timeout=150) as r,source.open('wb') as f:shutil.copyfileobj(r,f,2**20)
            with source.open('rb') as f:
                if hashlib.file_digest(f,'md5').hexdigest()!=manifest['ucsc_md5_gz']:raise SystemExit('UCSC download checksum mismatch.')
        with source.open('rb') as f:compressed=f.read(2)==b'\x1f\x8b'
        staged=tmp/(a+'.fa')
        with (gzip.open(source,'rb') if compressed else source.open('rb')) as f,staged.open('wb') as out:shutil.copyfileobj(f,out,2**20)
        # Verify the actual sequence before exposing a new FASTA.
        subprocess.run([sys.executable,str(root/'map/theory.py'),'index',a,str(staged),str(tmp/'verified')],check=True)
        pysam.faidx(str(staged))
        if not (refs/a).exists():(tmp/'verified'/a).rename(refs/a)
        Path(str(staged)+'.fai').replace(str(fa)+'.fai');staged.replace(fa)
    else:
        if not (refs/a/'manifest.json').exists():
            subprocess.run([sys.executable,str(root/'map/theory.py'),'index',a,str(fa),str(refs)],check=True)
        if not Path(str(fa)+'.fai').exists():pysam.faidx(str(fa))
    print(a,'ready:',fa)
