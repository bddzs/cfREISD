"""Download source fragment files, one per cancer, preserving resumable partials."""
import argparse
import csv
from pathlib import Path
import os
import subprocess
from urllib.parse import urlparse
import gzip
root=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('dest',type=Path);p.add_argument('--download',action='store_true');args=p.parse_args()
with (root/'manifests/cfreisd_hg38_17_cancer_download_manifest.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
print(f"{len(rows)} files, {sum(int(r['expected_bytes']) for r in rows)/1024**3:.3f} GiB compressed")
if not args.download:raise SystemExit()
args.dest.mkdir(parents=True,exist_ok=True)
for row in rows:
    size=int(row['expected_bytes']);url=row['download_url'];suffix='.gz'
    if not url.startswith('https://'):raise ValueError('Expected HTTPS URL')
    dest=args.dest/(row['FinaleDB_entry_id']+suffix)
    pending=dest.with_suffix('.gz.part')
    if dest.exists():
        if dest.stat().st_size!=size:raise ValueError('Existing file size mismatch: '+str(dest))
        continue
    subprocess.run(['curl','-fL','--retry','3','--connect-timeout','25','--continue-at','-','-o',str(pending),url],check=True)
    if pending.stat().st_size!=size:raise ValueError('Incomplete source file: '+str(pending))
    with gzip.open(pending,'rb') as f:
        while f.read(2**20):pass
    os.replace(pending,dest)
