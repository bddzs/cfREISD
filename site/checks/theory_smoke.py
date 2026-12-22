"""Exercise a true queued whole-genome scan and verify its downloadable rows."""
import argparse
import json
import time
from urllib.error import HTTPError
from urllib.request import Request,urlopen

parser=argparse.ArgumentParser()
parser.add_argument('--base',default='http://127.0.0.1:8898')
args=parser.parse_args()
def fetch(path,**kw):
    with urlopen(Request(args.base+path,**kw),timeout=60) as r:return r.read()
request={'assembly':'mm10','enzymes':['MspI'],'limit':10,'min_bp':100,'max_bp':250}
headers={'Content-Type':'application/json','X-cfREISD-Request':'1'}
job=json.loads(fetch('/api/theory',data=json.dumps(request).encode(),headers=headers))
path='/api/theory/'+job['job_id']
try:fetch(path)
except HTTPError as e:assert e.code==403
else:raise AssertionError('Unauthenticated access was accepted')
auth={'X-Job-Key':job['key']}
deadline=time.monotonic()+1000
while time.monotonic()<deadline:
    status=json.loads(fetch(path,headers=auth))['status']
    if status in ('failed','completed'):break
    time.sleep(1)
assert status=='completed',status
r=json.loads(fetch(path+'/result.json',headers=auth))
assert r['search_contigs']==66 and r['eligible']==219173 and r['sampled']==10
assert len(fetch(path+'/fragments.tsv',headers=auth).splitlines())==11
print('PASS live private theory job, all mm10 contigs, 10 alignments and 1 header.')
