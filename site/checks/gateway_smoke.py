"""Submit independent human/mouse samples and verify the returned input records and signed downloads."""
import argparse
import csv
import gzip
import io
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import time
from urllib.error import HTTPError
from urllib.request import Request, urlopen
from uuid import uuid4
import zipfile
import yaml

ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--base',default='http://127.0.0.1:8898');args=p.parse_args()
def fetch(path,**kwargs):
    with urlopen(Request(args.base+path,**kwargs),timeout=60) as r:return r.read()

def run(case):
    asm,mode,weights=case
    api='/api'+('/mm10' if asm=='mm10' else '')
    assert json.loads(fetch(api+'/health'))['status']=='ready'
    directory=ROOT/'public/fragment-library'
    catalog=json.loads((directory/'data/catalog.json').read_text())
    record=next(r for r in catalog if r['assembly']==asm)
    with gzip.open(directory/'data'/(record['sample_id']+'.tsv.gz'),'rt') as f:
        data=''.join('\t'.join(row.split('\t')[:3])+'\n' for row in f)
    proto=yaml.safe_load((ROOT/'public/downloads/library_protocol.template.yaml').read_text())
    proto['fragment_selection']['end_requirement']['mode']=mode
    proto['scores']['weights']['final']=dict(zip(['global_cpg','target_cpg','roi'],weights))
    files={'fragments':('sample.bed',data.encode()),'enzymes':('enzyme_input.tsv',b'enzyme_name\trecognition_sequence\tenabled\nMspI\tC^CGG\tTRUE\nHhaI\tGCG^C\tTRUE\n'),'targets':('targets.tsv',(directory/(asm+'_targets.tsv')).read_bytes()),'protocol':('library_protocol.yaml',yaml.safe_dump(proto).encode())}
    bound=uuid4().hex;chunks=[]
    for field,(name,payload) in files.items():
        chunks.extend([f'--{bound}\r\nContent-Disposition: form-data; name="{field}"; filename="{name}"\r\nContent-Type: application/octet-stream\r\n\r\n'.encode(),payload,b'\r\n'])
    chunks.append(f'--{bound}--\r\n'.encode())
    job=json.loads(fetch(api+'/run',method='POST',data=b''.join(chunks),headers={'Content-Type':'multipart/form-data; boundary='+bound,'X-cfREISD-Request':'1'}))
    route=api+'/jobs/'+job['job_id'];auth={'X-Job-Key':job['job_key']}
    try:fetch(route)
    except HTTPError as exc:assert exc.code==403
    else:raise AssertionError('Missing key was accepted')
    deadline=time.monotonic()+1800
    while time.monotonic()<deadline:
        state=json.loads(fetch(route,headers=auth))
        if state['status'] in ('completed','failed'):break
        time.sleep(2)
    assert state['status']=='completed',state['status']
    saved=yaml.safe_load(fetch(route+'/file/library_protocol.yaml',headers=auth))
    assert saved['scores']['weights']['final']==proto['scores']['weights']['final'] and saved['fragment_selection']['end_requirement']['mode']==mode
    assert 'results_bundle.zip' in state['files'] and state['retention_hours']==1
    with zipfile.ZipFile(io.BytesIO(fetch(route+'/file/results_bundle.zip',headers=auth))) as bundle:
        assert json.loads(bundle.read('inputs/run_inputs.json'))['reference']==asm
        assert json.loads(bundle.read('run_metadata.json'))['reference']==asm
    ranking=list(csv.DictReader(io.StringIO(fetch(route+'/file/combined_ranking.tsv',headers=auth).decode()),delimiter='\t'))
    assert len(ranking)==3
    print(json.dumps(dict(assembly=asm,mode=mode,sample=record['sample_id'],ranked=len(ranking),status='passed')),flush=True)

with ThreadPoolExecutor(3) as ex:
    list(ex.map(run,[('hg38','both_end',[.3,.4,.3]),('hg38','one_end',[.5,.2,.3]),('mm10','one_end',[.2,.7,.1])]))
