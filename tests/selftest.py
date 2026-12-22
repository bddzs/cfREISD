"""Network-isolated deployment test using temporary synthetic hg38/mm10 fixtures only."""
import os,sys,json,time,tempfile,shutil,subprocess,zipfile,hashlib,csv,io,math
from pathlib import Path
from urllib.request import Request,build_opener,ProxyHandler
from urllib.error import HTTPError
from uuid import uuid4
import pysam,yaml
origin=Path(sys.argv[1] if len(sys.argv)>1 else '/srv/cfreisd').resolve()
client=build_opener(ProxyHandler({}))
phase='fixtures'
class TestFailure(RuntimeError):pass
def step(name):
    global phase
    phase=name
    print('STAGE',name,flush=True)
def http_summary(error):
    # Never write a job URL, request header or raw response body to a report.
    from urllib.parse import urlsplit
    route=urlsplit(error.geturl()).path
    if route not in ('/api/health','/api/mm10/health','/api/builtin-samples','/api/run','/api/mm10/run'):
        route=('/api/mm10' if route.startswith('/api/mm10/') else '/api')+('/jobs/[private]/file' if '/file/' in route else '/jobs/[private]')
    reasons={
        'The verified full sample panel is not available on this server.':'panel-unavailable',
        'The V5 engine or reference is not ready.':'reference-not-ready',
        'The V5 worker for this assembly is unavailable.':'worker-unavailable',
        'Temporarily unavailable. Please retry later.':'maintenance-or-low-space',
        'The job queue is full. Please try again later.':'queue-full',
    }
    try:reason=reasons.get(json.loads(error.read(4096)).get('error'),'other')
    except Exception:reason='unknown'
    finally:error.close()
    return 'HTTP %d %s reason=%s'%(error.code,route,reason)
def get(route,**kwargs):
    with client.open(Request('http://127.0.0.1:8898'+route,**kwargs),timeout=12) as res:
        return res.read()
def check(ok,name):
    if not ok:raise TestFailure(name)
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def setup(root):
    data=root/'data'
    for folder in ['cloud','operator']:
        shutil.copytree(origin/folder,root/folder,ignore=shutil.ignore_patterns('__pycache__','public_jobs','.git','*.log','runtime'))
    lengths={s:{'chr'+str(c):4800 for c in list(range(1,23 if s=='hg38' else 20))+['X','Y']} for s in ('hg38','mm10')}
    (root/'operator/reference/canonical_lengths.json').write_text(json.dumps(lengths))
    (data/'fasta').mkdir(parents=True)
    for a in lengths:
        for ext in ('.fa','.fa.fai'):shutil.copyfile(root/('operator/reference/synthetic'+ext),data/('fasta/'+a+ext))
    pub=root/'public/fragment-library/curated'
    pub.mkdir(parents=True)
    path=data/'full-panel/current';path.mkdir(parents=True)
    sid=[dict(sample_id=('EE' if i<18 else 'SRR')+str(10000+i),assembly='hg38' if i<18 else 'mm10') for i in range(21)]
    (pub/'catalog.json').write_text(json.dumps(sid))
    # Simulate a complete release in the throwaway directory only. The installed
    # full_panel reader must accept the same receipt format as the real importer.
    rows=[]
    for offset,item in enumerate(sid):
        bed=path/(item['sample_id']+'.bed')
        with bed.open('w') as out:
            for chrom in ('chr1','chr2','chr3','chr4','chr5'):
                for i in range(offset,4100+offset):print(chrom,i,i+165,sep='\t',file=out)
        gz=Path(pysam.tabix_index(str(bed),preset='bed',force=True))
        idx=Path(str(gz)+'.tbi')
        with pysam.TabixFile(str(gz)) as tabix:
            count=sum(1 for _ in tabix.fetch())
        check(count==20500,'synthetic BED index count')
        rows.append(dict(item,bed=gz.name,bed_sha256=digest(gz),index_sha256=digest(idx),fragment_count=count,full_library=True))
    (path/'manifest.json').write_text(json.dumps(dict(full_library=True,data_scope='full',synthetic=True,samples=rows)))
    return data
def check_catalog(root,data):
    step('synthetic-manifest')
    import importlib.util
    spec=importlib.util.spec_from_file_location('isolated_panel',root/'cloud/full_panel.py')
    panel=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(panel)
    try:catalog=panel.catalog(data,root/'public')
    except panel.PanelUnavailable as e:
        cause=e.__cause__
        known=('This release is not a full library','Missing full-sample receipt','Invalid release',
               'Unexpected curated inventory','Invalid sample identity','Invalid retained count',
               'Missing BED digest','Missing catalog file','Invalid indexed BED path','Incomplete release')
        reason=str(cause) if str(cause) in known else type(cause).__name__
        raise TestFailure('synthetic-panel '+reason) from None
    manifest=json.loads((data/'full-panel/current/manifest.json').read_text())
    check(manifest.get('full_library') is True and manifest.get('data_scope')=='full','synthetic release fields')
    for row in manifest['samples']:
        rec=catalog[row['sample_id']]
        check(row.get('full_library') is True and row['index_sha256']==digest(rec['index']) and
              row['bed_sha256']==digest(rec['bed']),'synthetic BED or index digest')
    return {k:panel.public_sample(v) for k,v in catalog.items()}
def startup(server,expected):
    end=time.monotonic()+30
    for asm,route in [('hg38','/api/health'),('mm10','/api/mm10/health')]:
        step('readiness-'+asm)
        while True:
            check(server.poll() is None,'temporary server exited')
            try:
                h=json.loads(get(route))
                if (h.get('status')=='ready' and h.get('assembly')==asm and h.get('screen_version')==330
                        and h.get('supports_builtin_id') is True):break
                reason='health not ready or wrong build'
            except HTTPError as e:
                if e.code!=503:raise
                reason=http_summary(e)
            except OSError as e:reason=type(e).__name__
            check(time.monotonic()<end,reason)
            time.sleep(.12)
    step('synthetic-catalog')
    api=json.loads(get('/api/builtin-samples'))
    rows=api.get('samples',[])
    check(api.get('scope')=='full' and len(rows)==21 and
          sum(r.get('assembly')=='hg38' for r in rows)==18 and sum(r.get('assembly')=='mm10' for r in rows)==3 and
          {r['sample_id']:r for r in rows}==expected,'catalog mismatch')
    print('PASS synthetic catalog 18 + 3, 21 BED and index receipts, hg38/mm10 ready.',flush=True)
def submit(a='hg38',mode='uniform',limit=10000,example=False,source='built',single=True,double=True):
    proto=yaml.safe_load((origin/'operator/examples/library_protocol.yaml').read_text())
    proto['pipeline'].update(max_fragments=limit,sampling_mode=mode,run_single=single,run_double=double)
    fields=[('protocol',yaml.safe_dump(proto).encode()),('enzymes',(origin/'operator/examples/enzyme_input.tsv').read_bytes()),('targets',(origin/'operator/examples/targets.tsv').read_bytes())]
    if example:
        fields.extend([('use_example',b'1'),('fragments',b'1')])
    elif source=='built':fields.append(('builtin_id',b'EE10000' if a=='hg38' else b'SRR10019'))
    else:fields.append(('fragments',b'chr1\t3\t110\nchr2\t3\t109\n'*105))
    boundary=uuid4().hex
    chunks=[]
    for k,v in fields:chunks.extend([f'--{boundary}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n'.encode(),v,b'\r\n'])
    chunks.append(f'--{boundary}--\r\n'.encode())
    pref='/api' if a=='hg38' else '/api/mm10'
    j=json.loads(get(pref+'/run',data=b''.join(chunks),headers={'Content-Type':'multipart/form-data; boundary='+boundary,'X-cfREISD-Request':'1'}))
    return pref+'/jobs/'+j['job_id'],{'X-Job-Key':j['job_key']}
def state(job):
    return json.loads(get(job[0],headers=job[1]))
def bundle(job):
    with zipfile.ZipFile(io.BytesIO(get(job[0]+'/file/results_bundle.zip',headers=job[1]))) as z:
        check(z.testzip() is None,'corrupt archive')
        for kind in ['CpG','ROI']:
            names=[n for n in z.namelist() if n.endswith('TES_'+kind+'_results.tsv')]
            check(len(names)>0,'missing metrics for '+kind)
            for name in names:
                for row in csv.DictReader(io.StringIO(z.read(name).decode()),delimiter='\t'):
                    check(0<=int(row[kind+'_hits'])<=int(row[kind+'_total']),'invalid hit counts')
        return json.loads(z.read('run_metadata.json')),z.read('combined_ranking.tsv')
def wait(jobs,capacity=4):
    prev=[0]*len(jobs)
    overlap=False
    stages=set()
    for _ in range(2300):
        states=[state(j) for j in jobs]
        for i,s in enumerate(states):
            check(s['status']!='failed','worker failure')
            check(s['progress']>=prev[i] and (s['progress']<100 or s['status']=='completed'),'progress regression')
            prev[i]=s['progress']
            if s.get('stage'):stages.add(s['stage'])
        run=sum(s['status']=='running' for s in states)
        if run>capacity:check(sum(state(j)['status']=='running' for j in jobs)<=capacity,'too many active')
        if len(states)>capacity and run==capacity and states[-1]['status']=='queued' and all(s.get('stage') in ('single','double','score_single','score_double','background','select','reuse') for s in states[:capacity]):overlap=True
        if all(s['status']=='completed' for s in states):break
        time.sleep(.04)
    else:raise TestFailure('test timeout')
    if len(jobs)>capacity:
        check(overlap,'parallelism not observed')
        check({'single','double'}<=stages,'missing stages')
        print('PASS %d concurrent hg38 jobs, extra mm10 waits then completes. Progress is monotone.'%capacity+'',flush=True)
    return states
def main():
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        step('fixtures')
        free=shutil.disk_usage(root).free//(1024**2)
        print('STAGE temporary-free-MiB',free,flush=True)
        data=setup(root)
        check(shutil.disk_usage(data).free>=3*1024**3,'less than 3 GiB in temporary filesystem')
        expected=check_catalog(root,data)
        server=subprocess.Popen([sys.executable,'-B',str(root/'cloud/server.py')],env=dict(os.environ,CFREISD_DATA=str(data),CFREISD_PORT='8898',PYTHONDONTWRITEBYTECODE='1'))
        try:
            startup(server,expected)
            step('reference-CpG-span')
            for assembly,sid,offset in [('hg38','EE10000',0),('mm10','SRR10019',19)]:
                with pysam.FastaFile(str(data/'fasta'/(assembly+'.fa'))) as fa:
                    pos=fa.fetch('chr1').upper().index('CG',205)+1
                def lookup(sid,site):
                    body=json.dumps(dict(assembly=assembly,sample_id=sid,sites=[['chr1',site]])).encode()
                    return json.loads(get('/api/cpg-span',data=body,headers={'X-cfREISD-Request':'1','Content-Type':'application/json'}))
                res=lookup(sid,pos)
                check(res['counts']==[sum(i<=pos-1 and i+165>=pos+1 for i in range(offset,4100+offset))] and res['counts'][0]>0,'dyad counts')
                for wrong,p in [(sid,pos+1),('SRR10019' if assembly=='hg38' else 'EE10000',pos)]:
                    try:lookup(wrong,p)
                    except HTTPError as e:check(e.code==400,'wrong status')
                    else:raise TestFailure('accepted wrong assembly or G position')
            print('PASS CpG spans on hg38 and mm10, wrong assembly and G rejected.',flush=True)
            limit_path=data/'.screen321-limit'
            def limits():
                return [json.loads(get(path))['screen_slots'] for path in ('/api/health','/api/mm10/health')]
            check(limits()==[4,4],'default capacity')
            capacity=int(os.getenv('LOCAL_STRESS_SLOTS','4'))
            if capacity!=4:limit_path.write_text(str(capacity))
            step('concurrent-hg38')
            jobs=[submit() for _ in range(capacity)]
            for _ in range(520):
                states=[state(j) for j in jobs]
                if all(s['status']=='running' and s.get('stage') in ('single','double','score_single','score_double','select','reuse','background') for s in states):break
                time.sleep(.015)
            else:raise TestFailure('Cannot confirm concurrent jobs, check available memory')
            step('queue-mm10')
            jobs.append(submit('mm10',limit=3200))
            step('privacy-progress-zip')
            for auth in ({},jobs[1][1]):
                try:get(jobs[0][0],headers=auth)
                except HTTPError as e:
                    if e.code!=403:raise
                    e.close()
                else:raise TestFailure('wrong key accepted')
            states=wait(jobs,capacity)
            check([s['run_scope']['selected'] for s in states]==[10000]*capacity+[3200],'selection scope')
            records=[bundle(j) for j in jobs]
            check(records[0][1]==records[1][1],'seed reproducibility')
            check(records[-1][0]['reference']=='mm10','mm10')
            check(all(s['expires_at'] and s['retention_hours']==1 for s in states),'expiry policy')
            print('PASS private link isolation, ZIPs, recorded sample counts, deterministic sampling, 1h policy.',flush=True)
            step('capacity-change')
            cache=list((data/'v32-builtin').glob('*.bed'))
            check(len(cache)==1,'preset cache')
            stamp=cache[0].stat().st_mtime_ns
            limit_path.write_text('1')
            check(limits()==[1,1],'downshift')
            again=submit()
            for _ in range(200):
                if state(again)['status']=='running':break
                time.sleep(.01)
            queued=submit('mm10',limit=4100)
            check(state(queued)['status']=='queued','shared capacity')
            limit_path.write_text('6')
            check(limits()==[6,6],'live increase')
            for _ in range(120):
                if state(queued)['status']=='running' and state(again)['status']=='running':break
                time.sleep(.012)
            else:raise TestFailure('rising limit not applied to waiting jobs')
            limit_path.write_text('1')
            extra=submit('mm10',limit=400)
            check(state(extra)['status']=='queued','live reduction')
            check(all(state(j)['status']=='running' for j in (again,queued)),'workers interrupted')
            wait([again,queued,extra])
            limit_path.unlink()
            check(limits()==[4,4],'restore default')
            print('PASS 1 to 6 to 1 while running. Queued jobs resume, active jobs survive.',flush=True)
            step('replay-trial-upload')
            check(bundle(again)[1]==records[0][1] and cache[0].stat().st_mtime_ns==stamp,'cache replay')
            jobs=[submit(limit=None,example=True),submit(mode='reservoir',limit=61,source='upload',double=False)]
            wait(jobs)
            meta,rank=bundle(jobs[0])
            rows=list(csv.DictReader(io.StringIO(rank.decode()),delimiter='\t'))
            check(len(rows)==3 and rows[0]['enzyme']=='MspI+HhaI' and int(rows[0]['fragment_number'])==5090 and round(float(rows[0]['FINAL_SCORE']),2)==76.56,'V5 golden ranking')
            with zipfile.ZipFile(io.BytesIO(get(jobs[0][0]+'/file/results_bundle.zip',headers=jobs[0][1]))) as z:
                for key,hits,total in [('CpG',{'MspI':102,'HhaI':100,'MspI+HhaI':106},120),('ROI',{'MspI':3,'HhaI':3,'MspI+HhaI':3},3)]:
                    table=list(csv.DictReader(io.StringIO(z.read('TES_'+key+'_results.tsv').decode()),delimiter='\t'))
                    check({r['enzyme']:int(r[key+'_hits']) for r in table}==hits and all(int(r[key+'_total'])==total for r in table),'incorrect '+key+' counts')
            print('PASS trial CpG 106/120 and merged regions 3/3.',flush=True)
            check(bundle(jobs[1])[0]['sampling']['per_sample'][0]['processed']==61,'upload')
            jobs=[submit(mode='head',limit=100,single=False)]
            wait(jobs)
            check(len(bundle(jobs[0])[1].splitlines())==2,'pairs only')
            check(list((data/'v32-builtin').glob('*.bed'))==cache,'private input cached')
            print('PASS preset replay. No shared upload cache.')
            print('PASS mini trial MspI+HhaI 5090 / 76.56, upload, single and pair-only.',flush=True)
        finally:
            server.terminate()
            server.wait(timeout=15)
if __name__=='__main__':
    try:
        main()
        print('STAGE COMPLETE V33',flush=True)
    except Exception as e:
        detail=http_summary(e) if isinstance(e,HTTPError) else str(e) if isinstance(e,TestFailure) else type(e).__name__
        tb=e.__traceback__
        lines=[]
        while tb:
            if tb.tb_frame.f_code.co_filename==__file__:lines.append(str(tb.tb_lineno))
            tb=tb.tb_next
        print('STAGE FAIL',phase,detail,'lines='+','.join(lines),flush=True)
        sys.exit(1)
