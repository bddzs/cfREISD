"""Loopback HTTP service for cfREISD. Place the included Caddy configuration in front for TLS."""
import hashlib
import hmac
import http.client
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
import json
import mimetypes
import os
from pathlib import Path
import re
import secrets
import signal
import subprocess
import sys
from urllib.parse import quote, unquote, urlsplit

from jobs import Problem, TheoryQueue, checked_request
from references import ReferenceStore
from full_panel import PanelUnavailable, catalog, public_sample

ROOT=Path(__file__).resolve().parents[1]
DATA=Path(os.environ.get('CFREISD_DATA', ROOT/'runtime')).resolve()
PUBLIC=ROOT/'public'
PORTS={'hg38':18766,'mm10':18767}
DATA.mkdir(parents=True,exist_ok=True,mode=0o700)


def secret(name):
    path=DATA/name
    try:
        with open(path,'x',opener=lambda p,f:os.open(p,f,0o600)) as f:f.write(secrets.token_hex(32))
    except FileExistsError:pass
    value=path.read_text().strip()
    if len(value)<32: raise ValueError('Secret file is incomplete')
    return value


def private_key(assembly,job):
    return hmac.new(SIGN.encode(),(assembly+'/'+job).encode(),'sha256').hexdigest()


import threading
import time

LOOKUP_LIMIT = threading.BoundedSemaphore(2)

def span33(body):
    """Compare an ordered list of reference CpG dyads to a registered full parent BED."""
    import pysam
    if type(body) is not dict or set(body) != {'assembly','sample_id','sites'}:
        raise Problem(400,'Expected assembly, sample_id and sites.')
    asm, sid, sites = body['assembly'], body['sample_id'], body['sites']
    if asm not in ('hg38','mm10') or type(sid) is not str or not re.fullmatch(r'[A-Za-z0-9_-]{1,64}',sid):
        raise Problem(400,'Invalid reference or library.')
    if type(sites) is not list or not 1<=len(sites)<=2500:
        raise Problem(400,'Supply between 1 and 2,500 CpGs.')
    for pair in sites:
        if (type(pair) is not list or len(pair)!=2 or type(pair[0]) is not str
            or not re.fullmatch(r'chr(?:[1-9]|1[0-9]|2[0-2]|X|Y)',pair[0])
            or type(pair[1]) is not int or not 1<=pair[1]<=300000000):
            raise Problem(400,'Use canonical chromosomes and one-based C positions.')
    if len(set(map(tuple,sites)))!=len(sites):raise Problem(400,'Remove duplicate CpGs.')
    if not LOOKUP_LIMIT.acquire(blocking=False):raise Problem(429,'Two library lookups are active. Retry shortly.')
    try:
        entry=catalog(DATA,PUBLIC).get(sid)
        if not entry or entry['assembly']!=asm:raise Problem(400,'Library and assembly do not match.')
        counts=[0]*len(sites)
        deadline=time.monotonic()+24
        visited=0
        with pysam.FastaFile(str(DATA/'fasta'/(asm+'.fa'))) as fa, pysam.TabixFile(str(entry['bed'])) as bed:
            known=set(fa.references)
            contigs=set(bed.contigs)
            for j,(chrom,pos) in sorted(enumerate(sites),key=lambda item:item[1]):
                if time.monotonic()>deadline:raise Problem(503,'Lookup time limit reached. Use a shorter list.')
                if chrom not in known or pos>=fa.get_reference_length(chrom) or fa.fetch(chrom,pos-1,pos+1).upper()!='CG':
                    raise Problem(400,'Target %d is not a CpG C on the selected assembly.'%(j+1))
                if chrom not in contigs:continue
                for rec in bed.fetch(chrom,pos-1,pos+1):
                    visited+=1
                    if visited>2000000:raise Problem(413,'Large overlap count. Use a shorter list.')
                    fields=rec.split('\t',3)
                    if int(fields[1])<=pos-1 and int(fields[2])>=pos+1: counts[j]+=1
        return dict(public_sample(entry),counts=counts,unit='parent_fragments_spanning_CG')
    except Problem:raise
    except (OSError,ValueError,IndexError,KeyError,PanelUnavailable) as exc:
        raise Problem(503,'Full library or reference index unavailable.') from exc
    finally:LOOKUP_LIMIT.release()

class HTTP(SimpleHTTPRequestHandler):
    def __init__(self,*args,**kwargs):super().__init__(*args,directory=str(PUBLIC),**kwargs)
    def log_message(self,*args):pass
    def list_directory(self,path):self.send_error(404);return None
    def end_headers(self):
        self.send_header('Referrer-Policy','no-referrer')
        self.send_header('X-Content-Type-Options','nosniff')
        if self.path.startswith('/api/'):self.send_header('Cache-Control','no-store')
        super().end_headers()
    def obj(self,status,data):
        raw=json.dumps(data).encode()
        self.send_response(status);self.send_header('Content-Type','application/json');self.send_header('Content-Length',str(len(raw)));self.end_headers();self.wfile.write(raw)
    def body(self,limit):
        try:n=int(self.headers.get('Content-Length','-1'))
        except ValueError:raise Problem(400,'Invalid body length.')
        if not 0<n<=limit:raise Problem(413,'Invalid or oversized request body.')
        return self.rfile.read(n)
    def api(self):
        path=urlsplit(self.path).path
        method=self.command
        if method=='POST' and self.headers.get('X-cfREISD-Request')!='1':raise Problem(403,'Use the analysis interface.')
        if path=='/api/cpg-span' and method=='POST':
            return self.obj(200,span33(json.loads(self.body(150000))))
        if path=='/api/builtin-samples' and method=='GET':
            try:
                entries=catalog(DATA,PUBLIC)
                return self.obj(200,{'scope':'full','samples':[public_sample(x) for x in entries.values()]})
            except PanelUnavailable as exc:
                return self.obj(503,{'scope':'full','samples':[],'error':str(exc)})
        if path=='/api/reference' and method=='POST':
            return self.obj(200,REFS.sequences(json.loads(self.body(3*1024*1024))))
        if path=='/api/theory' and method=='POST':
            return self.obj(202,QUEUE.enqueue(checked_request(json.loads(self.body(32768)))))
        if path=='/api/theory/health' and method=='GET':
            return self.obj(200,{'available':{a:QUEUE.has_reference(a) for a in PORTS}})
        m=re.fullmatch(r'/api/theory/([a-f0-9]{32})(?:/(result.json|fragments.tsv|summary.svg))?',path)
        if m and method=='GET':
            state=QUEUE.get(m[1],self.headers.get('X-Job-Key'))
            if not m[2]:return self.obj(200,state)
            if state['status']!='completed':raise Problem(409,'The job has not completed.')
            return self.file(QUEUE.state/m[1]/m[2],m[2])
        assembly='mm10' if path.startswith('/api/mm10/') else 'hg38'
        if assembly=='mm10':path='/api/'+path.removeprefix('/api/mm10/')
        if path in ('/api/health','/api/cohorts') and method=='GET':
            upstream='/api/public/'+path.split('/')[-1]
        elif path=='/api/run' and method=='POST':upstream='/api/public/run'
        elif re.fullmatch(r'/api/cohorts/human_(gastric|healthy)_validation_v1/targets',path) and method=='GET':
            upstream='/api/public/'+path.removeprefix('/api/')
        else:
            job=re.fullmatch(r'/api/jobs/([a-f0-9]{32})(?:/file/(.+))?',path)
            if not job or method!='GET':raise Problem(404,'Unknown API endpoint.')
            if not hmac.compare_digest(self.headers.get('X-Job-Key',''),private_key(assembly,job[1])):raise Problem(403,'Invalid private job key.')
            filename=unquote(job[2] or '')
            if filename and not all(re.fullmatch(r'[\w.-]+',v) and v not in ('.','..') for v in filename.split('/')):raise Problem(400,'Invalid output path.')
            upstream='/api/public/'+('file/'+job[1]+'/'+quote(filename) if filename else 'jobs/'+job[1])
        headers={'Authorization':'Bearer '+TOKENS[assembly]}
        data=None
        if method=='POST':
            if not self.headers.get('Content-Type','').startswith('multipart/form-data;'):raise Problem(415,'Multipart form required.')
            data=self.body(30*1024*1024);headers['Content-Type']=self.headers['Content-Type']
        conn=http.client.HTTPConnection('127.0.0.1',PORTS[assembly],timeout=45)
        try:
            conn.request(method,upstream,body=data,headers=headers);resp=conn.getresponse()
            if '/file/' in upstream and resp.status==200:
                self.send_response(200);self.send_header('Content-Type',resp.getheader('Content-Type','application/octet-stream'))
                self.send_header('Content-Disposition','attachment; filename="'+filename.split('/')[-1]+'"');self.end_headers()
                while chunk:=resp.read(65536):self.wfile.write(chunk)
                return
            body=resp.read()
            if upstream.endswith('/targets') and resp.status==200:
                self.send_response(200);self.send_header('Content-Type','text/tab-separated-values');self.end_headers();self.wfile.write(body);return
            obj=json.loads(body)
            if method=='POST' and resp.status==202:obj['job_key']=private_key(assembly,obj['job_id'])
            if upstream.startswith('/api/public/jobs/') and resp.status==200:
                messages={'queued':'Queued for analysis.','running':'The V5 engine is processing this job.','completed':'Analysis completed. Download or inspect your results.','failed':'Analysis failed. Check the input coordinates and parameter record.'}
                obj['message']=messages.get(obj.get('status'),'Checking job status.')
            return self.obj(resp.status,obj)
        except (OSError,http.client.HTTPException):raise Problem(503,'The V5 worker for this assembly is unavailable.')
        finally:conn.close()

    def file(self,path,name):
        with path.open('rb') as f:
            self.send_response(200);self.send_header('Content-Type',mimetypes.guess_type(name)[0] or 'application/octet-stream')
            self.send_header('Content-Length',str(os.fstat(f.fileno()).st_size));self.end_headers()
            while chunk:=f.read(65536):self.wfile.write(chunk)

    def dispatch(self):
        try:self.api()
        except Problem as e:self.obj(e.code,{'error':str(e)})
        except (ValueError,UnicodeError):self.obj(400,{'error':'Invalid input.'})
        except FileNotFoundError:self.obj(410,{'error':'Output unavailable or expired.'})
    def do_POST(self):self.dispatch()
    def do_GET(self):
        path=urlsplit(self.path).path
        if path.startswith('/api/'):return self.dispatch()
        if path in ('/','/bdd','/bdd/'):return self.file(ROOT/'web/index.html','index.html')
        if path=='/fragment-library/compatibility':self.path='/fragment-library/compatibility.html'
        super().do_GET()


if __name__=='__main__':
    SIGN=secret('job-signing.key')
    TOKENS={a:secret(a+'.key') for a in PORTS}
    paths={a:str(DATA/'fasta'/(a+'.fa')) for a in PORTS}
    REFS=ReferenceStore(paths)
    QUEUE=TheoryQueue(DATA/'theory-jobs',ROOT/'map/theory.py',DATA/'refs')
    children=[]
    try:
        for a,port in PORTS.items():
            if not Path(paths[a]+'.fai').is_file():continue
            jobs=DATA/('v5-jobs-'+a);jobs.mkdir(mode=0o700,exist_ok=True)
            env={**os.environ,'CFREISD_ASSEMBLY':a,'CFREISD_BACKEND_TOKEN':TOKENS[a],'CFREISD_GATEWAY_HOST':'127.0.0.1','CFREISD_GATEWAY_PORT':str(port),'CFREISD_JOBS_DIR':str(jobs),'CFREISD_REFERENCE_FASTA':paths[a],'CFREISD_PYTHON':sys.executable}
            children.append(subprocess.Popen([sys.executable,str(ROOT/'operator/app/public_gateway.py')],env=env))
        signal.signal(signal.SIGTERM,lambda *_:sys.exit(0))
        with ThreadingHTTPServer(('127.0.0.1',int(os.environ.get('CFREISD_PORT','8898'))),HTTP) as server:server.serve_forever()
    finally:
        for child in children:child.terminate()
        for child in children:child.wait()
        QUEUE.close();REFS.close()
