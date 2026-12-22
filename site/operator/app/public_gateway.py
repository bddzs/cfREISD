#!/usr/bin/env python3
"""Authenticated operator gateway. Visitors use the public Site, not this port."""
from __future__ import annotations
import csv, fcntl, gzip, hashlib, hmac, io, json, os, re, secrets, shutil, subprocess, sys, threading, time, zipfile
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from email import policy
from email.parser import BytesParser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import unquote
import yaml
from config_weights import load_weights
from fragment_io import prepare_indexed_bed,indexed_path
from cohort_registry import available,load_cohort,public_record
BASE=Path(__file__).resolve().parent.parent
ROOT=Path(os.environ.get('CFREISD_JOBS_DIR',str(BASE/'public_jobs')))
sys.path.append(str(BASE.parent/'cloud'))
from full_panel import PanelUnavailable, choose_builtin, link_input, public_sample
DATA=Path(os.environ.get('CFREISD_DATA',str(BASE.parent/'runtime')))
EXECUTION_WINDOW=72*3600
RESULT_TTL=3600
INTERRUPTED=set()
MAX_BODY=30*1024*1024
ASSEMBLY=os.environ.get('CFREISD_ASSEMBLY','hg38')
LENGTHS=json.loads((BASE/'reference/canonical_lengths.json').read_text())[ASSEMBLY]
CANONICAL=set(LENGTHS)
# V32.1. Both gateways use the same data volume and the same admission lock.
# Lease descriptors are inherited only by the actual pipeline subprocess.
MAX_SLOTS=8
DEFAULT_SLOTS=4
SCHEDULER=DATA/'.screen321-schedule'
LIMIT_FILE=DATA/'.screen321-limit'
EXECUTOR=ThreadPoolExecutor(max_workers=MAX_SLOTS)
ADMIT=threading.BoundedSemaphore(16)

def screen_limit():
 try:
  raw=LIMIT_FILE.read_text('ascii').strip()
  return int(raw) if raw in tuple('12345678') else DEFAULT_SLOTS
 except (OSError,UnicodeError):
  return DEFAULT_SLOTS

def headroom_mib():
 # Include the Docker memory ceiling when configured. Reclaimable file pages can be evicted.
 bounds=[]
 try:
  with open('/proc/meminfo') as src:
   bounds.append(next(int(line.split()[1])//1024 for line in src if line.startswith('MemAvailable:')))
 except (ValueError,OSError,StopIteration,IndexError):pass
 for folder,limit,usage,field in [('/sys/fs/cgroup','memory.max','memory.current','inactive_file'),
    ('/sys/fs/cgroup/memory','memory.limit_in_bytes','memory.usage_in_bytes','total_inactive_file')]:
  c=Path(folder)
  try:
   cap=int((c/limit).read_text())
   used=int((c/usage).read_text())
   try:
    extra=int(dict(line.split() for line in (c/'memory.stat').read_text().splitlines()).get(field,'0'))
   except (OSError,ValueError):extra=0
   bounds.append(max(0,cap-used+extra)//1048576)
  except (OSError,ValueError):pass
 return min(bounds) if bounds else None

def reserve_slot():
 # Called under SCHEDULER. Count every held slot even after a live reduction.
 taken=0
 chosen=None
 try:
  for i in range(MAX_SLOTS):
   f=(DATA/('.v32-slot-%s'%i)).open('a')
   try:fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
   except BlockingIOError:
    taken+=1
    f.close()
    continue
   if chosen is None:chosen=f
   else:f.close()
  if taken>=screen_limit():return None,'capacity'
  free=headroom_mib()
  if free is not None and free < (512+128*taken if taken else 256):return None,'memory'
  if shutil.disk_usage(DATA).free<3*1024**3:
   raise OSError("Insufficient free space for output")
  result=chosen
  chosen=None
  return result,None
 finally:
  if chosen:chosen.close()

def oldest(ticket):
 # Skip tickets from a crashed worker. Each active waiter holds its own file lock.
 for path in sorted(ticket.parent.glob('*.wait')):
  if path==ticket:return True
  try:
   with path.open('r') as other:
    try:fcntl.flock(other,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:return False
    path.unlink(missing_ok=True)
  except FileNotFoundError:continue
 return False

def await_slot(root,until):
 queue=DATA/'.screen321-wait'
 queue.mkdir(mode=0o700,exist_ok=True)
 with SCHEDULER.open('a') as mutex:
  fcntl.flock(mutex,fcntl.LOCK_EX)
  ticket=queue/('%021d-%s.wait'%(time.monotonic_ns(),secrets.token_hex(12)))
  own=ticket.open('x')
  fcntl.flock(own,fcntl.LOCK_EX)
 last=None
 try:
  while time.time()<until:
   with SCHEDULER.open('a') as mutex:
    fcntl.flock(mutex,fcntl.LOCK_EX)
    slot,reason=reserve_slot() if oldest(ticket) else (None,'capacity')
    if slot is not None:
     ticket.unlink(missing_ok=True)
     return slot
   if last!=reason:
    out=root/'output'
    out.mkdir(exist_ok=True)
    jwrite(out/'status.json',{'status':'queued','progress':0,'stage':'wait_'+reason})
    last=reason
   time.sleep(.3)
  raise TimeoutError('Expired in queue')
 finally:
  own.close()
  ticket.unlink(missing_ok=True)

PROCESSES={}
LOCK=threading.Lock()
TOKEN=os.environ.get('CFREISD_BACKEND_TOKEN','').strip()
REFERENCE=Path(os.environ.get('CFREISD_REFERENCE_FASTA','/data/hg38.fa'))
PYTHON=os.environ.get('CFREISD_PYTHON',sys.executable)

def timestamp():return datetime.now(timezone.utc).isoformat()
def jwrite(path,obj):
 tmp=path.with_suffix('.writing');tmp.write_text(json.dumps(obj,ensure_ascii=False,indent=2));tmp.replace(path)
def meta(root):return json.loads((root/'public_job.json').read_text())
def result_deadline(root, record):
 if record.get('retention_hours') != 1 or record.get('finished_at'):
  return float(record['expires_unix'])
 # The marker is created only after closing the ZIP. It also survives a crash
 # between packaging and persisting the deadline.
 ready=root/'.public_ready'
 if ready.is_file():return ready.stat().st_mtime + RESULT_TTL
 status=root/'output/status.json'
 try:
  if json.loads(status.read_text()).get('status')=='failed':
   return status.stat().st_mtime + RESULT_TTL
 except (FileNotFoundError,json.JSONDecodeError):
  pass
 return None

def is_expired(root):
 deadline=result_deadline(root,meta(root))
 return deadline is not None and time.time()>=deadline

def retention_info(root):
 record=meta(root)
 deadline=result_deadline(root,record)
 return {'retention_hours':record.get('retention_hours',72),
         'expires_at':datetime.fromtimestamp(deadline,timezone.utc).isoformat() if deadline is not None else None}

def save_deadline(root):
 record=meta(root)
 deadline=result_deadline(root,record)
 if record.get('retention_hours')==1 and deadline is not None and not record.get('finished_at'):
  record.update(finished_at=datetime.fromtimestamp(deadline-RESULT_TTL,timezone.utc).isoformat(),
                expires_unix=deadline,expires_at=datetime.fromtimestamp(deadline,timezone.utc).isoformat())
  jwrite(root/'public_job.json',record)

def job_dirs():
 return [p for p in ROOT.iterdir() if re.fullmatch(r'[0-9a-f]{32}',p.name) and not p.is_symlink() and p.is_dir()]

def recover_interrupted(root):
 record=meta(root)
 if record.get('retention_hours')!=1 or record.get('finished_at'):return True
 with (root/'.worker.lock').open('a') as lease:
  try:fcntl.flock(lease,fcntl.LOCK_EX|fcntl.LOCK_NB)
  except BlockingIOError:return False
  if result_deadline(root,record) is None:
   (root/'output').mkdir(exist_ok=True)
   jwrite(root/'output/status.json',{'status':'failed','progress':0,'message':'Gateway restarted before completion.'})
  save_deadline(root)
 return True
def canonical_file(root,name):
 path=(root/name).resolve()
 if not path.is_relative_to(root.resolve()):raise ValueError('Invalid file path.')
 return path

def normalize_fragments(payload,dest):
 source=gzip.GzipFile(fileobj=io.BytesIO(payload)) if payload[:2]==b'\x1f\x8b' else io.BytesIO(payload)
 size=0;count=0
 with io.TextIOWrapper(source,encoding='utf-8-sig') as src,dest.open('w',encoding='utf-8') as out:
  for line in src:
   size+=len(line.encode('utf-8'))
   if size>100*1024*1024:raise ValueError('Expanded fragment file exceeds 100 MB.')
   if not line.strip() or line.startswith('#'):continue
   fields=line.rstrip('\r\n').split('\t')
   if count==0 and fields[0].lower() in {'chrom','chr','chromosome'}:continue
   if len(fields)<3 or fields[0] not in CANONICAL or not fields[1].isdigit() or not fields[2].isdigit() or int(fields[2])<=int(fields[1]):raise ValueError('Invalid fragment coordinates. Use canonical BED3 intervals.')
   if int(fields[2])>LENGTHS[fields[0]]:raise ValueError('Fragment exceeds reference chromosome length.')
   count+=1
   if count>1000000:raise ValueError('A fragment sample exceeds 1,000,000 rows.')
   out.write('\t'.join(fields[:3])+'\n')
 if count==0:raise ValueError('A fragment sample has no data rows.')
 prepare_indexed_bed(dest)
 return count

def tsv(payload,required):
 rows=list(csv.DictReader(io.StringIO(payload.decode('utf-8-sig')),delimiter='\t'))
 if not rows or not required.issubset(rows[0]):raise ValueError('Required TSV headers or data rows are missing.')
 return rows

def validate_upload(fields, registered=False):
 required=['enzymes','targets','protocol'] if registered else ['fragments','enzymes','targets','protocol']
 for key in required:
  if not fields.get(key):raise ValueError('Missing upload: '+key)
 if not registered and not 1<=len(fields['fragments'])<=16:raise ValueError('Upload between 1 and 16 fragment datasets.')
 if any(len(item['data'])==0 or len(item['data'])>20*1024*1024 for values in fields.values() for item in values):raise ValueError('Files must be non-empty and at most 20 MB.')
 p=yaml.safe_load(fields['protocol'][0]['data'])
 if not isinstance(p,dict):raise ValueError('Invalid parameter record.')
 load_weights(p)
 for group in ['pipeline','scores','fragment_selection','output']:
  if not isinstance(p.get(group,{}),dict):raise ValueError('Parameter sections must be mappings.')
 pipeline=p.setdefault('pipeline',{})
 if not pipeline.get('run_single',True) and not pipeline.get('run_double',True):raise ValueError('Select at least one mode.')
 for key in ['run_single','run_double']:
  if key in pipeline and not isinstance(pipeline[key],bool):raise ValueError('Screening modes must be boolean.')
 for key in ['max_fragments','max_double_enzymes','max_double_pairs']:
  v=pipeline.get(key)
  if v is not None and (isinstance(v,bool) or not isinstance(v,int) or v<1):raise ValueError('Execution limits must be positive integers or null.')
 if pipeline.get('sampling_mode','reservoir') not in ('uniform','reservoir','head'):
  raise ValueError('Invalid sampling strategy.')
 if (pipeline.get('max_fragments') or 0)>1000000:
  raise ValueError('Use up to 1,000,000 sampled fragments per sample or choose All.')
 enzymes=tsv(fields['enzymes'][0]['data'],{'enzyme_name','recognition_sequence'})
 enabled=[r for r in enzymes if r.get('enabled','TRUE').strip().upper() in {'TRUE','1','YES','Y'}]
 if not enabled:raise ValueError('Enable at least one enzyme.')
 names=[r['enzyme_name'] for r in enabled]
 if len(names)!=len(set(names)) or any(not x or '+' in x for x in names):raise ValueError('Enzyme names must be unique and cannot contain +.')
 targets=tsv(fields['targets'][0]['data'],{'chrom','start','end','target_type'})
 for r in targets:
  if r['chrom'] not in CANONICAL or not r['start'].isdigit() or not r['end'].isdigit() or int(r['end'])<=int(r['start']) or r['target_type'] not in {'CpG','ROI'}:raise ValueError('Targets contain invalid coordinates or types.')
  if int(r['end'])>LENGTHS[r['chrom']]:raise ValueError('Target exceeds reference chromosome length.')
 mode=p.get('fragment_selection',{}).get('end_requirement',{}).get('mode','both_end')
 if mode not in ('one_end','both_end','both_enzyme','at_least_one_enzyme','exactly_one_enzyme','any','all'):raise ValueError('Unknown cut-end mode.')
 return p

def sanitized_outputs(root):
 output=root/'output'
 return sorted(p.relative_to(output).as_posix() for p in output.rglob('*') if p.is_file() and p.suffix.lower() in {'.tsv','.csv','.svg','.html','.zip','.json','.yaml'} and p.name not in {'status.json','job.json','process.json'} and not any(x in {'input','tmp'} for x in p.relative_to(output).parts))

def file_digest(path):
 with path.open('rb') as handle:
  digest=hashlib.sha256()
  for block in iter(lambda:handle.read(1024*1024),b''):digest.update(block)
  return digest.hexdigest()

def public_failure_code(status):
 message=str(status.get('message',''))
 if message.startswith(('权重','scores.', 'pipeline.', 'library_protocol.yaml')):return 'weights'
 if message.startswith(('enzyme_input.tsv','enzyme_name')):return 'enzymes'
 if message.startswith(('参考基因组 FASTA','缺少 FASTA','hg38 参考缺少')):return 'reference'
 if message.startswith(('samples.tsv','样本 ','输入目录缺少')):return 'samples'
 if message.startswith('服务器当前已有一个'):return 'busy'
 if status.get('failure_code')=='space' or 'Insufficient free space' in message:return 'space'
 if status.get('failure_code')=='packaging':return 'packaging'
 return 'engine'

def add_input_record(archive,root,fixture):
 # Only these explicitly selected inputs are copied into the private job ZIP.
 inp=root/'input'
 digests={}
 for name in ('enzyme_input.tsv','targets.tsv','library_protocol.yaml'):
  archive.write(inp/name,'inputs/'+name)
  digests[name]=file_digest(inp/name)
 samples=[]
 registered=meta(root).get('builtin')
 with (inp/'samples.tsv').open(encoding='utf-8',newline='') as handle:
  for row in csv.DictReader(handle,delimiter='\t'):
   path=Path(row['fragment_file']).resolve()
   if registered:
    if row['sample_id']!=registered['sample_id'] or row['fragment_file']!=str(inp/'registered.bed.gz'):
     raise ValueError('Registered sample provenance mismatch')
    samples.append({'sample_id':row['sample_id'],'fragment_bgzf_sha256':registered['bed_sha256'],
                    'fragment_count':registered['fragment_count'],'assembly':registered['assembly'],'source':'registered_full_sample'})
   else:
    if not path.is_relative_to(inp.resolve()):raise ValueError('Unexpected staged sample location')
    samples.append({'sample_id':row['sample_id'],'fragment_bgzf_sha256':file_digest(path)})
 cohort=meta(root).get('cohort')
 reference=BASE/'reference/synthetic.fa' if fixture else REFERENCE
 wrapper={name:file_digest(BASE/'app'/name) for name in ('run_pipeline.py','config_weights.py','public_gateway.py','live32.py')}
 record={'input_sha256':digests,'wrapper_sha256':wrapper,'reference':'synthetic_fixture' if fixture else ASSEMBLY,
         'reference_index_sha256':file_digest(Path(str(reference)+'.fai')),'samples':samples,
         'reference_cohort':cohort,'coordinate_system':'0-based half-open'}
 archive.writestr('inputs/run_inputs.json',json.dumps(record,indent=2)+'\n')

def finalize(root,protocol,fixture):
 out=root/'output'
 # Remove internal filesystem details from the public metadata and bundle.
 metadata=out/'run_metadata.json'
 if metadata.exists():
  raw=json.loads(metadata.read_text());safe={k:raw[k] for k in ['weights','enabled_enzyme_count','sample_count','double_pair_count','combined_candidate_count','sampling','source_hashes'] if k in raw}
  safe.update({'job_id':root.name,'reference':'synthetic_fixture' if fixture else ASSEMBLY,'protocol':protocol,'generated_at':timestamp()})
  if meta(root).get('cohort'):safe['cohort']=meta(root)['cohort']
  jwrite(metadata,safe)
  from plot_results import generate_report
  generate_report(out)
 (out/'library_protocol.yaml').write_text(yaml.safe_dump(protocol,sort_keys=False))
 archive=out/'results_bundle.zip'
 names=[p for p in sanitized_outputs(root) if p!='results_bundle.zip']
 total=sum((out/p).stat().st_size for p in names)
 if shutil.disk_usage(out).free < total+2*1024**3:raise OSError("Insufficient free space")
 done=0
 last=0
 def tick():
  nonlocal last
  last=time.monotonic()
  jwrite(out/'status.json',{'status':'running','stage':'zip','done':done,'total':total,'unit':'bytes',
      'progress':round(96+3.9*done/max(1,total),2)})
 tick()
 with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=1) as z:
  for rel in names:
   with (out/rel).open('rb') as src,z.open(rel,'w',force_zip64=(out/rel).stat().st_size>=2**31-1) as dst:
    while buf:=src.read(1024*1024):
     dst.write(buf)
     done+=len(buf)
     if time.monotonic()-last>=0.7:tick()
  add_input_record(z,root,fixture)
 jwrite(out/'status.json',{'status':'completed','progress':100,'stage':'complete'})
 (root/'.public_ready').touch()

def process_job(root,protocol,fixture):
 # Both gateways share the data volume. Waiters stay queued until they acquire a slot.
 try:
  with (root/'.worker.lock').open('a') as lease:
   fcntl.flock(lease,fcntl.LOCK_EX)
   until=meta(root)['expires_unix']
   with await_slot(root,until) as slot:
    run_job(root,protocol,fixture,lease,slot)
 except Exception as exc:
  (root/'output').mkdir(exist_ok=True)
  if not (root/'.public_ready').exists():
   jwrite(root/'output/status.json',{'status':'failed','progress':0,'failure_code':'space' if 'Insufficient free space' in str(exc) else 'engine'})
   save_deadline(root)
 finally:ADMIT.release()

def run_job(root,protocol,fixture,lease,slot):
 out=root/'output';out.mkdir(exist_ok=True)
 reference=BASE/'reference/synthetic.fa' if fixture else REFERENCE
 allowed=[str(root/'input')]
 if meta(root).get('builtin'):
  # A link across volumes resolves to this one trusted release file.
  allowed.append(str((root/'input/registered.bed.gz').resolve()))
 env={**os.environ,'CFREISD_PACKAGE_ONCE':'1','CFREISD_ALLOWED_FRAGMENT_ROOTS':os.pathsep.join(allowed)}
 log=root/'operator.log'
 try:
  with log.open('w') as handle:
   proc=subprocess.Popen([PYTHON,str(BASE/'app/run_pipeline.py'),'--input-dir',str(root/'input'),'--results-dir',str(out),'--reference',str(reference)],stdout=handle,stderr=subprocess.STDOUT,env=env,pass_fds=(lease.fileno(),slot.fileno()))
   with LOCK:PROCESSES[root.name]=proc
   code=proc.wait(timeout=max(1,meta(root)['expires_unix']-time.time()))
  if code==0:
   try:finalize(root,protocol,fixture)
   except Exception as exc:
    import traceback
    with log.open('a') as handle:traceback.print_exc(file=handle)
    jwrite(out/'status.json',{'status':'failed','progress':0,'failure_code':'space' if 'Insufficient free space' in str(exc) else 'packaging'})
  else:
   status=out/'status.json'
   if not status.is_file() or json.loads(status.read_text()).get('status')!='failed':
    jwrite(status,{'status':'failed','progress':0})
 except Exception:
  with LOCK:proc=PROCESSES.get(root.name)
  if proc and proc.poll() is None:proc.kill();proc.wait()
  jwrite(out/'status.json',{'status':'failed','progress':0})
 finally:
  with LOCK:PROCESSES.pop(root.name,None)
  save_deadline(root)

def cleanup_once():
 ROOT.mkdir(exist_ok=True)
 for root in job_dirs():
  try:
   if root.name in INTERRUPTED:
    if not recover_interrupted(root):continue
    INTERRUPTED.discard(root.name)
   if not is_expired(root):continue
   with LOCK:proc=PROCESSES.get(root.name)
   if proc is not None:continue
   # The worker and its child share the lease until all file writes finish.
   with (root/'.worker.lock').open('a') as lease:
    try:fcntl.flock(lease,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:continue
    shutil.rmtree(root)
  except (OSError,ValueError,KeyError,TypeError):continue

def cleanup_loop():
 while True:
  cleanup_once();time.sleep(60)

def readiness():
 try:
  if not (BASE/'engine/modules/scoring_v5.py').is_file() or not REFERENCE.is_file() or not Path(str(REFERENCE)+'.fai').is_file():return False
  import pysam
  with pysam.FastaFile(str(REFERENCE)) as fasta:
   if any(c not in fasta.references or fasta.get_reference_length(c)!=n for c,n in LENGTHS.items()):return False
  return (BASE/'reference/synthetic.fa.fai').is_file()
 except Exception:return False

class Handler(BaseHTTPRequestHandler):
 server_version='cfREISDOperator/2.5'
 def log_message(self,fmt,*args):pass # No job URLs or upload data in HTTP access logs.
 def respond(self,code,obj):
  data=json.dumps(obj).encode();self.send_response(code);self.send_header('Content-Type','application/json');self.send_header('Content-Length',str(len(data)));self.send_header('Cache-Control','no-store');self.end_headers();self.wfile.write(data)
 def auth(self):return bool(TOKEN) and hmac.compare_digest(self.headers.get('Authorization',''),'Bearer '+TOKEN)
 def get_job(self,job_id):
  root=ROOT/job_id
  if not root.is_dir():self.respond(404,{'error':'Job not found or expired.'});return None
  try:expired=is_expired(root)
  except FileNotFoundError:self.respond(404,{'error':'Job not found or expired.'});return None
  if expired:self.respond(410,{'error':'Job expired.'});return None
  return root
 def do_GET(self):
  if not self.auth():self.respond(401,{'error':'Operator authentication required.'});return
  path=unquote(self.path.split('?',1)[0])
  if path=='/api/public/health':self.respond(200,{'status':'ready' if readiness() else 'unavailable','assembly':ASSEMBLY,'supports_builtin_id':True,'screen_version':330,'screen_slots':screen_limit(),'retention_hours':1,'limits':{'total_mb':30,'samples':16,'enabled_enzymes':None,'pairs':None}});return
  if path=='/api/public/cohorts':self.respond(200,{'cohorts':available(REFERENCE) if ASSEMBLY=='hg38' else [],'scope':'workflow_validation_subsets','limits':{'enabled_enzymes':None,'pairs':None}});return
  cohort_match=re.fullmatch(r'/api/public/cohorts/(human_(?:gastric|healthy)_validation_v1)/targets',path)
  if cohort_match:
   try:cohort=load_cohort(cohort_match[1],REFERENCE)
   except ValueError:self.respond(404,{'error':'This cohort is not ready.'});return
   data=cohort['targets_file'].read_bytes();self.send_response(200);self.send_header('Content-Type','text/tab-separated-values');self.send_header('Content-Length',str(len(data)));self.send_header('Cache-Control','no-store');self.end_headers();self.wfile.write(data);return
  m=re.fullmatch(r'/api/public/(jobs|file)/([a-f0-9]{32})(?:/(.+))?',path)
  if not m:self.respond(404,{'error':'Not found.'});return
  root=self.get_job(m[2])
  if root is None:return
  if m[1]=='jobs':
   try:record=meta(root);policy=retention_info(root)
   except FileNotFoundError:self.respond(404,{'error':'Job not found or expired.'});return
   status_path=root/'output/status.json'
   try:status=json.loads(status_path.read_text()) if status_path.exists() else {'status':'queued','progress':0}
   except (ValueError,FileNotFoundError):status={'status':'running','progress':1}
   if status.get('status')=='completed' and not (root/'.public_ready').exists():status={'status':'running','progress':99.9,'stage':'zip'}
   self.respond(200,{'job_id':m[2],'status':status.get('status','running'),'screen_slots':screen_limit(),**({'failure_code':public_failure_code(status)} if status.get('status')=='failed' else {}),'progress':status.get('progress',0),
    **{k:status[k] for k in ('stage','unit','done','total','updated_at') if k in status},
    **({'run_scope':record['run_scope']} if record.get('run_scope') else {}),'files':sanitized_outputs(root) if status.get('status')=='completed' and (root/'output/results_bundle.zip').is_file() else [],**policy,**({'cohort':record['cohort']} if record.get('cohort') else {})});return
  if not (root/'.public_ready').exists():self.respond(404,{'error':'Outputs are not ready.'});return
  filename=m[3] or ''
  if filename not in sanitized_outputs(root):self.respond(404,{'error':'File unavailable.'});return
  target=canonical_file(root/'output',filename)
  import mimetypes
  try:src=target.open('rb')
  except FileNotFoundError:self.respond(404,{'error':'Output unavailable.'});return
  with src:
   self.send_response(200);self.send_header('Content-Type',mimetypes.guess_type(target.name)[0] or 'application/octet-stream');self.send_header('Content-Length',str(os.fstat(src.fileno()).st_size));self.send_header('Cache-Control','no-store');self.end_headers()
   shutil.copyfileobj(src,self.wfile)
 def do_POST(self):
  if not self.auth():self.respond(401,{'error':'Operator authentication required.'});return
  if self.path!='/api/public/run':self.respond(404,{'error':'Not found.'});return
  root=None
  reserved=False
  try:
   length=int(self.headers.get('Content-Length','0'))
   if not 0<length<=MAX_BODY:raise ValueError('Upload must be between 1 byte and 30 MB.')
   if (DATA/'.v32-maintenance').exists() or shutil.disk_usage(DATA).free < 3*1024**3:
    self.respond(503,{'error':'Temporarily unavailable. Please retry later.'});return
   reserved=ADMIT.acquire(blocking=False)
   if not reserved:self.respond(429,{'error':'The job queue is full. Please try again later.'});return
   raw=(f'Content-Type: {self.headers.get("Content-Type","")}\r\nMIME-Version: 1.0\r\n\r\n').encode()+self.rfile.read(length)
   msg=BytesParser(policy=policy.default).parsebytes(raw);fields={}
   if not msg.is_multipart():raise ValueError('Expected multipart input.')
   for part in msg.iter_parts():
    name=part.get_param('name',header='content-disposition')
    if name in {'fragments','enzymes','targets','protocol','use_example','cohort_id','builtin_id'}:fields.setdefault(name,[]).append({'name':part.get_filename() or name,'data':part.get_payload(decode=True) or b''})
   library=choose_builtin(fields,ASSEMBLY,DATA,BASE.parent/'public')
   cohort=None
   if ASSEMBLY!='hg38' and (fields.get('cohort_id') or fields.get('use_example',[{'data':b'0'}])[0]['data']==b'1'):raise ValueError('Select an mm10 library or upload a mouse sample.')
   if fields.get('cohort_id'):
    if len(fields['cohort_id'])!=1 or fields.get('fragments') or fields.get('use_example',[{'data':b'0'}])[0]['data']!=b'0':raise ValueError('Choose one reference cohort or the synthetic trial.')
    cohort=load_cohort(fields['cohort_id'][0]['data'].decode('ascii'),REFERENCE)
    # Keep the established parameter/TSV validator; files are selected only from the private registry.
    fields['fragments']=[{'name':'registered-cohort','data':b'registered'}]
   protocol=validate_upload(fields,registered=library is not None)
   fixture=fields.get('use_example',[{'data':b'0'}])[0]['data']==b'1'
   if not readiness():self.respond(503,{'error':'The V5 engine or reference is not ready.'});return
   job_id=secrets.token_hex(16);root=ROOT/job_id;inp=root/'input';inp.mkdir(parents=True)
   expiry=time.time()+EXECUTION_WINDOW;jwrite(root/'public_job.json',{'job_id':job_id,'retention_hours':1,'created_at':timestamp(),'expires_unix':expiry,'expires_at':datetime.fromtimestamp(expiry,timezone.utc).isoformat(),**({'cohort':public_record(cohort)} if cohort else {}),**({'builtin':public_sample(library)} if library else {})})
   samples=[];counts=[]
   if library:
    counts.append(library["fragment_count"])
    samples.append(link_input(library,inp))
   fragments=fields['fragments'] if not (cohort or library) else []
   if fixture:fragments=[{'name':sample['file'],'data':(BASE/'examples'/sample['file']).read_bytes()} for sample in json.loads((BASE/'examples/mini_manifest.json').read_text())['samples']]
   for i,item in enumerate(fragments,1):
    dest=inp/f'sample_{i:03d}.bed';counts.append(normalize_fragments(item['data'],dest));samples.append({'sample_id':f'SAMPLE_{i:03d}','fragment_file':str(indexed_path(dest))})
   if cohort:
    for i,item in enumerate(cohort['samples'],1):
     counts.append(int(item['records']))
     dest=inp/f'sample_{i:03d}.bed.gz';shutil.copyfile(item['file'],dest);shutil.copyfile(str(item['file'])+'.tbi',str(dest)+'.tbi');samples.append({'sample_id':item['entry_id'],'fragment_file':str(dest)})
   with (inp/'samples.tsv').open('w') as f:
    writer=csv.DictWriter(f,fieldnames=['sample_id','fragment_file'],delimiter='\t',lineterminator='\n');writer.writeheader();writer.writerows(samples)
   for field,name in [('enzymes','enzyme_input.tsv'),('targets','targets.tsv')]:
    data=(BASE/'examples'/name).read_bytes() if fixture else fields[field][0]['data'];(inp/name).write_bytes(data)
   (inp/'library_protocol.yaml').write_text(yaml.safe_dump(protocol,sort_keys=False))
   jwrite(inp/'counts32.json',counts)
   config=protocol['pipeline'];limit=config.get('max_fragments')
   used=sum(min(c,limit) if limit else c for c in counts)
   record=meta(root)
   record['run_scope']={'available':sum(counts),'selected':used,'samples':len(counts),
    'method':config.get('sampling_mode','reservoir') if used<sum(counts) else 'all'}
   jwrite(root/'public_job.json',record)
   EXECUTOR.submit(process_job,root,protocol,fixture)
   reserved=False
   root=None  # Ownership passes to the worker even if the submitter disconnects.
   self.respond(202,{'job_id':job_id,'status':'queued','retention_hours':1})
  except PanelUnavailable as error:
   self.respond(503,{'error':str(error)})
  except (ValueError,UnicodeError,EOFError,OSError,yaml.YAMLError) as e:
   if root and root.is_dir():shutil.rmtree(root,ignore_errors=True)
   self.respond(400,{'error':str(e) if isinstance(e,ValueError) else 'The upload could not be parsed.'})

  finally:
   if reserved:ADMIT.release()

if __name__=='__main__':
 if not TOKEN:raise SystemExit('Set CFREISD_BACKEND_TOKEN before starting the operator gateway.')
 ROOT.mkdir(exist_ok=True)
 INTERRUPTED.update(p.name for p in job_dirs() if (p/'public_job.json').is_file())
 threading.Thread(target=cleanup_loop,daemon=True).start()
 server=ThreadingHTTPServer((os.environ.get('CFREISD_GATEWAY_HOST','127.0.0.1'),int(os.environ.get('CFREISD_GATEWAY_PORT','8766'))),Handler)
 print('cfREISD operator gateway started. Configure an HTTPS reverse proxy and the Site secrets. No visitor token is needed.',flush=True)
 server.serve_forever()
