"""V32. Isolated task state and reproducible parent-fragment selection.
One Meter per V5 subprocess. Only sanitized numeric counters go through the API.
"""
import csv, hashlib, itertools, json, os, random, shutil, time, tempfile
from pathlib import Path
import pysam
from modules import scoring_v5
from modules.cfdna_stream import stream_fragments, _parse_fragment
from modules.contig_policy import CANONICAL_CONTIGS

def space(path):
    if shutil.disk_usage(path).free < 2 * 1024**3:
        raise OSError("Insufficient free space for output")

class Meter:
    def __init__(self, path, write, samples, limit, mode, seed, singles, pairs):
        self.path, self.write, self.limit, self.mode, self.seed = path, write, limit, mode, seed
        self.clock, self.last = 0, 0
        self.ids = [s['sample_id'] for s in samples]
        countfile = path.parent.parent/'input'/'counts32.json'
        if countfile.exists():
            self.counts = json.loads(countfile.read_text())
        else:  # Operator CLI outside the HTTP gateway
            self.counts = [sum(1 for _ in stream_fragments(s['fragment_file'], allowed_contigs=CANONICAL_CONTIGS)) for s in samples]
        if len(samples)!=len(self.counts) or any(type(c)!=int or c<=0 for c in self.counts):
            raise ValueError('Invalid sample counts')
        self.used = [min(c,limit) if limit else c for c in self.counts]
        self.total = sum(self.used)
        self.temp = path.parent/'tmp'
        self.cap = limit and any(a<b for a,b in zip(self.used,self.counts))
        # Map completed work to phase intervals. Never use elapsed time to increase progress.
        left = 18 if self.cap else 5
        split = left + (94-left)*(max(1,singles)/(max(1,singles)+max(1,pairs)))**0.6
        split = max(left+16, min(77,split))
        self.phases = {}
        if singles:self.phases['single'] = (left,split if pairs else 94)
        if pairs:self.phases['double'] = (split if singles else left,94)
        self.bg = None

    def emit(self, stage, lo, hi, n=0, total=0, unit='', force=False):
        now=time.monotonic()
        if not force and now-self.clock < 0.7:return
        self.clock=now
        space(self.path.parent)
        p=lo+(hi-lo)*min(n,total)/total if total else lo
        self.last=max(self.last,round(p,2))
        self.write(self.path,'running',self.last,stage,stage=stage,done=n,total=total,unit=unit,
                   selected=self.total,available=sum(self.counts),sampling=self.mode if self.cap else 'all')

    def builtin_cache(self, sample, k):
        # Cache only standard draws of the operator's public reference libraries.
        # No upload, target, user-selected seed or private job information in shared storage.
        if (self.mode!='uniform' or self.seed!=20260901 or len(self.ids)!=1 or
                k not in (10000,50000,200000) or not os.environ.get('CFREISD_DATA')):
            return None
        info=self.path.parent.parent/'public_job.json'
        if not info.is_file():return None
        record=json.loads(info.read_text()).get('builtin')
        if not record or record['sample_id']!=sample['sample_id']:return None
        path=Path(sample['fragment_file'])
        if path.name!='registered.bed.gz':return None
        def identity(p):
            a=p.stat()
            return (a.st_dev,a.st_ino,a.st_mtime_ns,a.st_size)
        import sys
        version=(sys.version_info[:2],pysam.__version__,sorted(CANONICAL_CONTIGS))
        identity_key=(version,record['assembly'],record['bed_sha256'],self.counts[0],k,self.seed,
                      identity(path),identity(Path(str(path)+'.tbi')))
        key=hashlib.sha256(repr(identity_key).encode()+Path(__file__).read_bytes()).hexdigest()
        folder=Path(os.environ['CFREISD_DATA'])/'v32-builtin'
        folder.mkdir(exist_ok=True,mode=0o700)
        return folder/(key+'.bed')

    def prepare(self, samples):
        """Select from all eligible rows once, reuse the same selected parents across modes."""
        if not self.cap:return
        total=sum(k if self.mode=='head' else c for c,k in zip(self.counts,self.used) if k<c)
        base=0
        for i,sample in enumerate(samples):
            n,k=self.counts[i],self.used[i]
            if k==n:continue
            self.emit('select',5,18,base,total,'parents',True)
            cache=self.builtin_cache(sample,k)
            if cache and cache.is_file():
                shutil.copyfile(cache,self.file(i))
                self.emit('reuse',18,18,k,k,'parents',True)
                return
                continue
            rng=random.Random(self.seed+i)
            with pysam.TabixFile(sample['fragment_file']) as tab, self.file(i).open('w') as out:
                rows=(row for chrom in tab.contigs if chrom in CANONICAL_CONTIGS for row in tab.fetch(chrom))
                if self.mode=='head':
                    for m in range(k):
                        out.write(next(rows)+'\n')
                        if m%4096==0:self.emit('select',5,18,base+m+1,total,'parents')
                    base+=k
                    continue
                if self.mode=='uniform':
                    # Exact simple random sample without replacement, duplicate intervals stay distinct.
                    # Random.sample on a range avoids allocating one object per input fragment.
                    places=iter(sorted(rng.sample(range(n),k)))
                    target=next(places,None)
                    pos=0
                    while pos<n:
                        stop=min(n,pos+65536)
                        while target is not None and target<stop:
                            row=next(itertools.islice(rows,target-pos,None))
                            out.write(row+'\n')
                            pos=target+1
                            target=next(places,None)
                        if pos<stop:
                            next(itertools.islice(rows,stop-pos-1,None))
                        pos=stop
                        self.emit('select',5,18,base+pos,total,'parents')
                    if next(rows,None) is not None or target is not None:
                        raise ValueError('Registered row count differs from stream')
                else:
                    # Preserve the original V5 reservoir order and RNG calls for existing protocols.
                    res=[]
                    seen=0
                    for seen,line in enumerate(rows,1):
                        if seen<=k:res.append(line)
                        else:
                            j=rng.randrange(seen)
                            if j<k:res[j]=line
                        if seen%8192==0:self.emit('select',5,18,base+seen,total,'parents')
                    if seen!=n:raise ValueError('Registered row count differs from stream')
                    def key(row):
                        f=_parse_fragment(row)
                        return f['chrom'],f['start'],f['end']
                    res.sort(key=key)
                    for row in res:out.write(row+'\n')
                    del res
                base+=n
            if cache:
                with tempfile.TemporaryDirectory(dir=cache.parent) as tmp:
                    ready=Path(tmp)/'selected.bed'
                    shutil.copyfile(self.file(i),ready)
                    os.replace(ready,cache)
        self.emit('select',5,18,total,total,'parents',True)

    def file(self,i):return self.temp/('selected_%03d.bed'%i)

    def fragments(self,sample,i,phase):
        start,end=self.phases[phase]
        finish=start+(end-start)*.82
        prev=sum(self.used[:i])
        self.emit(phase,start,finish,prev,self.total,'parents',True)
        def read():
            if self.used[i]<self.counts[i]:
                with self.file(i).open() as src:
                    for line in src:yield _parse_fragment(line)
            else:
                yield from stream_fragments(sample['fragment_file'],allowed_contigs=CANONICAL_CONTIGS)
        count=0
        for count,row in enumerate(read(),1):
            yield row
            if count%128==0:self.emit(phase,start,finish,prev+count,self.total,'parents')
        if count!=self.used[i]:raise ValueError('Input row count mismatch')
        self.emit(phase,start,finish,prev+count,self.total,'parents',True)

    def score(self,phase,stats,valid_file,reference,target,summary,output,protocol):
        start,end=self.phases[phase]
        lo=start+(end-start)*.82
        self.emit('background',lo,lo,force=True)
        # Cache only reference-derived statistics. The user-supplied target tables never enter this cache.
        ref=Path(reference)
        st=ref.stat()
        ident=(str(ref.resolve()),st.st_dev,st.st_ino,st.st_size,st.st_mtime_ns,st.st_ctime_ns,sorted(CANONICAL_CONTIGS))
        key=hashlib.sha256(repr(ident).encode()+Path(str(ref)+'.fai').read_bytes()+Path(scoring_v5.__file__).read_bytes()).hexdigest()
        cache=Path(os.environ.get('CFREISD_DATA',self.temp))/'v32-reference'
        cache.mkdir(exist_ok=True,mode=0o700)
        target_cache=cache/(key+'.json')
        local=Path(output)/'reference_background.json'
        if not target_cache.exists():
            with tempfile.TemporaryDirectory(dir=cache) as tmp:
                ready=Path(tmp)/'background.json'
                scoring_v5._genome_cpg_density(reference,str(ready))
                os.replace(ready,target_cache)
        shutil.copyfile(target_cache,local)
        total=sum(int(v.get('valid_subfragments',0)) for v in stats.values())
        lo=lo+(end-lo)*.12
        self.emit('score_'+phase,lo,end,0,total,'products',True)
        # The scorer runs in its own process. Wrap only its valid TSV reader and restore on error.
        def observed(reader):
            for j,row in enumerate(reader,1):
                yield row
                if j%2048==0:self.emit('score_'+phase,lo,end,j,total,'products')
        class CSV:
            def __getattr__(self,name):return getattr(csv,name)
            def DictReader(self,file,*args,**kwargs):
                r=csv.DictReader(file,*args,**kwargs)
                return observed(r) if getattr(file,'name',None)==valid_file else r
        old=scoring_v5.csv
        try:
            scoring_v5.csv=CSV()
            scoring_v5.calculate_all_scores(valid_file,reference,target,summary,output,protocol=protocol)
        finally:scoring_v5.csv=old
        self.emit('score_'+phase,lo,end,total,total,'products',True)

    def report(self):
        return [{'sample_id':s,'available':n,'processed':u,'method':self.mode if u<n else 'all','seed':self.seed+i}
                for i,(s,n,u) in enumerate(zip(self.ids,self.counts,self.used))]
