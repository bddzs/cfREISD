"""One private, restart-aware whole-genome analysis queue for a single Linux host."""
import fcntl
import hashlib
import hmac
import json
import os
from pathlib import Path
import re
import secrets
import shutil
import signal
import sqlite3
import subprocess
import sys
import threading
import time


SITE_ENZYMES = dict(zip(
    'MspI HhaI HpyCH4IV TaqI AluI HaeIII MseI RsaI EcoRI HindIII BamHI PstI EcoRV KpnI XbaI XhoI BfaI HpyCH4V MluCI'.split(),
    'C^CGG GCG^C A^CGT T^CGA AG^CT GG^CC T^TAA GT^AC G^AATTC A^AGCTT G^GATCC CTGCA^G GAT^ATC GGTAC^C T^CTAGA C^TCGAG C^TAG TG^CA ^AATT'.split()
))
TOKEN_RE = re.compile(r'[A-Za-z0-9_-]{32,100}')


class Problem(Exception):
    def __init__(self, code, message):
        self.code = code
        super().__init__(message)


def checked_request(raw):
    if not isinstance(raw, dict) or raw.get('assembly') not in ('hg38', 'mm10'):
        raise Problem(400, 'Select hg38 or mm10.')
    if set(raw) - {'assembly', 'enzymes', 'min_bp', 'max_bp', 'ends', 'limit', 'seed'}:
        raise Problem(400, 'Unknown analysis field.')
    enzymes = raw.get('enzymes')
    if not isinstance(enzymes, list) or not 1 <= len(enzymes) <= 2:
        raise Problem(400, 'Select one or two enzymes.')
    names = []
    for enzyme in enzymes:
        name = enzyme.get('enzyme_name') if isinstance(enzyme, dict) else enzyme
        if not isinstance(name, str) or name not in SITE_ENZYMES or name in names:
            raise Problem(400, 'Choose distinct enzymes from the supported table.')
        if isinstance(enzyme, dict) and enzyme.get('recognition_sequence') != SITE_ENZYMES[name]:
            raise Problem(400, 'The recognition sequence differs from the supported enzyme table.')
        names.append(name)
    low, high, limit = raw.get('min_bp', 100), raw.get('max_bp', 250), raw.get('limit', 1000)
    if any(type(n) is not int for n in (low, high, limit)) or not 1 <= low <= high <= 10000 or not 1 <= limit <= 2000:
        raise Problem(400, 'Use a 1–10,000 bp length range and a sample limit of 1–2,000.')
    ends = raw.get('ends', 'both_end')
    if ends not in ('both_end', 'single_end') or raw.get('seed', 1) != 1:
        raise Problem(400, 'Select both_end or single_end and use seed 1.')
    return {'assembly':raw['assembly'], 'enzymes':[{'enzyme_name':n, 'recognition_sequence':SITE_ENZYMES[n]} for n in names], 'min_bp':low,'max_bp':high,'ends':ends,'limit':limit,'seed':1}


class TheoryQueue:
    def __init__(self, state, cli, refs, *, slots=8, timeout=7200, ttl=3600):
        self.state, self.cli, self.refs = Path(state).resolve(), Path(cli).resolve(), Path(refs).resolve()
        self.slots, self.timeout, self.ttl = slots, timeout, ttl
        self.state.mkdir(parents=True, exist_ok=True, mode=0o700)
        self.lease = (self.state / 'service.lock').open('a')
        fcntl.flock(self.lease, fcntl.LOCK_EX | fcntl.LOCK_NB)
        self.wake, self.stop = threading.Event(), threading.Event()
        self.proc = None
        with self.connection() as conn:
            conn.execute('CREATE TABLE IF NOT EXISTS jobs (id TEXT PRIMARY KEY, digest TEXT NOT NULL, status TEXT NOT NULL, created REAL NOT NULL, finished REAL)')
            conn.execute("UPDATE jobs SET status='failed', finished=? WHERE status='running'", (time.time(),))
        self.reap()
        self.worker = threading.Thread(target=self.work, daemon=True)
        self.cleaner = threading.Thread(target=self.clean, daemon=True)
        self.worker.start()
        self.cleaner.start()

    def connection(self):
        return sqlite3.connect(self.state / 'jobs.sqlite', timeout=10)

    def has_reference(self, assembly):
        return self.cli.is_file() and (self.refs / assembly / 'manifest.json').is_file()

    def enqueue(self, params):
        if not self.has_reference(params['assembly']):
            raise Problem(503, 'The reference index for this assembly is not installed.')
        job, key = secrets.token_hex(16), secrets.token_urlsafe(32)
        path = self.state / job
        with self.connection() as conn:
            conn.execute('BEGIN IMMEDIATE')
            active = conn.execute("SELECT COUNT(*) FROM jobs WHERE status IN ('queued','running')").fetchone()[0]
            if active >= self.slots:
                raise Problem(429, 'The analysis queue is full. Retry after another job finishes.')
            path.mkdir(mode=0o700)
            try:
                (path / 'request.json').write_text(json.dumps(params), encoding='utf-8')
                conn.execute("INSERT INTO jobs VALUES (?,?, 'queued', ?, NULL)", (job, hashlib.sha256(key.encode()).hexdigest(), time.time()))
                conn.commit()
            except Exception:
                shutil.rmtree(path, ignore_errors=True)
                raise
        self.wake.set()
        return {'job_id':job,'job_key':key,'key':key,'status':'queued','retention_hours':1}

    def get(self, job, key):
        if not TOKEN_RE.fullmatch(key or ''):
            raise Problem(403, 'A private job key is required.')
        with self.connection() as conn:
            row = conn.execute('SELECT digest,status,finished FROM jobs WHERE id=?', (job,)).fetchone()
        if not row or not hmac.compare_digest(hashlib.sha256(key.encode()).hexdigest(), row[0]):
            raise Problem(404, 'Job unavailable or expired.')
        if row[2] is not None and row[2]+self.ttl <= time.time():
            raise Problem(410, 'Job expired.')
        return {'job_id':job,'status':row[1], 'retention_hours':1, 'expires_unix':row[2]+self.ttl if row[2] else None}

    def run(self, job):
        path = self.state/job
        result = path/'result.json'
        # No gateway secrets in the local analysis subprocess environment.
        child_env = {k:v for k,v in os.environ.items() if k in {'PATH','LANG','LC_ALL','PYTHONPATH','LD_LIBRARY_PATH','TMPDIR','CFREISD_MAP_BINARY'}}
        with (path/'operator.log').open('ab') as log:
            self.proc = subprocess.Popen([sys.executable, str(self.cli), '--input',str(path/'request.json'),'--output',str(result),'--data-root',str(self.refs)], stdout=log, stderr=log, cwd=path, env=child_env, start_new_session=True, pass_fds=(self.lease.fileno(),))
            try:
                code = self.proc.wait(timeout=self.timeout)
            except subprocess.TimeoutExpired:
                self.kill_child()
                code = -1
            finally:
                self.proc = None
        if code or not result.is_file() or result.stat().st_size > 16*1024*1024:
            return 'failed'
        obj = json.loads(result.read_bytes()); params = json.loads((path/'request.json').read_bytes())
        if obj.get('assembly') != params['assembly'] or obj.get('status') in {'failed','error'}:
            return 'failed'
        return 'completed' if all((path/f).is_file() for f in ('fragments.tsv','summary.svg')) else 'failed'

    def kill_child(self):
        child = self.proc
        if child is not None and child.poll() is None:
            try: os.killpg(child.pid, signal.SIGKILL)
            except ProcessLookupError: pass
            child.wait()

    def work(self):
        while not self.stop.is_set():
            with self.connection() as conn:
                row=conn.execute("SELECT id FROM jobs WHERE status='queued' ORDER BY created,id LIMIT 1").fetchone()
                if row: conn.execute("UPDATE jobs SET status='running' WHERE id=?",row)
            if row:
                try: status=self.run(row[0])
                except Exception: status='failed'
                with self.connection() as conn:
                    conn.execute('UPDATE jobs SET status=?, finished=? WHERE id=?',(status,time.time(),row[0]))
            else:
                self.wake.wait(2); self.wake.clear()

    def reap(self):
        cutoff=time.time()-self.ttl
        with self.connection() as conn:
            for (job,) in conn.execute('SELECT id FROM jobs WHERE finished<=?',(cutoff,)).fetchall():
                if re.fullmatch('[a-f0-9]{32}',job):
                    path=self.state/job
                    if path.exists(): shutil.rmtree(path)
                    conn.execute('DELETE FROM jobs WHERE id=?',(job,))
            # Remove old orphaned input directories left by an interrupted transaction.
            for path in self.state.iterdir():
                if re.fullmatch('[a-f0-9]{32}',path.name) and path.stat().st_mtime<cutoff and not conn.execute('SELECT 1 FROM jobs WHERE id=?',(path.name,)).fetchone():
                    shutil.rmtree(path)

    def clean(self):
        while not self.stop.wait(30):
            try: self.reap()
            except OSError: pass

    def close(self):
        self.stop.set(); self.wake.set(); self.kill_child(); self.worker.join(timeout=3); self.cleaner.join(timeout=1)
        self.lease.close()
