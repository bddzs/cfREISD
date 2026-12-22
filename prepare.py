"""Prepare both references and all libraries on the existing persistent data volume."""
from pathlib import Path
import os
import shutil
import signal
import subprocess
import sys
import time

data = Path('/var/lib/cfreisd')
reserve = 4 * 1024**3
source = Path('/srv/cfreisd')
os.environ['PYTHONUNBUFFERED'] = '1'
commands = [[sys.executable, str(source/'tools/prepare_reference.py'), a] for a in ('hg38','mm10')]
commands.append([sys.executable, '/opt/full21/ingest/full_samples.py', '--threads', os.environ.get('CFREISD_IMPORT_THREADS','2')])
for cmd in commands:
    if shutil.disk_usage(data).free < reserve:
        sys.exit('Under 4 GiB free on the data volume. Expand the disk and rerun.')
    proc = subprocess.Popen(cmd, start_new_session=True)
    try:
        while proc.poll() is None:
            if shutil.disk_usage(data).free < reserve:
                raise SystemExit('Paused to protect the data volume (under 4 GiB free). Expand the disk and rerun.')
            time.sleep(2)
        if proc.returncode:
            sys.exit(proc.returncode)
    finally:
        if proc.poll() is None:
            os.killpg(proc.pid, signal.SIGTERM)
            proc.wait()
