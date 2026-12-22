"""Exercise job retention on an isolated filesystem with a controlled clock."""
from pathlib import Path
import fcntl
import json
import os
import sys
import tempfile
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'operator/app'))
import public_gateway as gateway


def check(g):
    with tempfile.TemporaryDirectory() as folder:
        base = Path(folder)
        jobs = base / 'public_jobs'
        jobs.mkdir()
        t = 1800000000
        marker = base / 'reference_cohorts' / 'preserve'
        marker.parent.mkdir()
        marker.touch()
        with patch.object(g, 'ROOT', jobs), patch.object(g, 'INTERRUPTED', set()):
            def create(index, state, legacy=False):
                path = jobs / f'{index:032x}'
                (path / 'output').mkdir(parents=True)
                (path / 'input').mkdir()
                (path / 'input/upload.tsv').touch()
                record = {'expires_unix': t + 72 * 3600, 'job_id': path.name}
                if not legacy:
                    record['retention_hours'] = 1
                g.jwrite(path / 'public_job.json', record)
                if state != 'queued':
                    g.jwrite(path / 'output/status.json', {'status': state})
                    os.utime(path / 'output/status.json', (t, t))
                return path

            success = create(1, 'completed')
            (success / '.public_ready').touch()
            (success / 'output/results_bundle.zip').touch()
            (success / 'output/tmp').mkdir()
            (success / 'operator.log').touch()
            (success / 'input/reference-link').symlink_to(marker)
            os.utime(success / '.public_ready', (t, t))
            failed = create(2, 'failed')
            queued = create(3, 'queued')
            running = create(4, 'running')
            packing = create(5, 'completed')
            legacy = create(6, 'failed', legacy=True)
            (jobs / ('f' * 32)).symlink_to(marker.parent, target_is_directory=True)
            for job in (success, failed):
                g.save_deadline(job)
                assert g.meta(job)['expires_unix'] == t + 3600
            for job in (queued, running, packing):
                assert g.retention_info(job) == {'expires_at': None, 'retention_hours': 1}
            with patch.object(g.time, 'time', return_value=t + 3599):
                g.cleanup_once()
                assert success.exists() and failed.exists() and not g.is_expired(success)
            with patch.object(g.time, 'time', return_value=t + 3600):
                assert g.is_expired(success)
                g.cleanup_once()
                assert not success.exists() and not failed.exists()
                assert all(p.exists() for p in (queued, running, packing, legacy, marker))
                assert g.retention_info(legacy)['retention_hours'] == 72
            with (running / '.worker.lock').open('a') as lease:
                fcntl.flock(lease, fcntl.LOCK_EX)
                assert g.recover_interrupted(running) is False
                assert json.loads((running / 'output/status.json').read_text())['status'] == 'running'
            assert g.recover_interrupted(running) is True
            assert json.loads((running / 'output/status.json').read_text())['status'] == 'failed'
            assert g.meta(running)['finished_at']
            previous_expiry = g.meta(running)['expires_unix']
            g.save_deadline(running)
            assert g.meta(running)['expires_unix'] == previous_expiry
            assert marker.is_file()


if __name__ == '__main__':
    check(gateway)
    print('PASS: exact one-hour boundary, complete job directory removal, queued/running/packaging protection, legacy expiry and crash recovery.')
