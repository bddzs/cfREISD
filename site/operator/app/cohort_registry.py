"""Only operator-validated, bounded human trial subsets are web selectable."""
import hashlib
import json
import os
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
ROOT = BASE / 'reference_cohorts'
IDS = {'human_gastric_validation_v1': 'Gastric cancer',
       'human_healthy_validation_v1': 'Healthy control'}


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def public_record(record):
    return {key: record[key] for key in (
        'id', 'label', 'species', 'tax_id', 'condition', 'assembly',
        'sample_count', 'fragment_count', 'purpose', 'sampling', 'source',
        'source_entries', 'publication_doi', 'validation_scope')}


def load_cohort(cohort_id, reference):
    if cohort_id not in IDS:
        raise ValueError('Unknown reference cohort.')
    try:
        registry = json.loads((ROOT / 'catalog.json').read_text())
        record = next(r for r in registry['cohorts'] if r['id'] == cohort_id)
        if registry.get('schema_version') != 1 or record.get('status') != 'validated':
            raise ValueError('The reference cohort has not passed workflow validation.')
        if record['condition'] != IDS[cohort_id] or record['tax_id'] != 9606 or record['assembly'] != 'hg38':
            raise ValueError('Unsupported species or reference assembly.')
        if record['validation_scope'] != 'workflow_only' or record['sample_count'] != 2:
            raise ValueError('Only the two-sample validation cohorts are enabled in this release.')
        if record['reference_fai_sha256'] != sha256(str(reference) + '.fai'):
            raise ValueError('The reference index changed. Revalidate the cohort.')
        for name, expected in record['engine_hashes'].items():
            if name not in {'scoring_v5.py', 'enzyme_engine.py', 'double_enzyme_engine.py', 'cfdna_stream.py'}:
                raise ValueError('Invalid validation record.')
            if sha256(BASE / 'engine/modules' / name) != expected:
                raise ValueError('The V5 engine changed. Revalidate the cohort.')
        paths = []
        for sample in record['samples']:
            path = (ROOT / sample['path']).resolve()
            if not path.is_relative_to(ROOT.resolve()) or path.suffix != '.gz':
                raise ValueError('Invalid cohort file registration.')
            if not 1 <= sample['records'] <= 10000 or path.stat().st_size > 8 * 1024 * 1024:
                raise ValueError('The validation subset exceeds this release limit.')
            if sha256(path) != sample['sha256'] or sha256(str(path) + '.tbi') != sample['index_sha256']:
                raise ValueError('A cohort file changed. Revalidate the cohort.')
            paths.append({**sample, 'file': path})
        if len(paths) != record['sample_count'] or sum(s['records'] for s in paths) != record['fragment_count']:
            raise ValueError('The sample inventory is inconsistent.')
        target = (ROOT / record['targets_path']).resolve()
        if not target.is_relative_to(ROOT.resolve()) or sha256(target) != record['targets_sha256']:
            raise ValueError('The validation targets changed.')
        return {**record, 'samples': paths, 'targets_file': target}
    except (OSError, KeyError, StopIteration, TypeError, json.JSONDecodeError):
        raise ValueError('The reference cohort is not prepared and validated yet.') from None


def available(reference):
    result = []
    for cohort_id in IDS:
        try:
            result.append(public_record(load_cohort(cohort_id, reference)))
        except ValueError:
            continue
    return result
