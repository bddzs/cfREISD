"""Resolve full registered fragment libraries from an atomically published release."""
from pathlib import Path
import errno
import json
import os
import re


class PanelUnavailable(RuntimeError):
    pass


def _file(base, relative):
    path = Path(relative)
    if path.is_absolute() or '..' in path.parts:
        raise ValueError('Invalid catalog path')
    path = (base / path).resolve(strict=True)
    if not path.is_relative_to(base) or not path.is_file() or not path.stat().st_size:
        raise ValueError('Missing catalog file')
    return path


def catalog(data, public):
    """Readers pin one release directory before reading its manifest and files."""
    try:
        directory = (Path(data) / 'full-panel').resolve(strict=True)
        release = (directory / 'current').resolve(strict=True)
        if not release.is_relative_to(directory) or release == directory:
            raise ValueError('Invalid release')
        manifest = json.loads(_file(release, 'manifest.json').read_text())
        if manifest.get('full_library') is not True or manifest.get('data_scope') != 'full':
            raise ValueError('This release is not a full library')
        expected = json.loads((Path(public) / 'fragment-library/curated/catalog.json').read_text())
        expected_ids = {row['sample_id']: row['assembly'] for row in expected}
        counts = {a: list(expected_ids.values()).count(a) for a in ('hg38', 'mm10')}
        if len(expected_ids) != 21 or counts != {'hg38':18, 'mm10':3}:
            raise ValueError('Unexpected curated inventory')
        samples = {}
        for item in manifest['samples']:
            sid, assembly = item['sample_id'], item['assembly']
            if not re.fullmatch(r'(EE|SRR)[0-9]+', sid) or sid in samples or expected_ids.get(sid) != assembly:
                raise ValueError('Invalid sample identity')
            if item.get('full_library') is not True or not re.fullmatch('[a-f0-9]{64}', item.get('index_sha256', '')):
                raise ValueError('Missing full-sample receipt')
            if type(item['fragment_count']) is not int or item['fragment_count'] <= 0:
                raise ValueError('Invalid retained count')
            digest = item.get('bed_sha256') or item.get('sha256')
            if not digest or not re.fullmatch('[a-f0-9]{64}', digest):
                raise ValueError('Missing BED digest')
            bed = _file(release, item['bed'])
            index = _file(release, item['bed'] + '.tbi')
            if not bed.name.endswith('.bed.gz') or str(index) != str(bed)+'.tbi':
                raise ValueError('Invalid indexed BED path')
            samples[sid] = {'sample_id':sid, 'assembly':assembly, 'fragment_count':item['fragment_count'],
                            'bed_sha256':digest, 'bed':bed, 'index':index}
        if samples.keys() != expected_ids.keys():
            raise ValueError('Incomplete release')
        return samples
    except (OSError, ValueError, TypeError, KeyError) as error:
        raise PanelUnavailable('The verified full sample panel is not available on this server.') from error


def public_sample(entry):
    return {k:entry[k] for k in ('sample_id','assembly','fragment_count','bed_sha256')}


def choose_builtin(fields, assembly, data, public):
    ids = fields.get('builtin_id', [])
    if not ids:
        return None
    if (len(ids) != 1 or fields.get('fragments') or fields.get('cohort_id') or
            any(v['data'] != b'0' for v in fields.get('use_example', []))):
        raise ValueError('Select either one registered sample or an upload.')
    sid = ids[0]['data'].decode('ascii')
    library = catalog(data, public).get(sid)
    if not library or library['assembly'] != assembly:
        raise ValueError('Select a registered sample for this assembly.')
    return library


def link_input(library, inputs):
    # Hardlinks pin these exact files against a future release change; no copies.
    # A separate source volume uses an absolute version-specific symlink instead.
    dst = inputs / 'registered.bed.gz'
    for src, name in ((library['bed'], dst), (library['index'], Path(str(dst)+'.tbi'))):
        try:
            os.link(src, name)
        except OSError as error:
            if error.errno not in (errno.EXDEV, errno.EACCES, errno.EPERM):
                raise
            name.symlink_to(src)
    return {'sample_id':library['sample_id'], 'fragment_file':str(dst)}
