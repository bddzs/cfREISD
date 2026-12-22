#!/usr/bin/env python3
"""Prepare tiny real-data subsets, then separately validate V5 before registration.

No full FASTQ or whole fragment file is downloaded. A coordinate-prefix subset
is deliberately used only for workflow checks, never cohort inference.
"""
import argparse
import collections
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys
import time
import urllib.request
import zlib

from cohort_registry import IDS, sha256

CANONICAL = {f'chr{i}' for i in range(1, 23)} | {'chrX', 'chrY'}
RANGE_BYTES = 1024 * 1024


def write_json(path, value):
    tmp = path.with_suffix('.writing')
    tmp.write_text(json.dumps(value, indent=2), encoding='utf-8')
    tmp.replace(path)


def read_plan(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    expected = {'EE87893': 'Gastric cancer', 'EE87894': 'Gastric cancer',
                'EE87920': 'Healthy', 'EE87921': 'Healthy'}
    if len(rows) != 4 or {r['entry_id']: r['disease'] for r in rows} != expected:
        raise ValueError('Use the supplied four-entry gastric/healthy plan.')
    for r in rows:
        url = ('https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org/'
               f"entries/{r['entry_id']}/hg38/{r['entry_id']}.hg38.frag.tsv.bgz")
        if r['fragment_url'] != url or r['assembly'] != 'hg38' or r['tax_id'] != '9606':
            raise ValueError('Unexpected source, species or assembly in the plan.')
    return rows


def read_bgzf_prefix(payload):
    """Use only complete gzip members whose CRC and ISIZE both validate."""
    chunks, position, blocks = [], 0, 0
    while position + 18 <= len(payload):
        if payload[position:position + 4] != b'\x1f\x8b\x08\x04':
            raise ValueError('The source is not the expected BGZF format.')
        xlen = struct.unpack_from('<H', payload, position + 10)[0]
        extra = payload[position + 12:position + 12 + xlen]
        cursor, block_size = 0, None
        while cursor + 4 <= len(extra):
            sub_id = extra[cursor:cursor + 2]
            sub_len = struct.unpack_from('<H', extra, cursor + 2)[0]
            if sub_id == b'BC' and sub_len == 2:
                block_size = struct.unpack_from('<H', extra, cursor + 4)[0] + 1
            cursor += 4 + sub_len
        if block_size is None or not 26 <= block_size <= 65536:
            raise ValueError('Missing or invalid BGZF block size.')
        if position + block_size > len(payload):
            break  # The Range response may end inside a block; never use it.
        chunks.append(zlib.decompress(payload[position:position + block_size], 31))
        blocks += 1
        position += block_size
    text = b''.join(chunks)
    # The last complete gzip member may end inside a TSV line.
    newline = text.rfind(b'\n')
    if newline < 0 or not blocks:
        raise ValueError('No complete fragment records in the verified BGZF prefix.')
    return text[:newline + 1].decode('utf-8'), {
        'complete_bgzf_blocks': blocks, 'verified_compressed_bytes': position,
        'ignored_partial_block_bytes': len(payload) - position,
        'verified_prefix_sha256': hashlib.sha256(payload[:position]).hexdigest()}


def download_prefix(row):
    req = urllib.request.Request(row['fragment_url'], headers={
        'Range': f'bytes=0-{RANGE_BYTES - 1}', 'Accept-Encoding': 'identity',
        'User-Agent': 'cfREISD-public-data-workflow-trial/1.0'})
    with urllib.request.urlopen(req, timeout=45) as response:
        if response.status != 206:
            raise ValueError('The provider did not honor the bounded Range request; full download refused.')
        match = re.fullmatch(r'bytes 0-(\d+)/(\d+)', response.headers.get('Content-Range', ''))
        if not match or int(match[1]) >= RANGE_BYTES or int(match[2]) != int(row['expected_bytes']):
            raise ValueError('The source size or Range response changed. Recheck the plan.')
        etag = response.headers.get('ETag', '').strip('"')
        if etag != row['provider_etag']:
            raise ValueError('The source object changed. Recheck the download plan.')
        payload = response.read(RANGE_BYTES + 1)
        if len(payload) != int(match[1]) + 1:
            raise ValueError('The bounded response is incomplete.')
    text, receipt = read_bgzf_prefix(payload)
    return text, {**receipt, 'downloaded_bytes': len(payload),
                  'source_total_bytes': int(row['expected_bytes']), 'provider_etag': etag,
                  'range': f'bytes=0-{len(payload)-1}', 'source_url': row['fragment_url']}


def filter_records(text, sizes, limit):
    rows, stat, seen = [], collections.Counter(), set()
    previous_chrom, previous_start = None, -1
    for line in text.splitlines():
        if not line or line.startswith('#'):
            continue
        fields = line.split('\t')
        if len(fields) != 5 or fields[4] not in {'+', '-'}:
            raise ValueError('Expected chrom/start/end/MAPQ/strand.')
        chrom, start, end, mapq = fields[0], int(fields[1]), int(fields[2]), int(fields[3])
        stat['prefix_records_inspected'] += 1
        if chrom not in CANONICAL:
            stat['excluded_contig'] += 1
            continue
        if not 0 <= start < end <= sizes[chrom]:
            raise ValueError('A source coordinate is outside the selected reference.')
        if mapq < 30:
            stat['excluded_low_mapq'] += 1
            continue
        if chrom != previous_chrom:
            if chrom in seen:
                raise ValueError('Source contigs are not grouped.')
            seen.add(chrom)
            previous_chrom, previous_start = chrom, -1
        if start < previous_start:
            raise ValueError('Source coordinates are not sorted.')
        previous_start = start
        rows.append((chrom, start, end))
        if len(rows) == limit:
            break
    if len(rows) != limit:
        raise ValueError(f'Only {len(rows)} suitable records in the bounded prefix. No unbounded download was attempted.')
    stat['selected_records'] = len(rows)
    return rows, dict(stat)


def create_targets(path, records, fasta):
    cpgs, regions = set(), []
    for sample in records:
        chrom = sample[0][0]
        start = min(r[1] for r in sample if r[0] == chrom)
        end = max(r[2] for r in sample if r[0] == chrom)
        # Select real reference CpGs within the inspected coordinates only.
        for r in sample:
            sequence = fasta.fetch(r[0], r[1], r[2]).upper()
            for match in re.finditer('CG', sequence):
                cpgs.add((r[0], r[1] + match.start(), r[1] + match.start() + 2))
                if len(cpgs) >= 120:
                    break
            if len(cpgs) >= 120:
                break
        regions.append((chrom, start, end))
    if not cpgs:
        raise ValueError('No reference CpGs found in the validation subset.')
    with path.open('w') as f:
        f.write('chrom\tstart\tend\ttarget_id\ttarget_type\tweight\n')
        for i, (chrom, start, end) in enumerate(sorted(cpgs), 1):
            f.write(f'{chrom}\t{start}\t{end}\tdebug_CpG_{i}\tCpG\t1\n')
        for i, (chrom, start, end) in enumerate(regions, 1):
            f.write(f'{chrom}\t{start}\t{end}\tdebug_ROI_{i}\tROI\t1\n')


def prepare(args):
    import pysam
    app, reference = args.app.resolve(), args.reference.resolve()
    sizes = {}
    with pysam.FastaFile(str(reference)) as fasta:
        sizes = dict(zip(fasta.references, fasta.lengths))
        if not CANONICAL.issubset(sizes):
            raise ValueError('The hg38 reference must include chr1-22, chrX and chrY.')
        root = app / 'reference_cohorts' / time.strftime('trial_%Y%m%d_%H%M%S')
        root.mkdir(parents=True, exist_ok=False)
        all_records, samples = {}, []
        for row in read_plan(args.plan):
            text, receipt = download_prefix(row)
            rows, counts = filter_records(text, sizes, args.records)
            folder = root / row['entry_id']
            folder.mkdir()
            plain = folder / 'fragments.bed'
            plain.write_text(''.join(f'{c}\t{s}\t{e}\n' for c, s, e in rows))
            bgz = folder / 'fragments.bed.gz'
            pysam.tabix_compress(str(plain), str(bgz))
            pysam.tabix_index(str(bgz), preset='bed', zerobased=True)
            plain.unlink()
            with pysam.TabixFile(str(bgz)) as indexed:
                if sum(1 for _ in indexed.fetch()) != len(rows):
                    raise ValueError('Tabix read-back count differs from the selected record count.')
            write_json(folder / 'source_qc.json', {**receipt, **counts,
                'entry_id': row['entry_id'], 'source_assembly': 'hg38', 'min_mapq': 30,
                'sampling': 'coordinate_prefix', 'scientific_validation': False,
                'duplicates': 'Source coordinate multiplicity retained; no additional coordinate deduplication.'})
            samples.append({'entry_id': row['entry_id'], 'condition': row['disease'],
                'path': str(bgz.relative_to(app / 'reference_cohorts')), 'records': len(rows),
                'sha256': sha256(bgz), 'index_sha256': sha256(str(bgz) + '.tbi')})
            all_records[row['entry_id']] = rows
            print(json.dumps({'prepared': row['entry_id'], 'records': len(rows),
                              'downloaded_bytes': receipt['downloaded_bytes']}), flush=True)
        for group, condition in [('gastric', 'Gastric cancer'), ('healthy', 'Healthy')]:
            create_targets(root / (group + '_targets.tsv'),
                           [all_records[s['entry_id']] for s in samples if s['condition'] == condition], fasta)
    write_json(root / 'prepared.json', {'samples': samples,
        'reference_fai_sha256': sha256(str(reference) + '.fai'), 'scientific_validation': False,
        'purpose': 'Coordinate-prefix workflow trial; not a random or representative cohort.'})
    (app / 'reference_cohorts' / 'latest_prepared.txt').write_text(root.name + '\n')
    print(json.dumps({'status': 'prepared_not_web_enabled', 'prepared_dir': str(root),
        'total_records': sum(s['records'] for s in samples), 'full_fragment_files_downloaded': False,
        'next_step': 'Run this script with validate --prepared-dir followed by the prepared_dir above.'}, indent=2))


def validate(args):
    import yaml
    app, reference = args.app.resolve(), args.reference.resolve()
    root = args.prepared_dir.resolve()
    if not root.is_relative_to((app / 'reference_cohorts').resolve()):
        raise ValueError('Use a prepared trial inside the installed reference_cohorts directory.')
    prepared = json.loads((root / 'prepared.json').read_text())
    if prepared['reference_fai_sha256'] != sha256(str(reference) + '.fai'):
        raise ValueError('The reference index changed after preparation.')
    # Respect the existing engine lock. Do not race a web job or claim queue support here.
    import fcntl
    with (app / '.pipeline.lock').open('a') as f:
        fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        fcntl.flock(f, fcntl.LOCK_UN)
    protocol = yaml.safe_load((app / 'examples/library_protocol.yaml').read_text())
    protocol['pipeline'].update({'run_single': True, 'run_double': True, 'max_fragments': None,
        'sampling_mode': 'head', 'max_double_enzymes': 2, 'max_double_pairs': 1})
    entries = []
    for group, condition in [('gastric', 'Gastric cancer'), ('healthy', 'Healthy')]:
        cohort_id = 'human_' + group + '_validation_v1'
        inp, out = root / (group + '_input'), root / (group + '_results')
        inp.mkdir(exist_ok=False)
        selected = [s for s in prepared['samples'] if s['condition'] == condition]
        with (inp / 'samples.tsv').open('w') as f:
            f.write('sample_id\tfragment_file\n')
            for sample in selected:
                path = app / 'reference_cohorts' / sample['path']
                if sha256(path) != sample['sha256'] or sha256(str(path) + '.tbi') != sample['index_sha256']:
                    raise ValueError('Prepared sample or index changed.')
                f.write(f"{sample['entry_id']}\t{path}\n")
        shutil.copyfile(app / 'examples/enzyme_input.tsv', inp / 'enzyme_input.tsv')
        shutil.copyfile(root / (group + '_targets.tsv'), inp / 'targets.tsv')
        (inp / 'library_protocol.yaml').write_text(yaml.safe_dump(protocol, sort_keys=False))
        log = root / (group + '_validation.log')
        start = time.monotonic()
        print(f'Running real V5 on {group}; see {log.name}. No expected cancer score is assumed.', flush=True)
        with log.open('w') as handle:
            result = subprocess.run([sys.executable, str(app / 'app/run_pipeline.py'),
                '--input-dir', str(inp), '--results-dir', str(out), '--reference', str(reference)],
                stdout=handle, stderr=subprocess.STDOUT, timeout=7200,
                env={**os.environ, 'CFREISD_ALLOWED_FRAGMENT_ROOTS': str(app / 'reference_cohorts')})
        if result.returncode:
            raise ValueError(f'Real V5 failed for {group}. Inspect {log}. No cohort was enabled.')
        with (out / 'combined_ranking.tsv').open() as f:
            ranking = list(csv.DictReader(f, delimiter='\t'))
        if len(ranking) != 3 or {r['enzyme'] for r in ranking} != {'MspI', 'HhaI', 'MspI+HhaI'}:
            raise ValueError('Unexpected candidate inventory. No cohort was enabled.')
        for row in ranking:
            score = float(row['FINAL_SCORE'])
            if not math.isfinite(score) or not 0 <= score <= 100:
                raise ValueError('Non-finite or out-of-range V5 score.')
        if sum(int(float(row.get('fragment_number', 0))) for row in ranking) <= 0:
            raise ValueError('No valid digestion products were produced. The cohort was not enabled.')
        metadata = json.loads((out / 'run_metadata.json').read_text())
        if metadata.get('reference') != str(reference) or metadata.get('sample_count') != 2:
            raise ValueError('Unexpected scoring reference or sample count.')
        import zipfile
        with zipfile.ZipFile(out / 'results_bundle.zip') as archive:
            if archive.testzip() is not None:
                raise ValueError('The result archive failed its integrity check.')
        engine_hashes = {name: sha256(app / 'engine/modules' / name) for name in (
            'scoring_v5.py', 'enzyme_engine.py', 'double_enzyme_engine.py', 'cfdna_stream.py')}
        record = {'id': cohort_id, 'label': IDS[cohort_id] + ' · workflow trial',
            'species': 'Homo sapiens', 'tax_id': 9606, 'condition': IDS[cohort_id],
            'assembly': 'hg38', 'sample_count': len(selected),
            'fragment_count': sum(s['records'] for s in selected),
            'samples': selected, 'status': 'validated', 'validation_scope': 'workflow_only',
            'purpose': 'Workflow validation only; not representative of the condition.',
            'sampling': 'Coordinate-prefix subset, MAPQ >=30; not random or genome-wide.',
            'source': 'FinaleDB', 'source_entries': [s['entry_id'] for s in selected],
            'publication_doi': '10.1038/s41586-019-1272-6',
            'reference_fai_sha256': prepared['reference_fai_sha256'], 'engine_hashes': engine_hashes,
            'targets_path': str((root / (group + '_targets.tsv')).relative_to(app / 'reference_cohorts')),
            'targets_sha256': sha256(root / (group + '_targets.tsv'))}
        entries.append(record)
        write_json(root / (group + '_validation.json'), {'status': 'workflow_passed',
            'real_V5_execution': True, 'scientific_validation': False,
            'elapsed_seconds': round(time.monotonic() - start, 2), 'ranking': ranking})
        print(json.dumps({'condition': IDS[cohort_id], 'status': 'workflow_passed',
                          'elapsed_seconds': round(time.monotonic() - start, 2)}), flush=True)
    write_json(app / 'reference_cohorts/catalog.json', {'schema_version': 1, 'cohorts': entries})
    print(json.dumps({'status': 'registered', 'cohorts': [r['id'] for r in entries],
                      'scientific_validation': False, 'note': 'Requires the v2.3 gateway for website discovery.'}, indent=2))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('phase', choices=['prepare', 'validate'])
    p.add_argument('--app', type=Path, required=True)
    p.add_argument('--reference', type=Path, required=True)
    p.add_argument('--plan', type=Path, required=True)
    p.add_argument('--records', type=int, default=2000)
    p.add_argument('--prepared-dir', type=Path)
    args = p.parse_args()
    if not 100 <= args.records <= 10000:
        p.error('--records must be between 100 and 10000')
    if args.phase == 'validate' and args.prepared_dir is None:
        p.error('validate requires --prepared-dir')
    (prepare if args.phase == 'prepare' else validate)(args)


if __name__ == '__main__':
    main()
