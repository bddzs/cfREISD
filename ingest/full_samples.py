#!/usr/bin/env python3
"""Install the 21 full public cfDNA libraries on an Ubuntu staging host."""
import argparse
import collections
import contextlib
import csv
import fcntl
import gzip
import hashlib
import itertools
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
GIB = 1024 ** 3
CHROM = json.loads((HERE / "chrom_sizes.json").read_text())
SAMPLES = json.loads((HERE / "samples.json").read_text())
with (HERE / "sources.tsv").open() as f:
    SOURCES = list(csv.DictReader(f, delimiter="\t"))


def sha(path, algorithm="sha256"):
    h = hashlib.new(algorithm)
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


def write_json(path, value):
    tmp = path.with_suffix(".json.part")
    with tmp.open("w") as f:
        json.dump(value, f, indent=2, ensure_ascii=False)
        f.write("\n")
    tmp.replace(path)


def sources_for(sample):
    return [s for s in SOURCES if s["sample_id"] == sample["sample_id"]]


def check_catalog():
    if len({s["sample_id"] for s in SAMPLES}) != 21 or len(SOURCES) != 25:
        raise ValueError("unexpected sample / source counts")
    if collections.Counter(s["assembly"] for s in SAMPLES) != {"hg38": 18, "mm10": 3}:
        raise ValueError("unexpected assembly counts")
    for sample in SAMPLES:
        rows = sources_for(sample)
        kinds = sorted(r["file_type"] for r in rows)
        if kinds not in (["FASTQ_R1", "FASTQ_R2"], ["fragment_BGZF"]):
            raise ValueError("incomplete source files for " + sample["sample_id"])
        for r in rows:
            if r["assembly"] != sample["assembly"] or not r["url"].startswith("https://"):
                raise ValueError("source assembly/URL mismatch")
            if not re.fullmatch(r"[0-9a-f]{32}(-[0-9]+)?",r["source_digest"]):
                raise ValueError("invalid source checksum")


def file_name(r):
    return r["sample_id"] + {"fragment_BGZF":".frag.tsv.bgz","FASTQ_R1":"_1.fastq.gz","FASTQ_R2":"_2.fastq.gz"}[r["file_type"]]


def require_tools(names):
    missing = [n for n in names if shutil.which(n) is None]
    if missing:
        raise RuntimeError("Missing commands: " + ", ".join(missing))


def check_source(path, row):
    if path.stat().st_size != int(row["bytes"]):
        raise ValueError(f"{path}: incomplete file")
    expected = row["source_digest"].lower()
    full = hashlib.sha256()
    inner = hashlib.md5()
    # The 17 pinned S3 objects have 16 MiB multipart ETags. Check the part
    # count AND digest, never compare a multipart ETag to whole-file MD5.
    with path.open("rb") as stream:
        parts = 0
        for chunk in iter(lambda: stream.read(16 << 20), b""):
            full.update(chunk)
            if "-" in expected:
                inner.update(hashlib.md5(chunk).digest())
            else:
                inner.update(chunk)
            parts += 1
    digest = inner.hexdigest() + (f"-{parts}" if "-" in expected else "")
    if digest != expected:
        raise ValueError(f"{path}: source digest mismatch; leave current release intact, discard the invalid raw file and retry")
    return full.hexdigest()


def fetch_ena(part, row):
    # All ENA URLs in the pinned inventory refer to the same public read archive.
    https = row["url"]
    ftp = "ftp://" + https.removeprefix("https://")
    attempts = (https, https, ftp, https, ftp, https)
    retryable = {5, 6, 7, 9, 12, 13, 14, 15, 16, 18, 19, 22, 28, 30, 33, 35, 36, 52, 55, 56, 92}
    size = int(row["bytes"])
    for attempt, url in enumerate(attempts, 1):
        offset = part.stat().st_size if part.exists() else 0
        if offset >= size:
            return  # The caller validates the size and pinned digest before any rename.
        protocol = url.split(":", 1)[0]
        print(f"ENA {attempt}/{len(attempts)} {protocol.upper()} {file_name(row)} starting at {offset} bytes", flush=True)
        command = ["curl", "--fail", "--location", "--proto", "="+protocol, "--proto-redir", "="+protocol,
                   "--connect-timeout", "25", "--speed-time", "180", "--speed-limit", "64",
                   "--continue-at", "-", "--output", str(part)]
        if protocol == "https" and attempt > 1:
            command += ["--http1.1"]
        if protocol == "ftp":
            command += ["--ftp-pasv", "--ftp-response-timeout", "60"]
        command += ["--", url]
        result = subprocess.run(command)
        if part.exists() and part.stat().st_size >= size:
            return
        if result.returncode == 0 and attempt == len(attempts):
            raise ValueError(f"{part}: ENA transfer ended before the expected size")
        if result.returncode and (result.returncode not in retryable or attempt == len(attempts)):
            result.check_returncode()
        delay = min(2 ** (attempt + 1), 60)
        print(f"ENA incomplete transfer (curl {result.returncode}); keeping partial file and retrying in {delay}s", flush=True)
        time.sleep(delay)


def fetch_source(raw, row):
    path = raw / file_name(row)
    part = path.with_suffix(path.suffix+".part")
    if path.exists():
        digest = check_source(path, row)
        print(f"Already verified locally: {path.name}", flush=True)
        return digest
    size = int(row["bytes"])
    if row["url"].startswith("https://ftp.sra.ebi.ac.uk/vol1/fastq/") and row["source_digest_type"] == "MD5":
        fetch_ena(part, row)
    elif not part.exists() or part.stat().st_size < size:
        command = ["curl","--fail","--location","--retry","5","--retry-delay","4","--connect-timeout","25",
                   "--speed-limit","64","--speed-time","180","--continue-at","-","--output",str(part)]
        if row["source_digest_type"] == "S3_ETag":
            command += ["--header", 'If-Match: "' + row["source_digest"] + '"']
        subprocess.run(command + ["--",row["url"]],check=True)
    result = check_source(part, row)
    part.replace(path)
    return result


def validate_fasta(path, species):
    if not path.is_file() or not Path(str(path)+".fai").is_file():
        raise ValueError(f"{species}: supply the same plain FASTA and .fai used by V5: {path}")
    with Path(str(path)+".fai").open() as f:
        observed = {a[0]:int(a[1]) for a in (line.rstrip().split("\t") for line in f)}
    for chrom,length in CHROM[species].items():
        if observed.get(chrom) != length:
            raise ValueError(f"{path}: wrong/missing {species} {chrom} size")
    with path.open("rb") as f:
        if f.read(1) != b">":
            raise ValueError(f"{path}: uncompressed FASTA required")
    return sha(path)


@contextlib.contextmanager
def pipeline(commands, **last_options):
    """Check every process; an upstream failure can never publish a partial BED."""
    procs = []
    prev = None
    try:
        for i, command in enumerate(commands):
            proc = subprocess.Popen(command,stdin=prev,**(last_options if i==len(commands)-1 else {"stdout":subprocess.PIPE}))
            procs.append(proc)
            if prev is not None:
                prev.close()
            prev = proc.stdout
        yield procs[-1]
        for proc in reversed(procs):
            rc = proc.wait()
            if rc:
                raise subprocess.CalledProcessError(rc,proc.args)
    finally:
        if prev is not None:
            prev.close()
        for proc in procs:
            if proc.poll() is None:
                proc.kill()
        for proc in procs:
            proc.wait()


def write_joint(fastas, destination):
    with destination.open("wb") as out:
        for assembly, path in fastas.items():
            with path.open("rb") as f:
                ended = True
                for line in f:
                    if line.startswith(b">"):
                        line = b">"+assembly.encode()+b"|"+line[1:].split()[0]+b"\n"
                    out.write(line)
                    ended = line.endswith(b"\n")
                if not ended:
                    out.write(b"\n")


@contextlib.contextmanager
def work_area(parent, name):
    # Only one installer holds the root lock. Reclaim the exact disposable area
    # of an interrupted step, preserving verified raw files, indices and BEDs.
    path=parent/(".working-"+name)
    if path.exists():
        shutil.rmtree(path)
    path.mkdir()
    try:
        yield path
    finally:
        shutil.rmtree(path,ignore_errors=True)


def bwa_index(cache, fastas, hashes):
    # Name indices by full reference bytes; mixed contigs are disambiguated
    # BEFORE alignment. All reference contigs participate in competition.
    name = "-".join(a+"-"+hashes[a] for a in fastas)
    folder = cache/name
    prefix = folder/"index"
    extensions = [".amb",".ann",".bwt",".pac",".sa"]
    if folder.is_dir() and all(Path(str(prefix)+ext).stat().st_size > 0 for ext in extensions):
        return prefix
    with work_area(cache,"index-"+name) as work:
        pending = Path(work)/"ready"
        pending.mkdir()
        source = next(iter(fastas.values()))
        if len(fastas) > 1:
            source = Path(work)/"joint.fa"
            write_joint(fastas,source)
        subprocess.run(["bwa","index","-a","bwtsw","-p",str(pending/"index"),str(source)],check=True)
        if not all((pending/("index"+ext)).stat().st_size for ext in extensions):
            raise RuntimeError("incomplete BWA index")
        pending.rename(folder)
    return prefix


def finale_rows(source, sizes):
    previous = None
    finished = set()
    previous_start = -1
    with gzip.open(source,"rt",encoding="ascii") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            chrom,left,right,mapq,strand = line.rstrip().split("\t")
            if chrom not in sizes or int(mapq)<30:
                continue
            start,end=int(left),int(right)
            if not (0 <= start < end <= sizes[chrom]) or strand not in ("+","-"):
                raise ValueError(f"invalid source interval in {source}")
            if chrom != previous:
                if chrom in finished:
                    raise ValueError("source contigs unordered")
                finished.add(chrom)
                previous,previous_start=chrom,-1
            if start < previous_start:
                raise ValueError("source starts unordered")
            previous_start=start
            yield chrom,start,end


CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
def read_alignment(line):
    row=line.rstrip().split("\t")
    flags=int(row[1])
    if flags & (4|8|256|512|1024|2048) or not flags & 1 or int(row[4])<30:
        return None
    if any(tag.startswith("SA:Z:") for tag in row[11:]):
        return None
    cigar=CIGAR.findall(row[5])
    if not cigar:
        return None
    reverse=bool(flags&16)
    if cigar[-1 if reverse else 0][1] in ("S","H"):
        return None
    start=int(row[3])-1
    end=start+sum(int(n) for n,op in cigar if op in "MDN=X")
    return row[2],start,end,reverse,flags&192


def pair_interval(lines, assembly, sizes):
    reads=[read_alignment(line) for line in lines]
    if len(reads)!=2 or None in reads:
        return None
    if {read[4] for read in reads}!={64,128}:
        return None
    forward,reverse=sorted(reads,key=lambda read:read[3])
    chrom=forward[0]
    if chrom!=reverse[0] or forward[3] or not reverse[3]:
        return None
    if assembly=="mm10":
        if not chrom.startswith("mm10|"):
            return None
        chrom=chrom[5:]
    if chrom not in sizes or forward[1]>reverse[1] or forward[2]>reverse[2]:
        return None
    if not 0<=forward[1]<reverse[2]<=sizes[chrom]:
        raise ValueError("aligned coordinates outside matching reference")
    return chrom,forward[1],reverse[2]


def align_rows(prefix, pair, sample, work, threads):
    sid,assembly=sample["sample_id"],sample["assembly"]
    sorted_bam=work/"coordinates.bam"
    # Fixmate needs name grouping; markdup needs coordinate sort + mate-score tags.
    commands=[
        ["bwa","mem","-K","10000000","-t",str(threads),str(prefix),str(pair[0]),str(pair[1])],
        ["samtools","collate","-u","-O","-",str(work/"readnames")],
        ["samtools","fixmate","-m","-u","-","-"],
        ["samtools","sort","-m","256M","-T",str(work/"sort"),"-o",str(sorted_bam),"-"]]
    with pipeline(commands):
        pass
    commands=[["samtools","markdup","-r","-u",str(sorted_bam),"-"],
              ["samtools","collate","-u","-O","-",str(work/"markednames")],
              ["samtools","view","-F","2304","-"]]
    stats=collections.Counter()
    with pipeline(commands,stdout=subprocess.PIPE,text=True,encoding="ascii") as proc:
        for _,reads in itertools.groupby(proc.stdout,key=lambda line:line.split("\t",1)[0]):
            stats["qnames"]+=1
            row=pair_interval(reads,assembly,CHROM[assembly])
            if row:
                stats["retained"]+=1
                yield row
    print(f"{sid}: post-markdup read groups {stats['qnames']:,}; retained {stats['retained']:,}",flush=True)


def build_bed(path, rows, sort_needed, work):
    count=0
    # Use files/pipes with explicit exit checks. GNU sort writes temporary
    # runs within the staging filesystem when the input exceeds its memory cap.
    if sort_needed:
        raw=work/"intervals.tsv"
        stream=raw.open("w",encoding="ascii")
    else:
        target=path.open("wb")
        zipper=subprocess.Popen(["bgzip","-c"],stdin=subprocess.PIPE,stdout=target,text=True,encoding="ascii")
        stream=zipper.stdin
    try:
        with stream:
            for chrom,start,end in rows:
                stream.write(f"{chrom}\t{start}\t{end}\n")
                count+=1
    finally:
        if not sort_needed:
            result=zipper.wait()
            target.close()
            if result:
                raise RuntimeError("bgzip failed")
    if not count:
        raise ValueError("no qualifying full-library fragments")
    if sort_needed:
        with path.open("wb") as dest, pipeline([
            ["sort","-S","256M","-T",str(work),"-k1,1","-k2,2n","-k3,3n",str(raw)],["bgzip","-c"]],stdout=dest):
            pass
    subprocess.run(["tabix","-p","bed",str(path)],check=True)
    # Read every record through the new index; this also detects missing contigs.
    chromosomes=subprocess.check_output(["tabix","-l",str(path)],text=True).splitlines()
    if not chromosomes:
        raise ValueError("empty Tabix index")
    with pipeline([["tabix",str(path),*chromosomes],["wc","-l"]],stdout=subprocess.PIPE) as verifier:
        indexed=int(verifier.stdout.read().strip())
    if indexed!=count:
        raise ValueError("Tabix record count disagrees with emitted fragment count")
    return count

def verify_sample(release, sample, item):
    if (item["sample_id"], item["assembly"])!=(sample["sample_id"],sample["assembly"]):
        raise ValueError("sample manifest identity mismatch")
    relative = f"samples/{sample['assembly']}/{sample['sample_id']}.bed.gz"
    if item["bed"]!=relative or item.get("fragment_count",0)<1 or item.get("full_library") is not True:
        raise ValueError("invalid full-library receipt")
    bed=release/relative
    if sha(bed)!=item["bed_sha256"] or sha(Path(str(bed)+".tbi"))!=item["index_sha256"]:
        raise ValueError(f"integrity check failed for {bed}")
    return item


def release_identity(fasta_hashes):
    h=hashlib.sha256()
    for filename in ("sources.tsv","samples.json","chrom_sizes.json","full_samples.py"):
        h.update((HERE/filename).read_bytes())
    h.update(json.dumps(fasta_hashes,sort_keys=True).encode())
    return h.hexdigest()[:24]


def prepare_sample(stage, cache, raw, sample, fastas, hashes, raw_hashes, threads):
    sid,assembly=sample["sample_id"],sample["assembly"]
    relative=f"samples/{assembly}/{sid}.bed.gz"
    bed=stage/relative
    receipt=bed.with_name(sid+".json")
    if receipt.exists():
        return verify_sample(stage,sample,json.loads(receipt.read_text()))
    rows=sources_for(sample)
    with work_area(cache,sid) as work:
        pending=work/"input.bed.gz"
        fastq=len(rows)==2
        if not fastq:
            fragments=finale_rows(raw/file_name(rows[0]),CHROM[assembly])
        else:
            pair=[raw/file_name(r) for r in sorted(rows,key=lambda v:v["file_type"])]
            references={"hg38":fastas["hg38"]}
            if assembly=="mm10":
                references["mm10"]=fastas["mm10"]
            index=bwa_index(cache,references,hashes)
            fragments=align_rows(index,pair,sample,work,threads)
        retained=build_bed(pending,fragments,fastq,work)
        item=dict(sample,full_library=True,fragment_count=retained,bed=relative,
                  bed_sha256=sha(pending),index_sha256=sha(Path(str(pending)+".tbi")),
                  genome_sha256=hashes[assembly],
                  source_sha256={file_name(r):raw_hashes[file_name(r)] for r in rows})
        bed.parent.mkdir(parents=True,exist_ok=True)
        pending.replace(bed)
        Path(str(pending)+".tbi").replace(Path(str(bed)+".tbi"))
        write_json(receipt,item)
        return item


def activate(root,release):
    current=root/"current"
    if current.is_symlink() and current.resolve()==release.resolve():
        return
    link=root/".current-next"
    link.unlink(missing_ok=True)
    link.symlink_to(release.relative_to(root),target_is_directory=True)
    link.replace(current)


def install(root, fastas, threads, fetch_only):
    check_catalog()
    require_tools(["curl"] if fetch_only else ["curl","bwa","samtools","bgzip","tabix","sort","wc"])
    hashes={} if fetch_only else {a:validate_fasta(p,a) for a,p in fastas.items()}
    raw=root/"raw"
    raw.mkdir(exist_ok=True)
    needed=sum(max(0,int(r["bytes"])-max((p.stat().st_size for p in
               (raw/file_name(r), raw/(file_name(r)+".part")) if p.exists()),default=0)) for r in SOURCES)
    free=shutil.disk_usage(root).free
    print(f"Available {free/GIB:.1f} GiB; downloads outstanding {needed/GIB:.1f} GiB.",flush=True)
    if free<needed:
        raise OSError("Insufficient free space even for the remaining compressed downloads.")
    raw_hashes={}
    for i,r in enumerate(SOURCES,1):
        name=file_name(r)
        print(f"Source {i}/25 {name} ({r['bytes']} bytes)",flush=True)
        raw_hashes[name]=fetch_source(raw,r)
    write_json(raw/"checksums.json",raw_hashes)
    if fetch_only:
        print("25 complete checked sources; full panel not activated by this command.")
        return
    release_id=release_identity(hashes)
    releases=root/"releases"
    releases.mkdir(exist_ok=True)
    release=releases/release_id
    if release.exists():
        manifest=json.loads((release/"manifest.json").read_text())
        if len(manifest["samples"]) != len(SAMPLES):
            raise ValueError("incomplete release")
        for item,sample in zip(manifest["samples"],SAMPLES):
            verify_sample(release,sample,item)
        activate(root,release)
        print("Full panel verified:",root/"current/manifest.json")
        return
    stage=releases/(".staging-"+release_id)
    cache=root/"work"
    for directory in (stage,cache):
        directory.mkdir(exist_ok=True)
    items=[]
    for i,sample in enumerate(SAMPLES,1):
        print(f"Preparing {i}/21 {sample['sample_id']} {sample['assembly']}", flush=True)
        item=prepare_sample(stage,cache,raw,sample,fastas,hashes,raw_hashes,threads)
        items.append(item)
        print(f"{sample['sample_id']}: {item['fragment_count']:,} fragments", flush=True)
    write_json(stage/"manifest.json",{"schema_version":1,"data_scope":"full","full_library":True,"references":hashes,"samples":items})
    stage.rename(release)
    activate(root,release)
    print("PASS: 21 complete libraries activated:",root/"current/manifest.json")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=Path("/var/lib/cfreisd/full-panel"))
    parser.add_argument("--hg38-fasta",type=Path,default=Path("/var/lib/cfreisd/fasta/hg38.fa"))
    parser.add_argument("--mm10-fasta",type=Path,default=Path("/var/lib/cfreisd/fasta/mm10.fa"))
    parser.add_argument("--threads",type=int,default=2)
    group=parser.add_mutually_exclusive_group()
    group.add_argument("--fetch-only",action="store_true",help="only fetch and verify the original 25 files")
    group.add_argument("--preflight",action="store_true",help="report disk, tools and reference index visibility without downloading")
    args=parser.parse_args()
    if args.threads<1:
        parser.error("threads must be positive")
    os.environ["LC_ALL"]="C"
    root=args.root.resolve()
    root.mkdir(parents=True,exist_ok=True)
    fastas={"hg38":args.hg38_fasta.resolve(),"mm10":args.mm10_fasta.resolve()}
    if args.preflight:
        check_catalog()
        print("Inputs:",len(SAMPLES),"libraries /",len(SOURCES),"files;",sum(int(r["bytes"]) for r in SOURCES)/GIB,"GiB compressed")
        print("Available:",round(shutil.disk_usage(root).free/GIB,1),"GiB on",root)
        print("Additional space is needed for genome indices, BED outputs and temporary alignments.")
        missing=[]
        for name in ("curl","bwa","samtools","bgzip","tabix","sort","wc"):
            print(name,shutil.which(name) or "MISSING")
            if not shutil.which(name):
                missing.append(name)
        for a,p in fastas.items():
            present=p.is_file() and Path(str(p)+".fai").is_file()
            print(a,p,"present" if present else "MISSING FASTA / .fai")
            if not present:
                missing.append(a)
        return int(bool(missing))
    with (root/".install.lock").open("a") as lock:
        try:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError as e:
            raise RuntimeError("another full-panel preparation is active") from e
        install(root,fastas,args.threads,args.fetch_only)
    return 0


if __name__=="__main__":
    try:
        sys.exit(main())
    except (OSError,ValueError,RuntimeError,subprocess.CalledProcessError) as error:
        sys.exit(f"Full panel not newly activated: {error}")
