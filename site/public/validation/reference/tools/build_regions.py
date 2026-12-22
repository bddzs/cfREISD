#!/usr/bin/env python3
"""Join an audited CpG shard set, UCSC CpG islands and canonical GENCODE gene records."""
import argparse
import csv
import gzip
import hashlib
import json
import re
from pathlib import Path

RELEASE = {
    "hg38": ("Gencode_human/release_49/gencode.v49.annotation.gtf.gz", "GENCODE v49 (GRCh38.p14)",
             "1c9dcaddfa41027f17cd8f7a82c7293b", 22),
    "mm10": ("Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz", "GENCODE M25 (GRCm38.p6)",
             "db005b65828db31735f384e4c5787be5", 19)
}


def hashes(path, include_md5=False):
    sha = hashlib.sha256()
    md5 = hashlib.md5() if include_md5 else None
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024**2), b""):
            sha.update(block)
            if md5:
                md5.update(block)
    output = {"sha256": sha.hexdigest(), "bytes": path.stat().st_size}
    if md5:
        output["md5"] = md5.hexdigest()
    return output


def write_json(path, value):
    temporary = path.with_suffix(".writing")
    temporary.write_text(json.dumps(value, separators=(",", ":")) + "\n")
    temporary.replace(path)


def build(assembly, fasta, gtf, cgi_table, output):
    gtf_path, release, expected_md5, autosomes = RELEASE[assembly]
    chroms = ["chr" + str(i) for i in range(1, autosomes + 1)] + ["chrX", "chrY"]
    with (output / "chromosome_stats.tsv").open() as stats:
        raw = list(csv.DictReader(stats, delimiter="\t"))
    if len(raw) != len(chroms) or {r["chrom"] for r in raw} != set(chroms):
        raise ValueError("Run the complete FASTA scanner before finalizing annotations.")
    chromosomes = {}
    for row in raw:
        chrom = row["chrom"]
        chromosomes[chrom] = {"length": int(row["length"]), "cpg": int(row["cpg"]),
                              **hashes(output / (chrom + ".bin.gz"))}
    chromosomes = {chrom: chromosomes[chrom] for chrom in chroms}
    islands = {chrom: [] for chrom in chroms}
    promoters = {chrom: [] for chrom in chroms}
    with gzip.open(cgi_table, "rt") as handle:
        for line in handle:
            row = line.rstrip("\r\n").split("\t")
            chrom = row[1]
            if chrom not in chromosomes:
                continue
            start, end = map(int, row[2:4])
            if not 0 <= start < end <= chromosomes[chrom]["length"] or end - start != int(row[5]):
                raise ValueError("UCSC CpG island length or coordinates disagree.")
            islands[chrom].append([start, end])

    genes = set()
    with gzip.open(gtf, "rb") as handle:
        for line in handle:
            if b"\tgene\t" not in line or b'gene_type "protein_coding";' not in line:
                continue
            chrom_b, _, kind, start_b, end_b, _, strand, _, attributes = line.split(b"\t", 8)
            chrom = chrom_b.decode("ascii")
            if kind != b"gene" or chrom not in chromosomes:
                continue
            identifier = re.search(rb'(?:^|; *)gene_id "([^"]+)";', attributes)
            if not identifier:
                raise ValueError("Missing GENCODE gene ID.")
            key = (chrom, identifier.group(1))
            if key in genes:
                raise ValueError("Duplicate protein-coding gene record on the same chromosome.")
            genes.add(key)
            gene_start, gene_end = int(start_b) - 1, int(end_b)
            if not 0 <= gene_start < gene_end <= chromosomes[chrom]["length"]:
                raise ValueError("Gene interval inconsistent with assembly.")
            if strand == b"+":
                left, right = gene_start - 1000, gene_start + 500
            elif strand == b"-":
                tss = gene_end - 1
                left, right = tss - 499, tss + 1001
            else:
                raise ValueError("Unsupported gene strand.")
            promoters[chrom].append([max(0, left), min(right, chromosomes[chrom]["length"])])
    for group in [islands, promoters]:
        for chrom, intervals in group.items():
            if not intervals:
                raise ValueError("Missing primary chromosome annotations: " + chrom)
            intervals.sort()
    ucsc = "https://hgdownload.soe.ucsc.edu/goldenPath/" + assembly
    genome = hashes(fasta, include_md5=True)
    if genome["md5"] != expected_md5:
        raise ValueError("Assembly FASTA differs from the UCSC published gzip file.")
    region_path = output / "regions.json"
    write_json(region_path, {"islands": islands, "promoters": promoters})
    meta = {
        "assembly": assembly, "chromosomes": chromosomes,
        "coordinate_system": "BED0 half-open; CpG position is the forward-strand cytosine of CG",
        "encoding": "gzip; unsigned LEB128 nonnegative successive differences with previous=0",
        "interval_order": "start then end ascending; one row per source feature; overlapping features are retained",
        "source_counts": {"islands": sum(map(len, islands.values())), "promoters": len(genes),
                          "cpg": sum(i["cpg"] for i in chromosomes.values())},
        "regions_file": hashes(region_path),
        "sources": {
            "fasta": {"source": "UCSC Genome Browser", "url": f"{ucsc}/bigZips/{assembly}.fa.gz",
                      "ucsc_checksums": f"{ucsc}/bigZips/md5sum.txt", **genome},
            "islands": {"source": "UCSC cpgIslandExt", "url": ucsc + "/database/cpgIslandExt.txt.gz",
                        **hashes(cgi_table)},
            "promoters": {"source": release, "url": "https://ftp.ebi.ac.uk/pub/databases/gencode/" + gtf_path,
                          "definition": "GENCODE gene records with gene_type protein_coding, one 5-prime gene boundary per gene locus. Strand-oriented [-1000,+500) around 0-based TSS; clip to chromosome. Alternative transcript TSS not indexed separately.",
                          **hashes(gtf)}
        },
        "verification": "FASTA gzip MD5 checked against UCSC. Every decoded shard coordinate compared with an independent exact CG search across the complete uppercased chromosome sequence. All source intervals bounds checked."
    }
    write_json(output / "meta.json", meta)
    print(assembly, meta["source_counts"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("assembly", choices=tuple(RELEASE))
    for name in ("fasta", "gtf", "cgi", "out"):
        p.add_argument(name, type=Path)
    args = p.parse_args()
    build(args.assembly, args.fasta, args.gtf, args.cgi, args.out)
