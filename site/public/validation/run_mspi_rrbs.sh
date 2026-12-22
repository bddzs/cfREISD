#!/usr/bin/env bash
# One paired-end library from a conventional MspI RRBS experiment with end repair.
# Use the protocol-specific pipeline for kits with special adapters, UMIs or PBAT.
set -euo pipefail
umask 077

usage() {
    cat <<'HELP'
Usage:
  bash run_mspi_rrbs.sh GENOME_DIR R1.fastq.gz R2.fastq.gz NEW_OUTDIR directional|non_directional [MAX_INSERT_BP]

GENOME_DIR must contain the FASTA and Bowtie2 indexes created by
  bismark_genome_preparation --bowtie2 GENOME_DIR
Record the assembly of this FASTA (e.g. human hg38, mouse mm10) for the analysis.
Supply the library direction recorded by the laboratory. MAX_INSERT_BP is the
aligner's maximum insert size (default 500); this does not size-select a library.
Requires Bash, Trim Galore, Bismark (classic CLI), Bowtie2, samtools, Python 3,
and the dependencies of those tools. Supply new output directory for each run.
The output directory contains the trimmed reads, alignment, reports, native
1-based per-cytosine CpG counts (*.bismark.cov.gz) and basic coverage-file QC.
HELP
}
fail() { printf '%s\n' "$*" >&2; exit 1; }
if [[ ${1:-} == -h || ${1:-} == --help ]]; then usage; exit 0; fi
if (( $# < 5 || $# > 6 )); then usage >&2; exit 2; fi
genome=$(realpath -e -- "$1")
r1=$(realpath -e -- "$2")
r2=$(realpath -e -- "$3")
out=$(realpath -m -- "$4")
direction=$5
max_insert=${6:-500}
[[ -d $genome/Bisulfite_Genome ]] || fail 'Expected prepared Bismark genome indexes in GENOME_DIR/Bisulfite_Genome.'
[[ -f $r1 && -s $r1 && -r $r1 && -f $r2 && -s $r2 && -r $r2 && ! $r1 -ef $r2 ]] || fail 'Supply two distinct, readable, non-empty FASTQ mates.'
[[ $max_insert =~ ^[1-9][0-9]*$ ]] || fail 'MAX_INSERT_BP must be a positive whole number.'
trim_mode=()
align_mode=()
case "$direction" in
    directional) ;;
    non_directional) trim_mode+=(--non_directional); align_mode+=(--non_directional) ;;
    *) fail 'Specify directional or non_directional from the experimental protocol.' ;;
esac
for tool in trim_galore bismark bismark_methylation_extractor bowtie2 samtools gzip python3; do
    command -v "$tool" >/dev/null || fail "Missing command: $tool"
done
# An exclusive mkdir prevents mixing old intermediates when retrying a failed run.
mkdir -- "$out" || fail 'Choose a new OUTDIR under an existing writable parent.'
mkdir -- "$out/trim" "$out/align" "$out/extract"
printf 'genome_directory\t%s\nlibrary_direction\t%s\nmax_insert_bp\t%s\n' "$genome" "$direction" "$max_insert" > "$out/settings.tsv"
(
    trim_galore --version
    bismark --version
    bowtie2 --version
    samtools --version
) > "$out/software.txt" 2>&1

cd -- "$out"
trim_galore --rrbs --paired --gzip "${trim_mode[@]}" --output_dir "$out/trim" "$r1" "$r2" > "$out/trim.log" 2>&1
shopt -s nullglob
mate1=("$out"/trim/*_val_1.fq.gz)
mate2=("$out"/trim/*_val_2.fq.gz)
(( ${#mate1[@]} == 1 && ${#mate2[@]} == 1 )) || fail 'Expected exactly one validated FASTQ pair. Inspect trim.log.'

bismark --bowtie2 "${align_mode[@]}" --maxins "$max_insert" --output_dir "$out/align" "$genome" \
    -1 "${mate1[0]}" -2 "${mate2[0]}" > "$out/alignment.log" 2>&1
alignments=("$out"/align/*.bam)
(( ${#alignments[@]} == 1 )) || fail 'Expected one paired Bismark BAM. Inspect alignment.log.'
samtools quickcheck "${alignments[0]}"

# Use the mapper's paired-order BAM directly. Classical RRBS frequently produces
# distinct molecules with identical endpoints. Do not coordinate-deduplicate.
bismark_methylation_extractor --paired-end --no_overlap --gzip --bedGraph --counts \
    --output "$out/extract" "${alignments[0]}" > "$out/extraction.log" 2>&1
coverage=("$out"/extract/*.bismark.cov.gz)
(( ${#coverage[@]} == 1 )) || fail 'Expected one CpG coverage file. Inspect extraction.log.'
python3 - "${coverage[0]}" > "$out/coverage_qc.tsv" <<'PY'
import gzip
import sys
from math import isfinite

rows = 0
with gzip.open(sys.argv[1], "rt") as handle:
    for number, line in enumerate(handle, start=1):
        values = line.rstrip("\n").split("\t")
        if len(values) != 6:
            raise SystemExit(f"Expected six columns on line {number}")
        chrom, start, end, percent, methylated, unmethylated = values
        pos, last, m, u = map(int, (start, end, methylated, unmethylated))
        pct = float(percent)
        if (not chrom or pos != last or pos < 1 or min(m, u) < 0 or m + u < 1
                or not isfinite(pct) or not 0 <= pct <= 100):
            raise SystemExit(f"Invalid CpG coverage record on line {number}")
        rows += 1
if not rows:
    raise SystemExit("No CpG calls. Check alignment, genome and library settings.")
print("coverage_rows\t" + str(rows))
PY
printf 'Standard CpG coverage: %s\nQC: %s/coverage_qc.tsv\n' "${coverage[0]}" "$out"
