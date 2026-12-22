# Rebuild the browser CpG reference

The browser uses one compressed index per nuclear reference chromosome. This records the cytosine position on the forward genomic strand of each reference CG dinucleotide and counts each dyad once. Lower-case repeat-masked sequence is included. Non-canonical scaffolds, mitochondrial sequence and alternate loci are outside the index.

Run in a new work directory with C++17, zlib development headers, Python 3, curl and these two source files. The script paths in this example are relative to the directory containing this README.

```bash
set -euo pipefail
g++ -O3 -std=c++17 cpg_pack.cpp -lz -o ./cpg_pack
mkdir -p sources output
for assembly in hg38 mm10; do
    ucsc="https://hgdownload.soe.ucsc.edu/goldenPath/$assembly"
    curl -fL --retry 3 "$ucsc/bigZips/$assembly.fa.gz" -o "sources/$assembly.fa.gz"
    curl -fL --retry 3 "$ucsc/database/cpgIslandExt.txt.gz" -o "sources/$assembly.islands.gz"
    if [[ "$assembly" == hg38 ]]; then
        annotation="Gencode_human/release_49/gencode.v49.annotation.gtf.gz"
    else
        annotation="Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz"
    fi
    curl -fL --retry 3 "https://ftp.ebi.ac.uk/pub/databases/gencode/$annotation" -o "sources/$assembly.gtf.gz"
    ./cpg_pack "$assembly" "sources/$assembly.fa.gz" "output/$assembly"
    python3 build_regions.py "$assembly" "sources/$assembly.fa.gz" "sources/$assembly.gtf.gz" \
      "sources/$assembly.islands.gz" "output/$assembly"
done
```

Within each decompressed shard, start with previous = 0 and parse unsigned LEB128 values until end of stream. Add each delta to previous and emit the new coordinate (including zero if the chromosome begins with CG). A new shard resets previous to zero. The scanner then traverses the complete uppercased chromosome with a separate exact substring search and compares every result against the decoded output. Gzip CRC, FASTA checksum and interval bounds are checked.

CpG islands use UCSC cpgIslandExt. The promoter of each protein-coding GENCODE gene feature spans 1,500 bases around its strand-specific TSS, clipped at chromosome bounds. At a 0-based TSS t, plus strand uses [t−1000,t+500), minus strand [t−499,t+1001). Each source feature contributes a row even when another feature overlaps it. For counting how many CpGs are inside a feature class, count each dyad once after testing interval membership. The data are reference annotations and contain no measured methylation or clinical labels.
