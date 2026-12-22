# GSM8645134, a measured human plasma cfRRBS sample

One pregnancy plasma cfDNA library (DNA076356, GSE282512) mapped to human hg38. The authors report a cfRRBS protocol adapted from Van Paemel et al., nf-core/methylseq with Bismark and RRBS trimming, and six-column output. Source and assembly come from the individual sample record. The study population and enzyme-specific preparation should be retained in comparative analyses. The processed coverage file can be used directly for native per-cytosine counts; it contains no fragment intervals or molecule-level cut sites.

- Sample and protocol: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8645134
- Study: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE282512
- Cited cfRRBS protocol: https://doi.org/10.1080/15592294.2020.1790950
- Original file: https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8645nnn/GSM8645134/suppl/GSM8645134_DNA076356.cov.gz
- Local distribution name: plasma.cov.gz. Original name: GSM8645134_DNA076356.cov.gz.
- Bytes: 31,530,704. SHA-256: f460b173c5114db90b36304779b38bb50b859ca8d5f23e59acd7686c9aa46ffe.
- Quality checks: the entire gzip stream was read, all 5,230,168 records have six fields, native start and end agree, coordinates are positive, and no position repeats within a chromosome. There are 112 contigs. The human primary chr1–22/X/Y contain 5,217,014 coverage rows with at least one observation, 2,940,021 with at least five, and 1,986,002 with at least ten before CpG dyad aggregation.

**Counting rule.** Default Bismark coverage reports coordinates of a single cytosine in 1-based convention. The last two columns contain methylated and unmethylated read counts. Zero methylation is still a covered position when their sum is positive. Use the matching reference to place reverse-strand calls on the corresponding forward CpG. For depth per dyad, add counts across the two positions in the same sample before thresholding and count that dyad once. A Bismark zero-based coverage file or a dyad-merged file requires its own declared coordinate mode. If direct Bismark methylation extraction is needed for a compatible paired-end MspI RRBS library, the companion script uses the FASTQ mates and a prepared reference. The original processing metadata for this example are available above.

Bismark documentation: https://felixkrueger.github.io/Bismark/usage/methylation-extraction/
