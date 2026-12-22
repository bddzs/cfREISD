# Third-party notices and data sources

## Included browser components

| Component | Notice to retain |
| --- | --- |
| Lucide JS 1.8.0, including Feather-derived work | [Lucide and Feather notices](lucide-1.8.0.LICENSE) |
| js-yaml | [js-yaml licence](site/public/assets/js-yaml.LICENSE) |
| fflate 0.7.4, including the ZIP helpers | [fflate licence](site/public/assets/vendor/fflate.LICENSE) |

## Dependencies

The small example uses pysam and PyYAML, pinned in [requirements.txt](requirements.txt). Additional workflows may require other tools, including BWA, SAMtools, tabix and Bismark. Obtain them from their maintainers under the applicable terms.

## Research resources

- [Library sources](ingest/sources.tsv) and [study metadata](ingest/samples.json) identify upstream FinaleDB and ENA resources. The mouse host libraries come from human tumour xenograft experiments. Identify the host assembly when reporting them.
- The [coverage example](site/docs/GSM8645134_source.md) describes a separate human pregnancy plasma sample, GEO GSM8645134 in GSE282512. The full coverage file is not included.
- The [reference preparation notes](site/public/validation/reference/tools/README.md) identify hg38, mm10, UCSC CpG island tracks and GENCODE annotations. Check source terms before downloading or redistributing any data.
- Small controls, derived summaries and targets accompany the demonstration. The two artificial mini-trial samples and synthetic reference are described in [the fixture manifest](site/operator/examples/mini_manifest.json).

The cited resources keep their own terms. Access to a download URL does not establish permission to redistribute data. Cite each resource actually used and follow any applicable access and consent conditions.
