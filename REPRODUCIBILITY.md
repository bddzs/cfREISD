# Reproducing the cfREISD 33.6 example

The demonstration uses two artificial samples, each with 500 parent fragments. The synthetic reference contains 24 contigs. The target table contains 120 CpG rows and nine region intervals that merge into three regions. No sequencing data from a study participant are needed for this example.

## Run the test

Use a clean Linux environment with Python 3.12. Start in the repository root. The first check uses the Python standard library and reads the source manifest, demo bundles and expected tables. Installing the two pinned dependencies requires access to a package index or a local wheel cache. The trial itself uses local inputs only.

```sh
python3 -B verify_release.py
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -B verify_release.py --trial
```

The trial uses a temporary results directory. To keep results for inspection, use the commands in [README.md](README.md). The separate service test in the README uses a disposable local service and additional synthetic fixtures.

## Expected results

| Candidate | Products | Target CpG hits | Merged regions touched | Final score |
| --- | ---: | ---: | ---: | ---: |
| MspI + HhaI | 5,090 | 106/120 | 3/3 | 76.56 |
| MspI | 2,094 | 102/120 | 3/3 | 70.52 |
| HhaI | 1,996 | 100/120 | 3/3 | 69.94 |

A parent fragment can yield multiple products. Each candidate receives at most one hit per CpG row. Touching a region does not imply full base coverage. The [ranking](example-ranking.tsv) keeps unrounded values and original efficiency terms. The [count table](site/public/examples/coverage-v33.tsv) records exact target and region counts. The verification script compares all three rows and all score columns, using a relative tolerance of 1e-8 and an absolute tolerance of 1e-9 for floating-point fields. Product and hit counts must match exactly.

This test checks software reproducibility on constructed inputs. It cannot establish performance on independent biological samples.

## Provenance and scope

- This distribution contains the web interface 33.6, service 33 and the V5 engine. The 19 engine module files retain their archived bytes. The main wrapper keeps the generic fallback fragment directory `/data/projects`. Set `CFREISD_ALLOWED_FRAGMENT_ROOTS` to trusted input roots for custom runs and specify the FASTA through `--reference` or `CFREISD_REFERENCE_FASTA`. The synthetic trial supplies both settings automatically. The optional legacy cohort utility takes explicit `--app`, `--reference` and `--plan` paths. Its separate historical cohort is outside this release.
- The former layout-only illustration has been omitted to avoid confusing mock scores with computed results. The trial instructions and public sample files point to the reproducible example. The input download has been repacked with current instructions.
- [The older web example record](site/public/examples/screen-v30.json) describes the earlier run that produced the bundled web ZIP. Its historical source hashes and output schema belong to that run. The older result ZIP lacks the newer hit-count fields. The ranking still agrees with the V5 recomputation, and the newer hit counts are verified independently against the current count table. The authoritative file hashes for this distribution are in `SHA256SUMS.txt`.
- The 2,000-row browser previews in the curated catalog are formatting examples. The hosted service supports 18 human and three mouse host libraries. Its quick mode samples up to 10,000 parents per library. An analysis report should identify the library, assembly, sampling mode, seed, actual count and protocol.
- The source distribution omits production storage, large genome resources and historical downloads. Full deployment and browser tests that require those resources have additional prerequisites. The hosted service and the self-contained synthetic trial serve different purposes. Check the scope of the [software licences](LICENSE.md) and [external resources](THIRD_PARTY_NOTICES.md).

## Release notes for 33.6

The 33.6 update covers seven web files, including the public profile, and adds the enzyme catalogue review table. The release retains the production service sources selected for the 33.5 distribution and its portable wrapper settings. It is a source distribution with reproducible fixtures. It excludes host configuration, credentials, private jobs, full biological libraries and large reference files. The public contact information in the interface is the approved project profile. The software DOI is recorded on the archival platform when published.

## Optional tools and limits

The theoretical mapping page in the archived interface loads recorded examples. The HTML also contains a whole-genome search button, but the archived page script does not wire up that button. For this release, use the synthetic V5 test above for reproducibility. The optional mapping code is in `site/map/`. A complete local reference setup and example resources are required to exercise the separate mapping tool.

The legacy browser tests under `site/checks/` and `tests/` that reference large prebuilt indexes, the historical 75-sample browser dataset or hosted downloads are intended for configured environments. They are outside the stand-alone synthetic check.
