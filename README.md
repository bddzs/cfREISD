# cfREISD | restriction enzyme screening for cell-free DNA

Web interface 33.6 · service 33 · scientific engine V5  
Daode Bao, Miaomiao Yan and Xueguang Sun  
Institute of Health and Medicine, Hefei Comprehensive National Science Center, Hefei, China  
Correspondence — Xueguang Sun. Service maintenance — Daode Bao.  
[Public application](https://cfreisd.xyz/bdd) · [User guide](https://cfreisd.xyz/guide.html) · [Contact](https://cfreisd.xyz/bdd#about) · [Source DOI](https://doi.org/10.6084/m9.figshare.35497456.v2)

The workflow ranks enzymes and enzyme pairs using input fragment intervals, reference sequences, target sites, target regions and configurable weights. The browser coverage tools accept coverage calls and compare selected sites with a chosen background. Fragment overlap alone does not measure methylation. Rankings describe simulations under the chosen settings. They do not establish clinical utility or experimental performance.

See [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for a one-command check of all three scores, hit counts and bundled example files.

## What changed in 33.6

The analysis page opens with file upload selected. The built-in libraries remain available in the adjacent tab. Select from 40 enzymes, starting with 19 defaults (171 unordered pairs), or enter a custom recognition site and cut position. Selecting all 40 gives 780 unordered pairs. The DraI form example is separate from the 40 entries. See the [catalogue and source links](enzyme_catalog_review.tsv). The downloadable common-enzyme TSV retains the original 19 defaults.

The service remains at version 33. The V5 scoring code is unchanged. The sample size cap in the interface is independent of the size of each hosted library.

## Reproduce the small example

Use a fresh Linux environment with Python 3.12. Run these commands from the extracted root. Use a new output directory each time.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -B site/operator/app/run_mini_trial.py --output trial
python -B verify_example.py trial/results/combined_ranking.tsv
```

The two input tables in `site/operator/examples` contain 500 artificial fragments each. The reference is `site/operator/reference/synthetic.fa`. The fixture uses two enzymes and one pair. The expected top candidate is MspI+HhaI with a score of 76.56 rounded to two decimals. The reference ranking in `example-ranking.tsv` is included for comparison. This checks software consistency on synthetic inputs. It cannot validate the ranking against independent experiments.

## Test the local service

```sh
python -B tests/selftest.py site
```

Use a disposable Linux workspace with at least 3 GiB free in the temporary directory and ports 8898, 18766 and 18767 free on loopback. The test uses temporary fixtures. It requires no production credentials or production volume. It should finish with `STAGE COMPLETE V33`. Keep this separate from any running service.

## What this distribution contains

The source includes the web interface, analysis service, V5 scoring modules, ingestion and mapping utilities, a small synthetic trial, expected output and test scripts. The browser interface requires a running same-origin service. See the [guide](https://cfreisd.xyz/guide.html) for file formats and interpretation.

- The engine ranks candidates for a fixed protocol. The browser can display efficiency as points. The exported table retains the original log-scale terms. The two displays use the same final score.
- The mini trial runs without the reference sample collection. It uses 1,000 synthetic parent fragments in total. The reference trial has 5,090 retained products for the top pair. A parent can produce multiple products.
- For the provenance of real samples, see [the sample list](ingest/samples.json) and [upstream files](ingest/sources.tsv). The [coverage record](site/docs/GSM8645134_source.md) describes the separate observed example.
- The full hosted service additionally uses biological libraries, reference sequences, [browser reference indexes](site/public/validation/reference/tools/README.md), the full GEO example and downloads. These large resources, production settings and user jobs are outside the distribution. Some links and browser checks require the hosted service. The included [Dockerfile](site/Dockerfile) describes the application image.

## Licence and citation

Bao, D., Yan, M. and Sun, X. (2026). *cfREISD v33.6 — Source code for restriction enzyme screening in cell-free DNA*. Figshare, software. [https://doi.org/10.6084/m9.figshare.35497456.v2](https://doi.org/10.6084/m9.figshare.35497456.v2)

The DOI identifies version 2 of the Figshare record for the [v33.6 source snapshot](https://github.com/bddzs/cfREISD/tree/v33.6). The software version is 33.6. The default branch includes citation updates made after archiving. Use the manifest supplied with the copy you download.

The [V5 engine](site/operator/engine/LICENSE.txt) and the [web application and integration wrapper](site/public/LICENSE.txt) carry separate MIT notices. See [scope](LICENSE.md), [third-party notices](THIRD_PARTY_NOTICES.md) and [citation metadata](CITATION.cff). Preserve all applicable notices.

For the original unmodified source archive, run `sha256sum -c SHA256SUMS.txt` before running the example. If you change files for a new release, regenerate the manifest for that release.
