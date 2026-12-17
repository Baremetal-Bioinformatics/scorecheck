# Usage guide

Run everything from the repository root with Python 3.11 or newer. The core tools need only the standard library. Start with the [README](README.md) for an overview.

## Genome build check

```sh
python3 buildcheck.py score_hmPOS_GRCh37.txt.gz score_hmPOS_GRCh38.txt.gz
```

Supply the two harmonized files for one score, GRCh37 first. The rows must be in matching source order. A call requires at least 20 eligible identifiers and 90% agreement. Check exceptions even when the predominant assembly agrees. The command reads local files and never changes them.

Scores without source rsIDs cannot get a call from this check. An [experimental alternative](V12.md#coordinate-only-check) compares alleles with the reference sequence instead.

## Direction check

```sh
mkdir -p cache
python3 prsqc.py examples/score.tsv examples/reference.tsv Demo GRCh37 --direction higher --policy primary > cache/demo.json
python3 build.py reports cache/demo.json
python3 build.py blind cache/demo.json
```

Use trusted local JSON reports. Each build replaces the corresponding local HTML output. Multiple paths are supported. The score input is a plain or gzipped PGS-style TSV. Specify the trait, reference build and intended direction from the source before inspecting signs. Require signed additive beta weights or manually confirm NR semantics with --confirm-nr. Follow the example reference header, one-based autosomal coordinates and uppercase alleles. Harmonized coordinates require matching HmPOS_build. No strand rescue or liftover.

- primary requires original identifiers, coordinates and allele pairs.
- generic (legacy default) allows harmonized identifier fallback and omits the duplicate score-position filter.
- coordinate is exploratory. It requires unique matching positions, excludes conflicting known IDs, and permits position keys such as pos:1:100 when external IDs are unavailable. Inspect unresolved IDs. Use only for verified assemblies.

All three use nonzero weights, unambiguous SNVs and reference P ≤ 5e-8. At least ten matches and 90% opposite signs trigger review. One lead per fixed 1 Mb bin is a sensitivity analysis. LD clumping and calibration remain future work. Primary and coordinate modes retain score rows in memory. Use bounded inputs until genome-wide memory benchmarks are complete.

## File comparison reports

Build the review queue for the first 868 file pairs, or for the combined 897:

```sh
python3 build.py files results/files.csv
python3 build.py files results/files.csv results/large.csv
```

Open FileReview.html. For an independent review, substitute `blind-files` to create FileBlind.html with the observations removed.

## Review workbench

Use blind mode with one report per score and separate reviewer profiles. Blind.html omits detector outcomes, evidence and expected direction. Provide the public sources separately. Enter a reviewer ID, decision and supporting evidence, then save explicitly before navigating. Export the JSON and import it into the corresponding full report. Different reviewer decisions appear in history with a disagreement notice. Record adjudication with a separate reviewer ID. Report identity includes the complete input report, so changed evidence requires fresh review. This is local review support, without authentication, automatic synchronization or tamper protection. v0.1 browser notes remain separate. Export before closing, particularly on file URLs.

For an optional Chrome smoke test with Playwright installed, build the two demo pages above and run `node smoke.cjs Blind.html Scorecheck.html`. Use synthetic notes only.

## Synthetic benchmark

`python3 benchmark.py` regenerates [results/synthetic.csv](results/synthetic.csv), which applies known changes to a synthetic score and records what the direction rule reports.

## Catalog inventory

This section needs the local pilot archive, which is [not distributed](NOTICE.md). The resulting [inventory](results/inventory.csv) is tracked.

The 24 November 2026 [PGS Catalog](https://www.pgscatalog.org/downloads/) snapshot was retrieved on 14 December. 7,037 score IDs agree between the list and bulk metadata. They represent 821 mapped trait IDs and 644 distinct score-source PGP IDs. The Catalog's broader publication count includes records outside this score-source field. Metadata flags route files for review. They do not indicate defects. Declared variants total 4,546,674,477 across scores, counting repeated sites.

```sh
python3 fetch.py
python3 observatory.py
python3 height.py
python3 build.py snapshot cache/PGS*.primary.json cache/PGS*.coordinate.json
```

fetch.py uses curl for the two bulk inputs, three development scores and [public height GWAS](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018959/) (roughly 350 MB total). It checks SHA-256 against the tracked release and stops on drift. Obtain the matching archival bytes if upstream changes. The height adapter also verifies the provider MD5 and schema. See [registry](registry.toml) for comparison assumptions. Output includes local full JSON evidence and cache/Height.html. Only aggregate results and hashes are tracked for this experiment.

The census checks metadata across all IDs and inspects locally available GRCh37 harmonized files named cache/PGSxxxxxx.37.gz for identity, assembly, row counts, missing alleles and weight format. Three files underwent those basic checks in the original v0.2 experiment. The frozen lipid archive has separate provenance. Use --cache and --out with separate directories for another snapshot. Keep scores.csv and ids.txt together. Review removals and publication changes explicitly. Release dates in the inventory are per score. The partition is a publication-level precaution. The 95 reserved candidates and 910 other scores from those publications still require shared-source and model-lineage checks before confirmatory use.

With the same archive, `python3 replay.py` repeats the original lipid screen and compares it with the frozen results and ordered evidence, without running archived code. The separate legacy resume.py requires the extracted lipid-audit directory, requests, C++17 and zlib. It can download several GB. Keep it separate from the v0.2 cache.
