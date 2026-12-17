# Paired Catalog file audit · 0.3

## Scope

On 14 December 2026 we sampled the [PGS Catalog](https://www.pgscatalog.org/downloads/) using the November inventory. Within development and unassigned publication groups, rank by ascending declared variants then score ID. Require at most 10,000 declared variants. First take one per publication plus the four known count cases (444 pairs). Extend to ten per publication plus those cases (868 pairs including the first run). No reserved publications. This is a size-biased engineering sample. It includes previously inspected positives. Do not estimate prevalence or detector performance from it.

The [manifest](results/files.csv) covers 868 of 7,037 models, 441 source publications and 280 mapped trait IDs. We read 374,500 logical records in each representation. Both files were available for every selected score. The archive contains metadata and result hashes. Raw downloads stay in an ignored cache. The v0.2 inventory file_check field remains frozen at its original three-file run. Use the new manifest for v0.3 coverage.

## Findings

| Observation | Scores | Interpretation |
|---|---:|---|
| Different declared and observed counts | 7 | Both versions have the same observed count |
| Identical repeated row | 1 | PGS005322 repeats rs3918226. Verify weighting intent before deduplicating |
| Empty effect allele | 1 | PGS000148 at rs7229639. Counted allele unresolved |
| Quoted newline within allele | 1 | PGS005164 at rs8176636. 109 logical rows, 110 physical data lines |
| Weight precision differences | 8 | 63 decimal differences. Maximum absolute difference 3 × 10⁻¹⁷. All convert to identical binary64 values |

All 18 review entries span nine publications. No finding alone establishes an erroneous score. Of the seven count discrepancies, PGS002284–87 had 285 rows against 286 declared, repeating the pilot. The other three were PGS000158 (10 vs 11), PGS000028 (86 vs 83) and PGS005307 (65 vs 64). A row need not represent a unique locus. Review source models and complex terms before attributing the counts.

Of 868 pairs, 716 agreed on raw parsed source fields, 144 differed only in accepted formatting, and eight had the small precision changes. The comparison excludes harmonization annotations. It does not validate the correctness of new positions or inferred alleles. Separately, 459 records across 57 files lacked a populated chromosome and positive position pair. Count this as mapping coverage, outside the review total.

## Rules and reproduction

Treat TSV quoting as significant, with embedded field separators flagged. Our initial line-based parser falsely counted the multiline allele as a row mismatch. The corrected parser preserves it for review. Compare multisets of parsed source rows by field name, preserving duplicates. Ignore hm_ columns. Normalize case on boolean flags and compare decimals exactly on weights, dosage terms, OR, HR and effect frequencies. The second diagnostic reports numeric deltas only when rows correspond in order and other normalized fields match. The precision diagnostic and multiline fix followed initial inspection and need prospective testing.

The scanner checks file ID, publication, GRCh37 header, row width, duplicate fields, counts, blank effect alleles, weights, repeated records and differences between versions. A clear result only covers these checks. It cannot rule out defects inherited from the publication. No observed score is rewritten.

```sh
python3 catalog_scan.py --fetch --verify results/files.csv
python3 build.py files results/files.csv
```

Open FileReview.html. The first command requires curl with parallel and remove-on-error support. It permits four simultaneous downloads, limits each to 50 MB, verifies gzip integrity and caches each completed file. Repeating it fills gaps. Without --fetch it operates offline. Default output is cache/files.csv. SHA-256 comparison against results/files.csv detects drift after acquisition. To compare a later release, isolate the cache and inventory. For an expanded pass use --depth and --ceiling and a separate --out. Memory grows with rows per score. Large genome-wide files need a disk-backed comparison strategy before widening the ceiling substantially. Respect individual file terms.

The next useful checks are independent reconstruction of the repeated and missing-allele cases and a stratified larger-file sample. Confirm any apparent discrepancy with a second reviewer before contacting maintainers.
