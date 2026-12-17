# Coordinate matching experiment · 0.3

## Design fixed before running the comparison

The previous lipid screen already showed gains from relaxed matching. This is exploratory reuse of development data. The height comparison had no usable reference rsIDs. Here we ask whether removing identifiers on either side of a known join preserves the mapping, and how much the current matcher adds over harmonized IDs alone. Use the pinned handoff archive and all 256 processed lipid scores, GLGC 2013 GRCh37, the historical allele and significance filters, and the existing threshold of ten matches. Keep unreported weight types exploratory.

1. On unmodified candidates, report primary, generic and coordinate modes separately. Count scores that cross ten matches, scores lost, publication overlap and gains over a **matched-filter ID baseline** that uses the same coordinate-uniqueness rules but requires an original or harmonized ID. Experiments count score–marker pairs. Do not treat rows as independent replicates.
2. Restrict the masking challenge to original-ID primary matches, preserving the reference background. Remove both score ID columns, the reference IDs, or both. Preserve duplicates when blinding the reference. Compare accepted joins against the original marker, position, effect, weight and sign. Expect complete recovery for uncorrupted unique sites. Require zero incorrect joins and no lost matches on known mappings before considering wider deployment.
3. Stress each primary match with a wrong locus chosen from a different known reference marker with identical unordered alleles, in isolation to avoid duplicate score loci. Retain the true score ID unless masked. Require zero accepted corruptions in each arm, including controls with both IDs visible. Also require rejection of duplicate score positions and alternate reference alleles at the same locus. With missing identifiers, a same-allele collision may be indistinguishable from a correct mapping. Any accepted wrong join blocks promoting coordinate-only results to verified matches.

The tests cannot prove natural matching accuracy. Primary matching selects for coordinate agreement. Adversarial collisions are deliberately enriched, and no natural error frequency follows from them. Do not extrapolate gains to the Catalog or change production thresholds.

## Results

Run `python3 coordinates.py` from the repository root. The [coverage table](results/coordinates.csv) and [paired masking table](results/coordinates_masking.csv) retain score and publication IDs. Check toy duplicate, alternate-allele and masking controls with `python3 -m unittest test_coordinates`.

| GLGC 2013 mode | Matches | Evaluable / 256 | Publications represented among evaluable scores | Flagged |
|---|---:|---:|---:|---:|
| Original ID | 80,189 | 146 | 28 | 5 |
| Generic ID | 80,189 | 146 | 28 | 5 |
| ID with coordinate filters | 80,189 | 146 | 28 | 5 |
| Coordinate | 141,115 | 233 | 35 | 5 |

The exploratory screen gained 87 beta-weighted scores across eight publications and lost none. One publication already had an evaluable score. Coverage increased from 57.0% to 91.0% within the processed subset. The coordinate filter rejected 643 ID conflicts. The 60,926 additional matches lack independent identity verification.

| IDs removed | Correct joins on 80,189 intact mappings | Wrong joins accepted on 80,189 adversarial replacements |
|---|---:|---:|
| Neither | 80,189 | 0 |
| Score | 80,189 | 80,189 |
| Reference | 80,189 | 80,189 |
| Both | 80,189 | 80,189 |

For each allele pair we cyclically permuted distinct reference loci, preserving uniqueness within each score. Every deliberately wrong position thus had a compatible allele pair. When either identifier was missing, every collision survived. The zero-error deployment criterion failed. Keep coordinate results separate and exploratory. Require independent variant identity evidence to upgrade them. A next study should sample newly recovered rows against independent author variant tables and document assembly and mapping provenance before measuring real-world error.
