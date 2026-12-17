# Development protocol for v0.7

Internal analysis plan, 14 December 2026. The prior discrepancies and two LDL examples informed these choices. The 1,005 reserved scores remain closed. This is exploratory development.

## Assembly evidence

Use the 31 v0.6 priority cases and up to 31 other scores from distinct additional publications with at least 20 matched coordinates and at most 20,000 declared rows. Order comparison candidates by SHA-256 of scorecheck-07 plus the score ID. These are comparison cases without gold labels. Withhold a call on missing files or mismatched source data.

For a declared GRCh37 or hg19 source, count a distinct rsID only if both Catalog harmonizations report the same original identifier, use Ensembl, have positive coordinates on the same autosome and place the marker at different positions across builds. Require complete source coordinates. Drop repeated identifiers. Include matches to neither in the denominator. Require 20 informative IDs and at least 90% agreement for either build. Otherwise abstain. Report residuals even after a call. No automatic relabeling. Replay with imposed GRCh37 and GRCh38 positions and a balanced mixture. These are implementation controls using the same maps.

## Impact experiments

Use the five v0.6 repeated-term cases and three coordinate examples (two LDL panels and the colorectal panel). For duplicates compare counting each unique row once against counting all occurrences. For coordinates compare full inclusion with dropping mismatched positions or using an unrelated dosage at each such position. The full panel is a mathematical comparator. Neither implementation has been established as correct.

Use independent diploid binomial dosages with common synthetic frequencies 0.05, 0.25 and 0.50. Center on expected dosage and scale both scores by the comparator standard deviation. Report analytical error and correlation, simulation checks and turnover among the top 10% by rank, breaking ties by synthetic row index. Suppress ranks and correlation for constant scores. Use a fixed seed and 10,000 draws per setting. For the half-million-term model use an independent Gaussian approximation for the unaffected background with matching variance. No personal data. No population or clinical inference.

## Throughput and decisions

Take the first 12 distinct publications among unused eligible scores above 1.2 million through 1.45 million rows, ordered by count then ID. Preserve missing cases. Require field-for-field agreement with the established parser on v0.6 and on the newly processed pairs before relying on acceleration. Report wall time, parallelism and repeated rows separately from unique coverage.

For external evaluation, group shared model families before sampling and obtain two independent source decisions with escalation for unresolved disagreements. Lock the implementation, sample, thresholds and missingness policy before opening any holdout. Report workload, unresolved cases, abstention and conditional accuracy by publication, with uncertainty clustered by family. Defer performance claims until that evaluation.

## Proposed independent study, still unopened

**Primary endpoint.** At the publication-family level, how often does a predominant-build conflict agree with an independent reconstruction? A conflict requires an explicit source declaration and a qualifying vote for the opposite assembly. A source that mixes assemblies is a separate outcome. A few residuals alone cannot establish mixed provenance.

1. Freeze an eligible sample frame of families unseen during detector development before running the detector. Check shared weights, earlier versions and discovery sources. Keep connected families together. Treat the existing blood pressure reserve as a possible transfer experiment only after checking eligibility and overlap.
2. Include a random sample of screen-negative and abstaining families as well as positive families. Record stratum sizes, draw probabilities, exclusions and the file hashes before review. A case-enriched panel cannot estimate a population rate without a probability design. Preserve rare and unsupported file types as explicit strata.
3. Give two independent reviewers the original files and study materials with the calls, selection reasons and other decisions hidden. Request author build declarations, independent mapping provenance, exact marker evidence and implementation version. Treat Catalog-derived mapping alone as insufficient for verification. Preserve original decisions and obtain separate adjudication of conflicts. Use agreement, conflict, mixed, unresolved and incompatible labels. Do not reclassify uncertainty as agreement.
4. Publish a flow table for all sampled families. Estimate the verified proportion among adjudicable alerts with inverse sampling weights. Also show the lower and upper bounds when every unresolved alert is counted first as incorrect and then as correct. Report coverage among eligible scores and a separate macro-average over families. Estimate sensitivity only if independently verified conflicts are available across screen outcomes.
5. Set the review budget before opening labels. For scale, 97 independently sampled adjudicable alerts give an approximate worst-case 95% half-width of 0.10 for a simple proportion under the normal approximation. Correlated families, unequal sampling and missing evidence can increase the required sample. Use the actual sampling design for interval estimation and publish counts alone if the number of independent clusters cannot support inference. No claim of that precision is made for this pilot.
6. Stop after the fixed sample or documented evidence exhaustion. Log deviations without retuning. Any threshold change creates a new study requiring fresh families. Before interpreting rank shifts in people, require separately authorized genotype data, matching software and implementation parity, calibration and outcome evaluation.

No invitations, participant data access, reserve evaluation or external release are part of this development run.
