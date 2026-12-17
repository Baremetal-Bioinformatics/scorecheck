# Scorecheck validation and Catalog expansion

Draft for discussion · 14 December 2026 · Public score files, public summary data and synthetic fixtures only. This is a proposed protocol. Freeze a version and split manifest before evaluating new scores.

## Claims and boundaries

| Question | Evidence required | Limit on the conclusion |
|---|---|---|
| Does this file encode the intended model? | Trace the file to a specific author table, code, supplement or explicit model specification. Reconstruct counted alleles, transformations and weights independently. | A mismatch between two artifacts does not identify which is wrong. Record the affected version and stage. |
| Is its direction consistent with external evidence? | A prespecified, compatible phenotype and reference, allele alignment, sufficient independent loci and a validated rule for that model class. | A discrepancy warrants review. Agreement cannot certify correctness or predictive utility. |
| Was it applied correctly and does it predict in a target population? | Future scoring-engine tests and independently governed cohort evaluation. | Out of scope. Preserve model semantics and a stable file identifier for future linkage. |

Keep separate outcomes per test. A file can have a row-count discrepancy, match its source weights and lack enough external evidence. Never infer clinical validity, automatically flip coefficients or choose a direction that improves agreement.

## Baseline and first expansion

The lipid checkpoint processed 256 of 369 eligible scores. Of 146 primary-evaluable scores, five known cases from two publications triggered review. The 110 sparse and 113 pending scores stay visible. The 2010 and 2013 GLGC releases overlap. Neither the earlier signals nor the secondary analyses constitute independent replication.

The following counts come from lipid-audit/next_inventory.csv in the local pilot archive joined by publication ID to non-excluded rows in results.csv, including pending lipid scores. Recompute at each release. “New” means absent from that lipid inventory only.

| Candidate mapping | Scores | Publications | New publications | Scores from new publications |
|---|---:|---:|---:|---:|
| ApoA1 | 3 | 2 | 0 | 0 |
| ApoB | 4 | 3 | 0 | 0 |
| Height | 106 | 20 | 7 | 17 |
| BMI | 141 | 38 | 22 | 43 |
| Systolic BP | 83 | 29 | 17 | 22 |
| Diastolic BP | 61 | 21 | 10 | 13 |
| Unique total | 398 | 61 | 42 | 95 |

Reproduction inputs in the local pilot archive ([not distributed](NOTICE.md)), SHA-256 of decompressed CSV bytes

- next_inventory.csv `53cc012f016b8dcd568b2f2715b547107a57ba72ee644872c700ad7f3658efc0`
- results.csv `61a5b05c40d6d0fafe21e72c34eb141f4388311e0a67d4d0c6f12488eebe590c`

### Freeze before analysis

1. Snapshot [bulk metadata](https://www.pgscatalog.org/downloads/) and [release information](https://www.pgscatalog.org/). Store release, retrieval date, URL, raw hash, file format, usage terms, PGS and PGP IDs, trait mapping edges and source lineage. Compare IDs against the release list. Track additions, removals, changed bytes and changed semantic content separately. Retain inaccessible records and retry history. Deduplicate by score for inventory, by score version and test for results.
2. Group related scores before splitting. Link publications sharing direct source weight tables, derived models, near-identical weights or prior versions. Keep each connected group in one partition. Track shared discovery cohorts and references separately. Unknown overlap stays unknown. Quarantine the lipid families and all previously inspected outcomes for development.
3. Use ApoA1/B and seen-publication height/BMI scores for engineering. Verify ApoA versus ApoA1. Separate adult BMI, thinness (10 candidates), childhood traits and transformed phenotypes. Reserve unseen families for locked evaluation. Hold both BP traits together as a transfer test, excluding development relatives from independent counts. Record medication adjustment, sex-specific definitions and measurement protocol. If linkage reduces the holdout, report the smaller denominator.
4. For each trait, freeze an endpoint card with inclusion rules, expected direction and rationale, units, transformations, ancestry context, model classes, build, primary reference accession and hash, secondary reference, LD panel, exclusions, thresholds and analysis code version. Select references before inspecting concordance. Label comparisons as source reconstruction, overlapping, independent or unknown. Require documented disjoint samples for an independent replication claim. If unavailable, retain the narrower claim.
5. Lock the manifest, seeds, review forms, metrics and decision rules. Restrict access to holdout labels during tuning. Log exceptions. Changes after unblinding require a new protocol and fresh validation families. Use the next release's genuinely new families as a prospective test.

## Validation experiments

### A. Implementation and regression

- Replay the archived candidate tables with the frozen algorithm. Require the same eligibility, per-test denominators, marker identities, aligned signs, exclusions where available and outcomes. Preserve the archived evidence and result files as goldens. Separately test raw extraction against a small independently parsed subset with verified hashes. Candidate replay alone cannot test download or extraction.
- Reconcile the two implementations explicitly. The pilot requires original rsID for primary matches and checks candidate-coordinate duplicates. The generic CLI permits harmonized ID fallback and handles duplicate positions differently. Give each policy a version. Never silently pool them.
- Build hand-calculated fixtures and a second simple implementation independent of production matching code. Cover swapped alleles, swapped alleles with negated weights, reversed trait direction, palindromes, missing IDs, build conflicts, duplicate loci, zero and nonfinite effects, unsupported models, truncated input and boundary cases (9/10 sites, 89/90%, P exactly 5e-8). Verify order invariance and reconciliation of every row. Distinguish unchanged direction from unchanged raw score when recoding an allele introduces an intercept.
- Require complete agreement on deterministic fixtures, reproducible output across chunk sizes and worker counts, and explicit errors or abstentions on unsupported inputs. Record peak memory, runtime and interrupted-run recovery on small and genome-wide files.

### B. Controlled fault injection

Start with independently checked source reconstructions and synthetic models with known truth. Keep each parent and all descendants in one split. Store seed, affected rows, intended failure and expected observability in a hidden answer key.

| Perturbation | Expected evidence |
|---|---|
| Negate all weights or swap counted alleles alone | Global reversal on informative aligned markers |
| Flip 1, 5, 10, 25, 50 or 90 percent of rows | Detection curves by matched fraction, locus count and affected absolute weight |
| Target the largest weights, one chromosome, one table or unmatched rows | Localized disagreement or explicit blind spot |
| Multiply by a positive constant, shift decimals, confuse OR with log OR | Source or representation mismatch. Signs alone cannot establish scale. |
| Drop, duplicate or truncate rows, change build, shift coordinates | Integrity findings and changes in coverage |
| Shuffle rows, recode equivalent directions, vary rounding within declared precision | No new directional alert |

Include unmodified controls, deliberate inverse phenotypes, correlated markers, mixed ancestries and legitimate joint or shrinkage models. Vary overlap and concentration of evidence. Report both end-to-end detection and detection conditional on evaluability. An injected error entirely outside the matched set remains a miss for end-to-end sensitivity. Estimate uncertainty across independent parent families, never across repeated mutations as if independent.

### C. External consistency

Keep the historical rule as a named comparator (at least 10 matched sites, at least 90% inverse, reference P ≤ 5e-8). Report the original 1 Mb analysis separately. For a candidate primary rule, select one lead per LD clump using reference significance and deterministic ties, without looking at score signs. Freeze panel ancestry, build, clumping parameters, long-range LD handling and missing-panel policy per endpoint. Analyze sensitivity to panel choice. Missing LD support limits the claim.

Compare the baseline with clumped sign disagreement, exact opposite coefficients at source precision and partial-error diagnostics. Reserve magnitude tests for models with a justified coefficient relationship. Jointly fitted weights can disagree with marginal effects. Evaluate those models separately. Use development families to choose one primary rule per supported class at a prespecified review budget, then lock it. Report secondary screens separately. Avoid treating correlated signs as independent coin flips. If making formal discovery claims, preregister a defensible null and multiplicity control across the tested family. Otherwise report descriptive review flags.

### D. Independent adjudication

Sample all flagged families plus a seeded probability sample of unflagged and sparse families stratified by trait, method, size and ancestry context. Record sampling probabilities. Give two reviewers the source evidence without detector results or each other's decisions. Ask them to independently reconstruct intended direction and coding before revealing the discrepancy. A third reviewer resolves disagreements. Preserve citations, table cells, calculations, artifact hashes, conflicts and rationale.

Use separate labels for confirmed file discrepancy, intentional coding, incompatible comparison, expected method difference, verified agreement within reviewed scope and unresolved. A missing source is unresolved. Source verification takes precedence over a GWAS vote. Report raw agreement, agreement by class and unresolved fractions. Do not promote a review flag to a public error claim without independent confirmation.

## Metrics and release decisions

Publish a flow table by release, trait, method, ancestry context and file size. Count unique scores, publications and linked families at each stage from inventory through retrieval, parsing, eligibility, matching, evaluation, flagging and adjudication. Always show missingness and reasons. Include the distribution of effective loci and how much of each score was examined.

- **CLI correctness** requires all deterministic tests and frozen regression checks to pass. Any intentional difference needs a new protocol ID and a documented marker-level comparison.
- **Experimental Observatory** may publish coverage and internal review queues after ingestion reconciliation. Report alerts per 1,000 evaluated scores and per family, reviewer time and incremental yield over the frozen rule. No universal pass badge.
- **Validated detector**, proposed target per supported model class, requires a one-sided 95% lower bound of at least 95% sensitivity for evaluable injected global reversals and a one-sided 95% upper bound of at most 1% false alerts on independently verified clean controls. Report natural-case performance separately. Partial and scale detectors remain exploratory until assigned their own targets.
- **Sample size** under independent, equally sampled Bernoulli trials with one prespecified observation per family, 59 successes in 59 give a lower bound above 95%, and zero false alerts in 299 clean families gives an upper bound below 1% (exact one-sided bounds). These are best-case minima per endpoint. Errors, clustering, multiple simultaneous claims and unequal sampling require revised designs. The six-trait inventory alone cannot meet these targets.
- **Real-world estimates** use inverse-probability weighting for sampled controls and family-level resampling respecting strata. Report precision, sensitivity, false-alert rate and intervals only when estimable. Show unresolved cases separately and bound outcomes under alternative assignments. With few families report counts and uncertainty directly. Never estimate prevalence from the pilot, injected cases or flagged-only reviews.

## Product boundaries and rollout

One immutable result contract links score artifact, source, endpoint, reference, protocol, software version and run. Include evidence pointers, counts, exclusion reasons and test-specific findings. Keep append-only reviewer decisions separate. A changed input invalidates automatic reuse of a decision.

| Product | First deliverable | Acceptance check |
|---|---|---|
| CLI | Offline audit and replay from pinned manifests, versioned machine-readable results | Same inputs reproduce the same evidence and decisions across environments |
| Observatory | Full metadata census, resumable file checks and per-release differences | Every score accounted for, changed files rechecked, missing files visible |
| Workbench | Source comparison, blinded review, import/export and conflict resolution | Round-trip decisions without mixing releases, reviewers or protocols |

Expand structural checks across all obtainable files immediately after validating each parser. Route unsupported models to explicit coverage categories. Expand biological checks by compatible endpoint, prioritizing reference availability, independent families and likely evaluability. Follow quantitative traits with a separately benchmarked binary disease pilot (case coding and log odds), then time-to-event models with explicit event definitions. Check the actual effect_weight and supplied OR/HR columns before any transformation. Keep non-additive, interaction, haplotype and multi-trait models outside generic directional claims until separately validated.

For future application testing, reserve fields for dosage convention, ploidy, missingness, intercept, scaling, engine version and expected synthetic outputs. Keep participant-level analyses outside this repository. No automatic downloads, scheduled jobs, submissions or public releases are established by this plan.
