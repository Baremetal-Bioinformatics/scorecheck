# Scorecheck 0.2 research log

Exploratory protocol dated 2026-12-14. The lipid outcomes and inventory were already known. This is an internal design record, not external preregistration. See VALIDATION.md for the proposed confirmatory study.

## Questions fixed before inspecting height outcomes

1. Can one implementation reproduce the four lipid screens? Compare every candidate-based result and ordered marker record to the handoff. Any difference fails replay.
2. Does a strict identifier requirement lose evidence on position-only height files? For PGS002980 and PGS002981 (same publication), compare original-ID matching with an exploratory unique-coordinate fallback against GCST90018959 GRCh37. Predict at least one sparse-to-evaluable transition. Also include PGS004119 as a source-related comparison. Select these three beta-weighted height scores from seen publications for development only. Expect higher scores to correspond to greater height. Treat unknown sample overlap as non-independent. Record matched denominators and inversions separately. No claim of correct coding from agreement.
3. Can the historical rule detect global flips and miss localized or scale errors? On 100 synthetic independent positions with aligned coefficients, expect review at 90 and 100 flips, below threshold at 89, no directional alert on positive rescaling and abstention at nine matches. This tests implementation and blind spots, not population sensitivity.

Use the pilot threshold, non-palindromic autosomal SNVs, strong reference P ≤ 5e-8 and no strand rescue. Keep secondary analyses separate. Stop on ambiguous input format or digest drift. No new thresholds based on these results.

## Publication decision

A methods paper requires independent source review, independent families, a locked benchmark, uncertainty estimates and prospective evidence of useful detection at acceptable review cost. If evidence is weak, publish limitations or a technical report only if useful. Retain null and negative results. No prevalence estimates from this phase.

## Observations on 14 December 2026

The height hypotheses and adapter were committed at 0f5ca0d before the height analysis. Lipid replay and synthetic controls had already been run before that commit.

**Replay supported.** All 256 processed scores reproduced across four screens with 273,829 ordered evidence records. This checks candidate-based calculations only. It does not re-establish score eligibility or validate the original extraction.

**Height comparison inconclusive as specified.** None of 249,187 strong autosomal rows in the original [GCST90018959 release](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018959/) had usable rsIDs. The strict comparator is unavailable for all three scores. We cannot isolate the cost of missing score IDs. Position keys are internal labels, never inferred rsIDs.

| Development score | File rows | Coordinate matches | Inverse | 1 Mb windows |
|---|---:|---:|---:|---:|
| PGS002980 | 2,469 | 1,066 | 0 | 581 |
| PGS002981 | 2,500 | 1,073 | 0 | 581 |
| PGS004119 | 2,632 | 2,632 | 0 | 996 |

The exploratory coordinate analysis recovered evidence in every file. A separate positional join on the normalized reference reproduced all three totals and signs. The first two scores share a publication and each lost 231 rows at the allele filter. The third explicitly names this source GWAS. Do not pool observations as independent evidence. Sign agreement cannot establish source fidelity, including coefficient scale. [Machine-readable results](results/height.csv) include input fingerprints.

**Synthetic expectations supported.** The detector triggered at 90 and 100 flips, missed 89 flips and 100-fold positive rescaling, and abstained at nine retained matches. Swapping alleles alone triggered review. Negating the weights while swapping alleles preserved direction. These [15 challenges](results/synthetic.csv) share one constructed parent. They measure behavior at selected boundaries.

**Next falsifiable experiment.** Freeze an identifier-bearing height reference and a matched coordinate subset. Compare original-ID versus position matching on identical rows, then mask only score IDs, only reference IDs and both. Prespecify maximum acceptable erroneous joins on known mappings before relaxing any production policy. Include discordant IDs and multi-allelic loci. Test source reconstruction separately. The current evidence supports a software prototype and further experiments. It cannot justify a prevalence claim or a validated methods paper.
