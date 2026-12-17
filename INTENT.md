# Can an inverse score be distinguished from a sign error?

## Exploratory finding

The four Johnson lipid scores reproduce their published scoring table exactly. All 167 source rows matched the corresponding pinned Catalog files on original rsID, counted allele, other allele and numeric weight. This includes palindromic sites because the question here is literal transcription. No strand inference or GWAS alignment was used to establish agreement.

[Johnson et al., Methods](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0126361) describe summing weighted dosages. [Supplementary Table S4](https://doi.org/10.1371/journal.pone.0126361.s006) specifies A2 dosage and A2 weights. We compared those fields directly with the GRCh37 harmonized Catalog files, whose compressed byte hashes agree with the lipid checkpoint.

| Score | Exact source rows | Opposite signs in the frozen primary comparison |
|---|---:|---:|
| PGS000060 | 46/46 | 37/37 |
| PGS000061 | 37/37 | 27/27 |
| PGS000062 | 52/52 | 40/40 |
| PGS000063 | 32/32 | 25/25 |

This argues against transcription error between Table S4 and the tested files. A deliberate inverse phenotype, an error upstream of the table, an implementation difference or a reference coding issue could still explain the signal. Leave direction unresolved until independent review of derivation alleles, source code and phenotype definitions. These four cases were previously known and share one publication. They are development observations, without independent human adjudication. PGS000825 was outside this source check.

## Tests of what can be inferred

We held 20 synthetic coefficients and reference effects fixed while varying the hidden author specification. The identical 20/20 reversal was compatible with deliberate inversion, a simulated transcription flip or an unexplained published inversion. The masked rule abstained on all three. Revealing source rows isolated the simulated transcription difference. Only a supplied directional specification supported the intentional interpretation. This is a constructed identifiability example, without an accuracy estimate or human blinding trial. The controls output includes the answer key for inspection.

In the development BMI subset, 10 of 98 records had the known label Thinness, all from one publication. The endpoint review list uses this previously observed label only. Neither the ontology mapping nor that label establishes direction. All 98 remain unknown. Reserved scores were excluded.

For a prospective test, obtain independent coding evidence before viewing reference signs. Require two source reconstructions and record conflicts. Measure abstention and disagreement by publication, including deliberately inverse and unflagged controls. Never select a direction from observed concordance.

## Reproduction

Run `python3 intent.py` from the repository root with the pinned cache/scores.csv. The script uses curl for the public supplement and four files, checks SHA-256 and caches them under cache/intent. The script stops if the inputs drift. Run `python3 -m unittest test_intent` offline for the control and snapshot checks. See [source comparison](results/intent_source.csv), [synthetic controls](results/intent_controls.csv) and [development BMI routing](results/intent_bmi.csv).

## Follow-up on the fifth flag

[Zubair et al., Table 3 and results](https://pmc.ncbi.nlm.nih.gov/articles/PMC6497671/) associate the highest HDL-C score quartile with higher HDL-C. The archived PGS000825 comparison instead found all 282 matched coefficients exactly opposite the aligned GLGC 2013 betas. The v0.3 file scan reproduces the frozen GRCh37 file hash. Its 883 original rows and harmonized source fields agree after formatting normalization. The original file lacks an other-allele column. Review the inferred allele, original discovery convention, scoring code and quartile construction before attributing the difference. This is a published-direction conflict requiring follow-up. We have not reconstructed the authors' complete 883-row table.

For all four Johnson files the paired scan found the same original fields in both versions. None of these five discrepancies can be explained by a simple coefficient sign change introduced between the tested original and harmonized files.
