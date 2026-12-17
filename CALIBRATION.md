# Model-specific sign calibration · 0.5

## Design recorded before fitting

This is an exploratory reuse of the 0.4 development replay. Its prior results are known. Model labels and eligible publication counts were inspected for feasibility. The 0.4 experiment's 10% background failed when reference mismatch and correlation increased. Can a model-specific empirical threshold recover more injected errors than a pooled threshold without creating more unperturbed alerts than 0.4?

Use only the frozen 0.4 lipid beta subset with original-ID alignment. Remove both publications of the five prior global flags entirely. Require at least 30 one-megabase windows as before. Use three method families from the pinned score metadata.

- Significant or previously associated loci, including lead and secondary variants.
- Pruning or clumping with thresholding, including automated and nested variants.
- LDpred2, including CV and auto but excluding weighted combinations.

Exclude all other methods. Require at least three other publications per family. The classifier and exact mapping are in calibration.py. Never use reserved publications. Leave out the entire test publication across all families and traits. Fit only to unperturbed scores. Set the review threshold to strictly above the largest opposing-sign fraction of any eligible training score in the same family. Compare with the same maximum pooled across supported families after removing the test publication. The two rules differ in training pool size as well as family. Also compare to the fixed 0.4 binomial screen and historical 90% threshold using the same windows. Keep unsupported cases as abstentions and use a common evaluable set for all paired comparisons.

Primary endpoint is the change in expected new alerts per publication at 10% random sign flips, family versus pooled, with a separate comparison to 0.4. A new alert requires a quiet baseline. Measure gains and losses separately. Report unmodified alerts, 5%, 25% and 50% changes, family support, excluded counts and range of results when deleting one publication and refitting all folds. Weight test publications equally, averaging scores within each publication. Use the exact hypergeometric distribution of how many initially opposing signs are among the flipped windows. Round the number flipped to nearest integer with halves up. This integrates over all random subsets without assuming independence among original signs. It does not simulate clustered errors.

Do not promote the rule if fewer than 99 calibration publications are available per family. Even assuming exchangeable publication maxima, a maximum-based rank test with m training publications has minimum rank P of 1/(m+1). Ninety-nine is necessary to resolve 1%, and does not establish the false-positive rate. Require positive gain over both alternatives at 10% across all deletion runs and no increase in unchanged alerts over 0.4 before further use. No independent source labels, no biological sensitivity or specificity claim.

## Main results

**Keep the detector experimental.** Only 22 of 244 cases were evaluable. Of the others, three came from prior-flag publications, 143 were sparse, 68 had unsupported methods and eight clumping models covered only three publications. The associated-locus family retained ten scores across five publications. LDpred2 retained twelve across five others. Four training publications per fold imply a rank resolution of just 20%. Related sources may cross publication boundaries.

| Flipped windows | Family maximum | Pooled maximum | Fixed 0.4 | Historical |
|---|---:|---:|---:|---:|
| Unmodified alerts | 11.67% | 5.00% | 0% | 0% |
| 5% new alerts | 51.65% | 8.32% | 0% | 0% |
| 10% new alerts | 65.54% | 25.17% | 5.74% | 0% |
| 25% new alerts | 88.33% | 95.00% | 99.16% | 0% |
| 50% new alerts | 88.33% | 95.00% | 100% | 0% |

All percentages weight test publications equally on the same 22 scores. At 10% inversion the family rule gained 43.33 percentage points and lost 2.96 against pooling, net +40.37. Deleting one publication and refitting gave net +33.74 to +44.86 points versus pooling, +52.76 to +66.44 versus 0.4. These ranges describe sensitivity to composition, not confidence intervals.

The family rule already alerted on three unchanged inputs (PGS004914, PGS004916 and PGS004673). Two were triggered by one opposing sign because the other associated-locus publications showed zero. The resulting publication-weighted unmodified rate ranged from 5.56% to 18.52% under deletion. The apparent loss at 25% and 50% largely reflects the requirement for quiet baselines. Without independent truth, unmodified alerts are review workload, not verified false positives.

## Secondary size control planned after the main results

Compare to every four-publication subset of the same nine eligible training publications, ignoring family. For each test case average alert rates over all 126 sets, holding the number of training publications fixed. This checks the sensitivity of the family-versus-pooled difference to pool size. A maximum over more publications tends to be higher. This descriptive control does not match numbers of models or establish generalizability.

The post hoc size-matched rule averaged 35.21% new alerts at 10% perturbation and 15.69% unchanged alerts. The family rule retained a +30.32 percentage point gain with 4.02 points fewer unchanged alerts than that comparator. This supports studying family structure further, but the support and unmodified workload criteria both failed. A future study needs independent model families, reviewed comparators, model-specific training support and prospective monitoring.

## Reproduction

Run `python3 calibration.py` with the frozen cache/scores.csv and tracked 0.4 inputs. The script checks the metadata and replay hashes and verifies that each selected score is development-only. The offline tests use stored fold metadata if the cache is absent. See [fold thresholds](results/calibration_folds.csv), [deletion analysis](results/calibration.csv) and [secondary size control](results/calibration_size.csv). Thresholds are minimum opposing-window counts inclusive. Columns gain and loss refer to expected discordant alert decisions against the named comparator.
