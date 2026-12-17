# Q2 · Can a partial inversion or scale discrepancy be detected?

## Design fixed before the development run

Predict that comparison to an independently reconstructed source will detect small inversions and positive rescaling missed by the historical 90% sign rule. Expect failures when the changed rows are absent. Predict that sign agreement alone cannot determine scale. Use no Catalog scores or held-out labels in this experiment.

Run 20 seeded synthetic parents with 100 aligned, unique markers each. Draw nested samples of 100, 25 and 5 markers per parent. Mutate random, largest-magnitude and consecutive rows. Use 1, 5, 10, 25 and 50 percent sign inversions and whole-file scale factors of 0.01, 0.1, 10 and 100. Include unaltered, rounding, intentional unit conversion, deliberate inverse direction after alignment, joint-model and unsupported external-comparison controls. Keep all challenges from a parent paired. Report alert counts by condition. Repeats do not represent independent publications.

The direct-source comparison requires at least ten matched rows to describe a pattern and a supplied, verified expected multiplier and absolute rounding tolerance. Flag any sign mismatch whose magnitude agrees within tolerance. Look for a common positive factor outside the declared tolerance by intersecting coefficient-wise admissible intervals. Report isolated magnitude differences separately. Never infer model intent or correct a score. Abstain on unverified model relationships. A discrepancy on an observed subset does not establish a whole-file error.

## Results

[All 1,500 synthetic challenges](results/partial.csv) can be regenerated with `python3 partial.py`. The seed is 20261214 plus the parent index. The historical rule raised no alerts across these conditions.

| Matched rows out of 100 | Partial inversion alerts | Scale alerts | Correctly specified controls alerted | Unsupported contexts |
|---|---:|---:|---:|---:|
| 100 | 300/300 | 80/80 | 0/80 | 40 abstentions |
| 25 | 234/300 | 80/80 | 0/80 | 40 abstentions |
| 5 | 300 abstentions | 80 abstentions | 80 abstentions | 40 abstentions |

With 25 matched rows, only 12 of 60 single-row reversals surfaced. Detection rose to 46/60 for five changed rows, 56/60 for ten and 60/60 for both 25 and 50. Every missed mutation at that overlap was outside the matched set. The tested global scale errors affected all rows.

This demonstrates the value of checking visible coefficients when expected values are known exactly. These scenarios supply the correct source relationship, multiplier and orientation up front. That assumption does most of the work. A documented 100-fold unit conversion looks identical to a 100-fold scale error when its multiplier is omitted. Controls deliberately test both situations. The experiment cannot estimate specificity with fallible source annotation, alternative models, unknown rounding or noisy external GWAS. Abstentions are excluded from the control alert denominator.

## Application

Run `python3 partial.py report.json` on an untruncated direction report. The default is unverified. Only supply `--verified-source "citation and table"` after independently confirming the aligned reference values are the intended coefficients for that model. The flag is a reviewer attestation. The software cannot verify citations. Pass `--multiplier` for a documented positive unit conversion and `--tolerance` for known absolute error in score units. Both default to exact identity. Alignment and intended direction must be set upstream. Output records a report hash, marker findings and exact rational factor bounds when available. Mixed changes generate a separate discrepancy category. A common factor is compatible with the observations, without implying causation.

The existing direction CLI filters by statistical significance and omits zero effects. Its evidence covers a subset. Never invent P values to ingest source tables. A complete source check will need a separately validated table adapter. Before inferring useful performance, commission independent source reconstructions, explicitly test incorrect source attributions and measure errors on unrelated families. No external association-only detector has been validated by this comparison.
