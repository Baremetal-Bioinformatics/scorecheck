# Lipid direction investigation · 0.5

## Development design

The HDL reversal and three concordant scores in the same publication were known before this follow-up. First ask whether the frequency column better fits the printed allele or its opposite. Use GCST90018959 as an external GRCh37 allele-frequency comparator only. Do not use its trait effects. Require unique positions and exact nonpalindromic SNV pairs. Summarize both all such matches and the frozen GLGC 2013 evidence subset. Require the comparator frequency to differ from 0.5 by at least 0.10 to compare direct and opposite frequency distances. Report all ties, direct and opposite preferences and median absolute differences. Ancestry and sample overlap can bias these diagnostics. Do not infer true variant identity or dosage intent from positional matching.

Second, match strong sites by rsID, locus and alleles against GLGC 2013 across the four published lipid scores. Compare numeric weights to the aligned GLGC coefficients. Within shared IDs, compare allele choices and reported frequencies to distinguish an HDL-specific orientation from a shared reporting convention. No independent validation is claimed.

## Zubair findings

Among strong markers with matching original IDs, GRCh37 locations and allele sets, all 282 HDL weights exactly opposed aligned [GLGC 2013](https://csg.sph.umich.edu/abecasis/public/lipids2013/) coefficients. All LDL (272), triglyceride (221) and total cholesterol (322) weights matched exactly. The other allele is inferred. All HDL comparisons with overlapping sibling sites (40 LDL, 108 triglyceride, 85 total cholesterol) had identical counted allele and reported frequency. These are pairwise counts with possible repeated loci.

For HDL, 832 of 883 rows survived the initial ID, position and nonpalindromic allele filters. Of 823 external positional matches, 667 passed the frequency margin. All 667 were closer to the printed allele, including all 232 informative strong matches. Median absolute discrepancies were 0.0234 for printed and 0.5990 for opposite. The three sibling models had 2,013 informative comparisons with the printed allele favored in 2,010, one opposite and two ties. Results support an HDL-specific sign discrepancy over an across-trait allele labeling issue. They cannot establish whether [the authors](https://pmc.ncbi.nlm.nih.gov/articles/PMC6497671/) deliberately reversed HDL risk, reversed the reported quartiles, or applied a different calculation. The external data lack usable rsIDs. Frequency proximity does not prove identity.

## Johnson follow-up after inspecting the earlier offsets

For each S4 row, assume its weight refers to S4 A1, as suggested by the earlier 139-site comparison. Count [S1 A2](https://doi.org/10.1371/journal.pone.0126361.s003) dosage. Use the [S4](https://doi.org/10.1371/journal.pone.0126361.s006) weight if S1 A2 equals S4 A1 and negate it otherwise. Omit the intercept ordinarily needed to preserve absolute scores after recoding. This predicts a constant shift per trait relative to S4 A1 dosage, equal to minus twice the sum of weights on recoded sites.

The shifts are +0.2042 HDL, +0.6868 LDL, +0.4608 total cholesterol and −0.7024 triglycerides. Across the 16 [Table 1](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0126361) means, mean absolute error falls from 0.55779 (S4 A2) or 0.51796 (S4 A1) to 0.00605. No intercept was fitted. All residuals are positive. Seven exceed a worst-case rounding bound assuming nearest 0.001 for means and frequencies and 0.0001 for weights. For each mean the bound is 0.0005 plus the sum over markers of 2 × (0.0005 × absolute weight + 0.00005 × (frequency + 0.0005)). This assumes identical diploid samples with complete data and consistent allele orientation. Differences in samples, imputation and undisclosed processing remain possible. Selection of a convention after seeing offsets makes this a reconstruction hypothesis, not independent confirmation. The original scripts remain necessary.

## Replay

Use the existing v0.2 height, v0.3 paired scan and v0.4 derivation caches (see [V04.md](V04.md) and [USAGE.md](USAGE.md)). Run `python3 lipid5.py` and `python3 -m unittest test_lipid5`. Inputs are hash checked. Outputs are [frequencies](results/lipid5_frequency.csv), [shared loci](results/lipid5_shared.csv) and [group means](results/lipid5_means.csv). Only public aggregate data were used.
