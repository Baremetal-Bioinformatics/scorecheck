# Checking the direction, genome build and structure of polygenic score files

**Methods whitepaper · 1.2 working draft · 14 December 2026**

File integrity, source reconstruction and directional consistency in published additive scores

**Central question.** If a distributed score reproduces a published table, what further evidence would establish that it encodes the intended direction? The lipid examples make this question testable. They cannot tell us how often errors occur.

## 1. Abstract

A score can reproduce a published table and still conflict with the direction of association reported in the same study. We describe a reproducible audit that compares file representations, reconstructs author specifications and checks direction against aligned association evidence. Five previously identified lipid scores from two studies motivate the method. A separate structural survey compares 2,118 original and harmonized Catalog file pairs from 483 publications, totaling 252,118,378 observed rows per representation. We found 33 cases for structural or precision review. An assembly comparison recovered two previously identified coordinate discrepancies favoring GRCh38 and abstained on 16 of 62 selected scores. Under simulated independent dosages, reversing the frequency assigned to a repeated term preserved the expected correlation but changed median exits from the upper decile from 57 to 3 per 1,000. In one colorectal cancer score, 18 apparent coordinate conflicts were traceable to two fields in the same source table. In a controlled comparison using two versions of PLINK, four distinct changes produced identical score vectors. Reversing all weights preserved arithmetic agreement between implementations while triggering directional review. PRSice reproduced all 41 vectors it scored and stopped in seven runs. In a prospectively specified coordinate challenge, the assembly rule decided eight of 20 scores per primary condition and abstained on all 12 lacking source rsIDs. In an end-to-end scoring test, exclusion of both copies of a duplicate reproduced the sums from omission. Comparing alleles directly with reference sequence yielded assembly calls for 371 of 1,016 previously audited scores without source identifiers in a size-restricted analysis. Publication-held-out experiments show that method-specific calibration can improve detection of injected changes while increasing alerts on unchanged scores. We report these tradeoffs, failed controls and abstentions. The original scoring implementations and independent human judgments are still missing. The evidence supports a process for investigating discrepancies. It does not establish patient impact or a corrected set of weights.

## 2. Introduction and scope

An analyst obtains a reproducible coefficient file. The reported allele is spelled correctly and the coefficient matches the publication. Which dosage did the authors actually multiply by that coefficient?

Relevant resources include the [PGS Catalog](https://pmc.ncbi.nlm.nih.gov/articles/PMC11165303/), [PRS reporting standards](https://www.nature.com/articles/s41586-021-03243-6), [Catalog calculation and ancestry normalization tools](https://pmc.ncbi.nlm.nih.gov/articles/PMC12041910/) and [pgsc_calc match reports](https://pgsc-calc.readthedocs.io/en/latest/explanation/output.html). We focus on evidence available before target-genotype matching or performance evaluation. We make no claim of methodological priority.

**Contribution.** We organize observations by the evidence needed to resolve them. A single score can have several findings, each with a separate disposition.

| Observation | Example | Evidence needed for resolution |
|---|---|---|
| File completeness | Declared count differs from observed records | Versioned authoritative model and expected term count |
| Term multiplicity | One raw row occurs twice | Author list and implementation of the repeated term |
| Assembly or locus | An identifier and a position imply different locations | Assembly-specific mapping with allele and source checks |
| Numerical representation | Decimal weights differ | Arithmetic used by the scoring implementation |
| Endpoint direction | Weights reproduce a table but oppose a reference | Intended dosage, endpoint, transformations and a compatible association source |
| Application consequence | Rank changes under a hypothetical join | Actual matching policy and independently governed evaluation data |

The [prior-art screen](PRIOR8.md) and [expanded search](PRIOR9.md) place these questions alongside resources for variant matching, summary-statistic QC, pipeline reproducibility and model reporting. The distinction matters for test design. A source ambiguity reproduced faithfully by two scorers can pass an arithmetic agreement test. We therefore evaluate source agreement, mapping consistency and downstream sensitivity separately.

## 3. Methods

### 3.1 Evidence and units of analysis

We distinguish the distributed file, an author specification, a variant mapping, an association reference and a scoring implementation. A comparison is specific to its input versions, endpoint, assembly and decision rule. A shared source table can generate many correlated flags. We count score files and publications separately. Each score contributes its logical row count once to the coverage numerator, regardless of how often it was processed.

### 3.2 File integrity and sampling

We froze [7,037 score records](results/inventory.csv) and their publication assignments, then withheld 1,005 records by publication group. We compared each original file with its GRCh37 harmonized counterpart. The first three waves covered all eligible scores with up to 20,000 declared rows plus 13 larger scores. The fourth wave selected six additional scores per size band, taking the smallest eligible model from each successive publication in the band. We visited bands in descending order of size and excluded publications already selected in that wave. [Sampling details](V06.md) specify breakpoints and tie handling. This design tests feasibility at different sizes. The proportion flagged depends on the selection procedure.

The fifth wave used the first score from each of twelve different publications among remaining eligible scores above 1.2 million through 1.45 million declared rows. The [sampling protocol](PROTOCOL7.md) records the selection order. We retained the original parser for comparisons where ordered raw fields did not agree.

For the sixth wave we selected unused eligible scores with 1.5–2.5 million declared rows. We ordered by distance from two million, breaking ties by accession. Each pass included at most one additional score per publication. We stopped at the first score bringing the new total to at least 69 million declared rows. This design tests throughput at a chosen file size and leaves larger models underrepresented. Every pair ran through both scanner entry points, which share a fallback. We independently parsed flagged files with a second tokenizer.

The seventh wave used the same publication rotation with more than 2.5 million and at most 5 million rows, centering selection on 3.5 million and stopping at 150 million additional declared rows. We reparsed all 40 pairs with a second tokenizer. After encountering scientific notation and trailing zeros we added exact decimal comparisons of positions and frequencies to this diagnostic pass and reran it. The primary flagging rules were unchanged.

We counted logical records using a quoted tabular reader. We checked declared counts, missing alleles, weight syntax and repeated rows within each version. We compared multisets of source fields after excluding harmonization annotations. Sorting fixed-width row hashes in bounded chunks preserved duplicate counts while allowing order changes. A second comparison normalized numeric and Boolean spelling. For aligned weight differences we distinguished exact decimal changes from changes after conversion to binary64. These checks cannot detect a shared omission by comparing two versions alone.

### 3.3 Source reconstruction and multiplicity

We distinguished a source scoring specification from a table of candidate associations. For a published score we matched each file term to a table entry and checked whether the same number of occurrences was available. For an association table we tested the weaker proposition that each coefficient could be recovered from a reported effect. One source association can explain the numerical value of two file rows while leaving the reason for a repeated contribution unknown.

We examined the [retinopathy score list in Aly et al., Table S8](https://www.nature.com/articles/s41588-021-00948-2) and [blood trait associations in Vuckovic et al., Table S3](https://pmc.ncbi.nlm.nih.gov/articles/PMC7482360/). The primary blood comparison required a matching identifier and GRCh37 position, the same allele pair, and binary64 agreement with the univariate effect after aligning the counted allele. A secondary analysis allowed missing file identifiers, XY to X chromosome labels and one unit in the last place of the reference weight. We retained the source row index to expose repeated use. The blood score headers cite a preprint, so differences between manuscript versions remain possible.

For a diploid additive model write \(S=\sum_i w_i d_i\). Replacing \(d_i\) with \(2-d_i\) and negating its coefficient preserves the contribution only after restoring the intercept \(2w_i\). A global sign reversal changes ordering. An omitted constant can preserve ordering while shifting all raw values. We used reported frequencies and aggregate score means to distinguish competing conventions when the implementation was unavailable.

**Worked example A.** [Johnson et al.](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0126361), [S1](https://doi.org/10.1371/journal.pone.0126361.s003) and [S4](https://doi.org/10.1371/journal.pone.0126361.s006). We reconstructed each group mean under the printed dosage, complementary dosage and a post hoc signed recoding with omitted intercept. We retained [all residuals](results/lipid5_means.csv) and evaluated rounding bounds without fitting an offset. Group order alone cannot resolve an additive offset.

**Worked example B.** [Zubair et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6497671/), Table 3 and Supplementary Table 5. We compared HDL with three sibling scores, including shared loci, printed alleles and frequencies. We separated the [GLGC 2013](https://csg.sph.umich.edu/abecasis/public/lipids2013/) effect comparison from the [external frequency comparator](https://www.ebi.ac.uk/gwas/studies/GCST90018959). An HDL-specific sign pattern leaves author intent open.

### 3.4 Direction and coverage

The historical direction screen requires at least ten aligned sites and at least 90% opposing signs. We repeated the analysis using one marker per megabase. This limits contributions from dense regions but cannot ensure independence across windows. We [masked identifiers](results/coordinates_masking.csv) to measure how much coverage a position-based join could recover and where it failed to establish identity. In [PGS000028](results/mapping5.csv), two markers with the same reported source position and allele set mapped to distinct loci. We therefore report position-based evidence separately.

We compared fixed and model-specific sign thresholds by holding out whole development publications. We calculated the expected alert frequency over uniformly selected flipped windows and weighted publications equally. We retained unchanged inputs to measure review workload. Because their truth labels are unknown, we cannot interpret alerts on unchanged files as a false-positive rate. [Partial inversion tests](results/partial.csv) and [sign-only controls](results/sign_sim.csv) address different questions about the detectability of altered terms with and without a trusted source.

### 3.5 Assembly evidence

We compared GRCh37 and GRCh38 harmonizations for the 31 scores prioritized by the earlier coordinate screen and 31 comparison scores. The latter came from separate publications and each already had at least 20 GRCh37 matches. Selection therefore favored agreement in that group. We rejected comparisons if the shared source fields differed. Each retained vote required a unique source rsID, matching Ensembl-derived IDs, complete positions and distinct harmonized locations on the same autosome. A source position matching neither build remained in the denominator.

We called the predominant assembly when at least 20 identifiers were informative and at least 90% agreed. We retained the number supporting the alternative assembly and the number matching neither. We tested the decision rule on smaller files by substituting positions from one assembly, then the other, then alternating assignments by identifier. This exercise reuses the same references and measures implementation behavior. It cannot independently validate the mappings.

For a second check we mapped each informative base in both directions using [UCSC chains](https://genome.cse.ucsc.edu/FAQ/FAQdownloads.html). We repeated the vote using only pairs with a unique projected position in each direction matching the other file. We also retrieved primary chromosome placements directly from NCBI RefSNP for the two LDL models and two small comparison models. We compared the submitted position with one-based coordinates derived from single-position substitution records. Identical positions across builds were uninformative. We compared unordered allele sets at matching positions, allowing for strand complementation and retaining differences in variant class. A post hoc extension examined all submitted rsIDs in PGS004912. These resources can share upstream identifiers and reference sequences.

#### 3.5.1 Reconstructing a variant independently of its submitted identifier

In a post hoc investigation we read Tian et al. Table S10 with a second document parser and compared the original file directly with the table. We retained the nine allele conflicts identified in the previous step. We retrieved 201-base [UCSC reference intervals and dbSNP 155 records](https://www.genome.ucsc.edu/goldenPath/help/api.html) at the literal reported GRCh37 coordinate and at both placements of the submitted identifier. We used the reported forward-strand strings. Where either allele matched the reference prefix, we substituted the other and compared the entire edited interval with each alternate sequence reconstructed from the track. This permits shifts within repeats without requiring equal start positions. We allowed either allele to be the reference because a risk allele and a comparator allele do not by themselves specify the genome reference. We did not infer dosage direction or assign a corrected identifier.

We checked candidate records against direct RefSNP GRCh37 placements. These share dbSNP provenance with the discovery track and provide a representation check. As diagnostics we shifted the original anchors by ±1, ±10, ±25 and ±50 bases and examined the remaining submitted identifiers already compatible with their mapped assembly. These controls are selected and correlated.

### 3.6 Simulated scoring consequences

We asked how much a specified implementation choice could change a score. For each of five files we compared counting each distinct raw row once with counting every occurrence. For three files we compared inclusion of all terms with dropping each coordinate mismatch or substituting an independent dosage for that term. The comparator defines the calculation and makes no assertion about the authors' implementation.

For independent diploid dosages with common allele frequency *p*, a term with coefficient *w* contributes variance 2*p*(1 − *p*)*w*². Let *q* be the affected terms' fraction of the sum of squared coefficients. Center each score by its own expectation and divide both scores by the comparator standard deviation. The following expressions follow from the independence of the affected and unaffected sums.

| Change | Root mean square difference in comparator SDs | Correlation with comparator |
|---|---|---|
| Double affected terms | √q | (1 + q) / √(1 + 3q) |
| Omit affected terms | √q | √(1 − q) when q < 1 |
| Replace with independent dosages | √(2q) | 1 − q |

We simulated 10,000 profiles at each of three common frequencies (0.05, 0.25 and 0.50). For the 513,290 distinct terms in PGS002746, we approximated the unaffected sum by a Gaussian with its analytical variance. We used the same unaffected sum within each comparison. We counted how many of the 1,000 highest comparator scores left that group under the changed rule. We broke ties by profile index and suppressed ranking for a constant score. The simulation omits linkage disequilibrium, heterogeneous frequencies, cohort structure, clinical outcomes and raw mean shifts.

### 3.7 Heterogeneous frequencies and dependence

For PGS000862 we considered the 29 distinct terms and doubled the weight of rs115523882. We used three frequency assumptions, uniform 0.25, the nonmajor fraction at each site from aggregate 1000 Genomes counts, and that same vector with just the repeated term’s frequency reversed. Folding all nonmajor alleles into one class defines a sensitivity experiment. It cannot identify which allele the authors counted.

Each diploid draw summed two independent simulated haplotypes. On each haplotype the first site on a chromosome used a fresh uniform random number. Subsequent sites reused the previous number with probability exp(−distance / length), otherwise drawing afresh. We compared independence, aligned thresholds at 10 and 100 kb, and alternating threshold orientations at 100 kb. These choices create dependence without estimating population linkage disequilibrium.

For weights *w*, altered weights *v* and dosage covariance Σ, the squared standardized difference is (*v* − *w*)ᵀΣ(*v* − *w*) / (*w*ᵀΣ*w*). Correlation is *w*ᵀΣ*v* divided by the geometric mean of the score variances. We calculated both from the model and compared them with five runs of 10,000 draws per condition. We ranked integer scores in thousandths to preserve decimal ties. An additional check for independent dosages enumerated the background score distribution by probability convolution, then conditioned on zero, one or two copies at the repeated site. Fractional inclusion at a tied cutoff used the same random priority in both rankings.

### 3.8 Frozen checks and controlled software comparison

We fixed the [decision logic and case bank](results/rules10.csv) at the preceding development revision before the software comparison. We verified module digests and repeated assembly inference using the archived file hashes. This replay measures reproducibility on known examples. The new perturbations were developed to expose boundaries between checks. They were neither sampled from the Catalog nor registered as an accuracy study.

We constructed 12 diploid profiles with complete calls at 20 biallelic markers. The comparator score was the sum of A dosages multiplied by weights 1 through 20. All reference associations were positive. For each [condition](V10.md) we compared the original and GRCh37 representations, applied the direction rule to the original and used both harmonizations to assess the declared assembly. We then projected each of the two scoring files to identifier, counted allele and weight. [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/score) and [PLINK 2](https://www.cog-genomics.org/plink/2.0/score) scored these tables separately against the same target within each condition. We checked sample identities, retained term counts and unstandardized sums. This experiment isolates identifier-based scoring from coordinate-based harmonization.

We extended the comparison to [PRSice-2](https://choishingwan.github.io/PRSice/command_detail/) using both alleles, an identifier, a weight and a fixed synthetic association P value. A paired run added the two source coordinate columns. We kept the target, sum scale and inclusion threshold fixed within each pair. PLINK 2 converted the common target into binary format. We recorded failures separately from sums and compared complete vectors by sample identifier. The modes were exploratory.

### 3.9 Prospective challenge with controlled coordinates

We [locked the design](PROTOCOL11.md) and [selected accessions](results/frame11.csv) before obtaining new file pairs. Among 594 eligible beta scores with 20,001 to 150,000 terms and no annotated interactions, we chose one per previously represented publication, favoring smaller files. We preserved harmonized mappings, source identifiers and repeated rows. We replaced source coordinates in both representations with either the GRCh37 harmonized position or its unique, different, same-chromosome projection through the [UCSC forward chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/). We restricted anchors to autosomes and left ineligible positions blank. Agreement with the GRCh38 harmonization played no role in anchor selection.

We crossed each constructed position set with each declaration and expected an alert only on discordance. Secondary conditions restricted coverage to 19 anchors or assigned positions by hashing the source identifier. The unit was a score within a condition. We counted correct decisions, incorrect decisions, abstentions and input failures against the full planned denominator. The GRCh37 anchor directly reuses a checker input. The projected condition tests consistency with another mapping procedure. Neither supplies independent evidence of the author's intended build.

### 3.10 Separating matching policy from arithmetic

We ran the [pgsc_calc v2.3.0 workflow](https://github.com/PGScatalog/pgsc_calc/tree/v2.3.0) from synthetic VCF and custom score input through score aggregation. We reused the 12 conditions in both representations and added required descriptive metadata. The native workflow used the same PLINK 2 binary as the direct comparison. Each run had one score and a minimum overlap of 0.75. We retained exits at formatting and matching, counted matched, excluded and unmatched terms separately, checked the diploid denominator and compared sums by sample identifier. This isolates differences introduced before aggregation while holding the core scoring program fixed.

### 3.11 Assembly evidence without source identifiers

We counted identifier availability in every previously audited original. We summarized the fraction with no nonempty rsID first across files and then by averaging the within-publication fractions with equal publication weights. Numeric rsID rows bound the number of unique identifiers that can support the frozen rule from above.

For an [experimental alternative](PROTOCOL12.md), we compared each pair of submitted forward SNP alleles with the [hg19](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/) and [hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/) reference bases at the same numeric coordinate on chromosomes 20–22. Repeated coordinates, incomplete pairs and unavailable bases were excluded. Only agreement with exactly one reference counted as a vote. A call required at least 20 votes, at least 90% supporting one build, and compatibility with that build at 95% or more of all callable positions. The last denominator includes positions matching both or neither reference.

For the 20 development scores, controlled pairs combined a conserved reference base at reciprocally mapped positions with a deterministic alternative. We tested both pure builds, a hash-based mixture, a one-base shift and a 19-anchor restriction. We then evaluated unaltered source fields. An exploratory extension applied the same rule to previously audited originals with at most 150,000 terms. No declaration informed the calls. Declarations provide a comparison label of uncertain reliability.

## 4. Results

### 4.1 When a duplicate is reproducible

In [PGS000862](results/repeats6.csv), all 30 retinopathy terms matched 30 source rows on identifier, counted allele and weight. The table lists rs115523882 twice, each time with allele A and weight 1.131. A simple additive implementation summing both terms would assign a combined coefficient of 2.262. Deduplicating would halve that locus's contribution. The table supports the repeated transcription. Only an implementation or explicit author specification could establish which contribution was intended.

The three blood scores showed a different pattern. Each repeated term matched a single association row for the relevant trait. Of 1,948 file terms, 1,943 met strict criteria with source reuse. The secondary analysis matched all 1,948 terms to 1,945 distinct source rows. An association table alone cannot establish whether reuse was intended.

### 4.2 When two columns specify different positions

[Supplementary Table 4 of Fernandez-Rozadilla et al.](https://www.nature.com/articles/s41588-022-01222-9) records a numeric position and a coordinate inside a variant identifier. For all 205 markers in PGS003850, the original position matched the numeric field and the harmonized position matched the identifier. The two source fields disagreed on 18 rows. Every discrepant numeric field equaled the identifier position rounded to the nearest million bases. This pattern is consistent with precision loss. The data do not locate the processing step responsible.

| Marker | Printed position and original file | Embedded position and GRCh37 harmonization | Absolute displacement |
|---|---:|---:|---:|
| rs7038489 | 137,000,000 | 136,682,468 | 317,532 |
| rs11789898 | 137,000,000 | 136,925,663 | 74,337 |

Both markers are on chromosome 9. A position-only join could collapse distinct terms or miss both. The [full comparison](results/crc6.csv) shows agreement of both alleles in all 205 rows and absolute coefficient differences within 0.0005. Checking those fields alone would miss the coordinate ambiguity. The case motivated a post hoc rounding screen, so it cannot independently validate that screen.

### 4.3 Assembly mismatch and residual discrepancies

We compared the reported and harmonized positions of 8,802,863 rows with usable coordinates and a declared GRCh37 or hg19 source build. We observed [5,763 differences across 174 scores](results/loci6.csv). Of these, 5,049 were shifts of ten bases or less. A threshold of 100,000 bases or a chromosome label change outside the sex-chromosome category identified 31 scores for closer review. This exploratory threshold sets a review priority. It has no validated sensitivity.

The [two related LDL scores](results/reference6.csv) illustrate why assembly checks should precede per-marker decisions. All 28 positions in each score differed from their GRCh37 harmonizations. When compared with GRCh38, PGS003403 agreed at 28 positions and PGS000340 agreed at 27. The one residual, rs6511720, differed from both reference positions. The pattern suggests a shared assembly problem plus a separate discrepancy. Counting all 56 rows as independent errors would obscure both the common cause and the exception.

### 4.4 Coverage and precision

The fourth wave added 9,857,007 rows in just 24 scores. [Paired checks](results/wave6.csv) identified 369 repeated groups in PGS002746, each with two nonzero terms. In PGS004640, 105 changes in exact decimal values disappeared at binary64 precision. Both findings reproduced with a [second parser](results/recheck6.csv). Neither establishes an effect on the original study results.

[PGS019768](results/triad.csv) declares 141 variants in three files. Each contains 40 records and only 39 weights. Count reconciliation therefore caught a discrepancy that pairwise comparison missed. The [fifth wave](results/wave7.csv) added 14,800,251 rows per side without new structural flags. The [sixth wave](results/wave8.csv) added 69,027,700 rows in 36 pairs. The [seventh wave](results/wave9.csv) added 151,643,328 rows in 40 pairs. Altogether we read 252,118,378 rows per representation. The [survey](results/coverage9.csv) covers 30.10% of scores and 5.55% of declared rows. The 33 structural or precision flags describe review workload in this sample. No Catalog-wide error rate can be inferred.

The [second tokenizer](results/recheck8.csv) reproduced five new flags. Both PGS000018 headers specify 1,745,180 variants, consistent with the count in [Inouye et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6176870/). Both files contain 1,745,179 rows, matching the frozen inventory. Establishing whether a term was lost would require the original model specification. Four scores from PGP000595 accounted for 8,181 exact decimal differences between versions. None changed a binary64 value or sign.

The seventh wave added one flag. Two [PGS004941 positions](results/positions9.csv) changed from integer text to scientific notation. The original values are recoverable exactly, but the digits-only mapping check excluded both. One term carried a nonzero coefficient. We did not establish that another implementation dropped it. The [second parser](results/recheck9.csv) found no changed numeric weights across the 40 pairs.

On the 24 fourth-wave pairs, the ordered comparison reduced median elapsed time from 31.10 to 18.54 seconds across three trials per scanner. Both implementations agreed on the complete report for all 36 fourth- and fifth-wave pairs. A separate [throughput replay](results/timing7.csv) processed 108,427,077 source rows by repeating the fourth wave eleven times. These repetitions contribute no new evidence about Catalog coverage.

### 4.5 A predominant assembly can conceal exceptions

![Assembly outcomes in selected priority and comparison files](results/assembly7.svg)

**Figure 1.** Of 62 selected scores, 44 supported GRCh37 and two supported GRCh38. Ten lacked 20 informative identifiers and six had no 90% majority. Both GRCh38 calls were the previously investigated LDL models. Five of the six unresolved scores came from a single publication and shared the same vote counts. [Individual decisions](results/assembly7.csv) should therefore be interpreted in publication context.

The [post hoc threshold analysis](results/sensitivity7.csv) illustrates a limitation of this result. Requiring 30 informative identifiers would exclude both 28-marker LDL panels. At the 20-marker minimum, increasing the agreement requirement from 90% to 95% increased unresolved results from six to eleven without changing the GRCh38 calls. We retained the development rule. We cannot select an optimal threshold from known examples alone.

Among the 57 files within the 20,000-row control ceiling, 47 had enough informative markers after substitution. All 47 supported each imposed pure assembly and abstained on the alternating assignments. The other ten remained sparse in all three settings. [These controls](results/controls7.csv) show that the rule distinguishes deliberately contrasting inputs.

We then investigated a residual pattern in PGS004912. Of 179 informative markers, 175 supported GRCh37 and four supported GRCh38. In [Tian et al., Supplementary Table S10](https://pmc.ncbi.nlm.nih.gov/articles/PMC11170922/), the position column is labeled GRCh37. All 183 chromosome-position pairs, allele pairs and coefficients matched the file. Four identifier strings differed after whitespace trimming, including three source variant descriptions represented by a period in the file. Among the four alternative-build votes, one displacement was a single base and three exceeded 100,000 bases. [The row comparison](results/tian7.csv) establishes source fidelity for those coordinates. It cannot identify how those values arose or prove that a study used mixed builds.

The [reciprocal check](results/chains8.csv) retained 2,584,598 of 2,585,705 informative row instances. Of the rest, 907 lacked a mapping in at least one direction and 200 disagreed. No predominant call or abstention changed. The [direct RefSNP checks](results/ref_summary8.csv) reproduced the 27/28 and 28/28 GRCh38 matches in the LDL models. Each comparison model supported GRCh37 at all 22 informative identifiers.

The [extended comparison](results/ref8.csv) placed 176 of 180 submitted PGS004912 identifiers at GRCh37 positions and four at GRCh38 positions. The additional GRCh37 vote reflects a different inclusion rule from the 179-marker analysis. Three of the four alternative positions and six of the 176 predominant positions raised allele questions. Eight reported pairs included a longer allele at an identifier represented by substitutions. At [rs944796](https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/944796), neither T/C nor its complement matched the C/G set. These results motivate checking identifier assignment and indel normalization against original scoring code. They do not establish which allele or identifier to substitute.

#### 4.5.1 An alternative explanation for apparent build switches

The second extraction reproduced all 183 positions, ordered allele pairs and coefficients. For each of the [nine disputed rows](results/identity9.csv), a different dbSNP identifier at the declared GRCh37 location reproduced at least one complete edited interval. The submitted identifier supplied no equivalent edit there. An absent record in a particular release cannot establish incompatibility. Direct [RefSNP placements](results/candidates9.csv) supported all nine alternatives. At five loci the record supported both a longer and a shorter sequence, so even a sequence match left more than one possible edit.

For example, S10 row 73 reports T/C at chromosome 9 position 22,115,286. On GRCh37 this pair is represented at [rs944797](https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/944797). The submitted rs944796 maps one base earlier on GRCh37 and to the reported number on GRCh38. Its C/G alleles fit neither representation of the reported pair. Choosing an assembly from rs944796 alone would conceal the possibility of an identifier discrepancy. The other two alternative-build rows with allele conflicts also had candidates at the stated GRCh37 coordinates. These observations weaken a mixed-build interpretation without resolving which variants the authors scored.

All [171 previously compatible identifier pairs](results/controls9.csv) reproduced the submitted identifier with no alternative match. Only one of [72 shifted positions](results/shifted9.csv) yielded any match, and none recovered the same candidate. These are diagnostics of the matching logic. The 171 comparison pairs were all substitutions, whereas eight of the nine selected conflicts involved unequal allele lengths. Only 20 of 72 offset tests supported a source anchor, with one match among those 20. The tests reuse loci. Neither comparison provides an estimate of accuracy for unselected scores.

### 4.6 How much can a repeated term matter?

![Simulated changes in top-decile membership](results/impact7.svg)

**Figure 2.** Each bar shows exits among 1,000 high-ranking synthetic profiles at an allele frequency of 0.25. The ranges describe three frequency assumptions. They are scenario ranges, not confidence intervals. The two LDL models are shown separately in the [full results](results/impact7.csv) because omitting all discordant positions left a constant score.

Doubling one retinopathy term affected 6.61% of comparator variance and produced a root mean square difference of 0.257 SD. Doubling 369 terms in PGS002746 affected 0.088% of variance and produced a difference of 0.030 SD. At frequency 0.25, the corresponding numbers of top-decile exits were 203 and 25. Thus the larger duplicate count produced the smaller perturbation in these two controlled comparisons.

The coordinate examples also depended on the assumed implementation. For PGS003850, omitting the 18 discrepant terms moved 198 profiles out of the top decile. Replacing their dosages with unrelated draws moved 270. These scenarios represent two possible workflows. They do not bound population effects. An identifier-aware workflow could retain the correct variants throughout.

![Top-decile exits under frequency and dependence scenarios](results/exits8.svg)

**Figure 3.** Each point shows the median number of exits per 1,000 initial top-decile profiles. Lines span five runs. The repeated site had 54 nonmajor observations out of 5,008 in the [frequency template](results/frequencies8.csv). The coefficient was positive (1.131). Under independence, reversing frequency preserves dosage variance but moves the rarer dosages from the high side of the distribution to the low side. The only other modeled site on the chromosome was over 94 Mb away, so the simulated dependence between them was negligible.

Under independence the two settings gave the same expected correlation (0.9940) and standardized root mean square difference (0.1120), yet [median exits](results/ld_summary8.csv) were 57 and 3. [Probability convolution](results/tails8.csv) gave 62.02 and 3.73 expected exits per 1,000 in the corresponding theoretical upper tails. This contrast persists without finite-sample ranking noise. With 100 kb aligned dependence, median exits were 41 and 4. These are synthetic sensitivity results. Neither the frequency orientation nor the dependence model has been established for the original cohort.

### 4.7 Directional evidence and calibration

All 167 Johnson rows match the printed table. All 883 Zubair HDL coefficients agree in binary64. The alternative Johnson coding reduces mean absolute discrepancy from 0.55779 to 0.00605, although seven residuals exceeded the assumed rounding bounds. The Zubair HDL comparison has 282/282 exact inverse associations alongside 815/815 exact concordant associations across the three sibling models. These counts describe matched rows, not independent replications.

![Development calibration tradeoff](results/calibration.svg)

**Figure 4.** At 10% inversion, the family-specific rule generates new alerts in 65.54% of the publication-weighted comparisons versus 25.17% with pooling. Unmodified alerts also rise from 5.00% to 11.67%. Gains do not extend uniformly across perturbations. At 25% inversion the family-specific new-alert rate is lower than pooling (88.33% versus 95.00%). [Analysis and limitations](CALIBRATION.md).

### 4.8 When identical sums have different causes

All [62 archived assembly comparisons](results/replay10.csv) reproduced the previous vote counts and calls. In the [software comparison](results/comparison10.csv), both PLINK versions rejected a repeated identifier in both file representations. The other 44 runs returned all expected sums. As the programs share a lineage and the arithmetic reference reuses the dosage generator, these results establish agreement under the selected options only.

Consider a marker with weight 20 and A dosage *g*. Removing its contribution changes the comparator sum *S* to *S* − 20*g*. Four scenarios produced exactly that vector for all 12 profiles. Eight profiles carried at least one copy.

| Scenario | File records / declared | Terms used | Distinguishing evidence |
|---|---:|---:|---|
| Term missing from both files | 19 / 20 | 19 | The header still describes the original model |
| Intentionally shorter model | 19 / 19 | 19 | The model specification explicitly excludes the term |
| Target lacks the marker | 20 / 20 | 19 | The scoring log records an unmatched identifier |
| Target lacks the specified allele | 20 / 20 | 19 | The scoring log records an allele mismatch |

Only the first scenario triggered the structural rule. The two 19-term models fell below the assembly rule’s minimum. A common score vector therefore admits multiple explanations, each requiring different evidence.

Reversing all coefficients negated all 12 sums. Both scorers agreed, and all 20 signs opposed the synthetic reference. Reversing just the twentieth coefficient in both files changed eight sums but left only one discordant sign. Doubling every coefficient changed all sums without affecting sign agreement. Changing the twentieth coefficient only in the harmonized version triggered the file comparison and changed eight harmonized sums. A build discrepancy triggered the assembly rule without changing identifier-based scores. Neither scorer received positions in its scoring table, so that result does not establish tolerance of an incorrect build in a positional workflow.

### 4.9 What the scoring program saw

In the [additional comparison](results/comparison11.csv), PRSice returned the same sums as both PLINK versions for 22 of 24 representations without coordinates and 19 of 24 with coordinates. Both modes rejected the two representations containing duplicate identifiers. Adding coordinates caused two further stops when all positions shifted by one base and one when the program encountered scientific notation for an integer position. All three of these inputs had yielded complete sums in the first mode. In contrast, both modes scored the fully reversed weights. Arithmetic agreement can therefore coexist with a directional warning.

### 4.10 Where the assembly check can decide

All 20 pairs passed integrity checks. The same eight scores yielded the expected decision in each of the four [primary conditions](results/challenge11.csv). For each engineered mismatch the rule detected 8/20, missed none through a negative decision and left 12/20 unresolved. For each matching declaration it returned eight negatives, zero alerts and 12 abstentions. Conditional agreement of 8/8 describes only 40% of the planned scores.

A [post hoc analysis](results/coverage11.csv) found zero nonempty source rsIDs in every abstaining file. These files contributed no votes even when many coordinates could be projected. Both secondary controls produced 20 abstentions. Only eight files tested the response to a genuine mixture of votes. Hashing an absent identifier assigns every such row to the same build, and the checker excludes those rows anyway.

### 4.11 A duplicate can behave like a deletion

Of [24 workflow runs](results/pipeline12.csv), 19 reproduced all direct PLINK sums, two returned sums where direct scoring had stopped, and three stopped before scoring. The two additional vectors came from duplicate inputs. The workflow excluded both duplicate rows and retained 19 of 21 terms, exceeding its overlap threshold. Across all 12 profiles those sums exactly reproduced the omission case. Two shifted inputs had no matching candidates. Scientific notation for an integer position stopped the remaining run during validation.

| Input in either representation | Direct PLINK | Workflow matching | Workflow sum |
|---|---|---|---|
| Repeated final term | Stopped | 19 matched, 2 excluded | Same as omission |
| Missing final term | Scored | 19 matched | Same as shorter model |
| Target missing final marker | Scored | 19 matched, 1 unmatched | Same as omission |
| Reversed weights | Scored | 20 matched | Negative of baseline |

The [matching record](results/pipeline12.csv) distinguishes exclusions from missing targets. Separating omission from a deliberately shorter model still requires source evidence.

### 4.12 Coverage depends on file size and publication

Across 2,118 [audited originals](results/availability12.csv), 1,071 (50.6%) lacked source rsIDs and 1,259 (59.4%) had fewer than 20 numeric identifier rows. Four publications contributed 796 files without identifiers. Equal weighting of [483 publications](results/publications12.csv) reduced the mean fraction without identifiers to 9.9%. The difference reflects clustering and deliberate sampling.

The [sequence pilot](results/sequence12.csv) recovered both engineered builds in all 20 scores and abstained on all three secondary conditions in each score. On unaltered source fields it called 13 GRCh37 and four GRCh38, including 11 decisions among the 12 scores lacking rsIDs. All 17 agreed with declarations. The designed pairs contained the reference allele by construction.

In the [extended panel](results/transfer12.csv), 565 of 2,017 scores received calls. Of these, 557 agreed with declarations and eight had no reported build. The other 1,452 scores included 1,448 with too few votes and four with insufficient agreement or compatibility. The rule called 371 of 1,016 files lacking identifiers (36.5%), from just 25 publications. No score with 100 or fewer terms received a call. PGS000340 and PGS003403, the two earlier assembly contrasts, each supplied only two positions compatible with both references and no exclusive votes.

## 5. Discussion

Matching decisions belong in the evidence record alongside the final sums. In the repeated-term example a successful workflow removed the entire contribution at one locus. A reviewer needs both the reason for exclusion and the model specification to judge that outcome.

The two assembly checks cover different inputs. Source identifiers can support sparse scores whose variants lie outside the selected chromosomes. Reference compatibility extends coverage when submitted allele pairs are available but identifiers are absent. A matching base is weak evidence at an individual position, and correlated or systematically recoded alleles could mislead a majority rule. Agreement with declarations in a panel that yielded no discordant calls cannot establish sensitivity to real errors. A next test should extend chromosome coverage and assess independently documented conflicts before combining decisions.


Three questions determine how to respond to a discrepancy. Did the distributed file preserve the source? Did the source specify a coherent model? What would a particular scoring implementation do with it? In the two colorectal examples, the source reproduced the apparent discrepancy. In the repeated-term examples, similar-looking file flags had different source support and different effects under simulation. These observations favor retaining the source evidence, competing explanations and an explicit unresolved category for each case.

There are important limits. The assembly comparisons share a mapping pipeline. The two LDL cases motivated the detector, and comparison selection favored GRCh37. Multiple files can inherit one anomaly. In the [calibration study](CALIBRATION.md), only 22 of 244 development models met the support rules. The sign checks are sensitive to reference overlap, ancestry, endpoint definition and differences between marginal and joint effects. Model-specific thresholds failed the support and workload criteria. We retained the experimental methods for investigation and left automated correction disabled.

## 6. Independent validation and reproducibility

The [review kit](site/kit/README.md) provides six constructed cases and one deliberately selected public example. Its 42 observations exercise term multiplicity, coordinate agreement, position spelling, counts, local sequence equivalence and allele compatibility. A reference match indicates implementation agreement on these examples. A reviewer can preserve a disagreement with its evidence and limitations. This open-book exercise cannot provide independent human validation.

In a [local contribution pilot](results/pilot10.csv), three AI contributors each recorded predictions for a different synthetic exercise before consulting the kit. All 22 labels matched. Each local proposal passed a data-only Git diff check and receipt replay. No exercise received multiple independent readings, and model contexts may share training data. This demonstrates the mechanics of contribution. Neither inter-reader agreement nor usability for external scientists has been estimated.

Human adjudication remains pending. It will use new cases chosen after the public launch, because the results for the original review packet are now public. Two reviewers should independently reconstruct endpoint, allele, build and term multiplicity from primary sources. Retain disagreements before third-party resolution. Original code showing that an inverse endpoint or a repeated term was intentional could change the interpretation. Unresolved input should remain visible when reporting both conditional accuracy and the proportion of cases receiving a decision.

A [study of lipid scores in Samoan cohorts](https://pmc.ncbi.nlm.nih.gov/articles/PMC13594622/) illustrates a further distinction. Its authors reported approximately 9% matching for PGS000889. Our paired check found 9,009 rows in both files with no structural alert. Comparing the two distributed files does not measure what a particular cohort can score. Differences between models and cohorts prevent a causal inference from this contrast.

The [proposed family study](PROTOCOL9.md) defines the sampling frame, review process, estimand and uncertainty bounds. Its [planning examples](results/planning9.csv) are synthetic. The [validation design](VALIDATION.md) and [development protocol](PROTOCOL7.md) distinguish proposed external evaluation from completed tests. The [v1.2 report](V12.md) details sequence inputs, workflow settings and transfer denominators. The [v1.1 report](V11.md) records the internal prospective lock, scoring inputs and all denominators. The [v1.0 release report](V10.md) documents the controlled runs, versions and boundary cases. The [v0.9 report](V09.md) covers the latest survey and local sequence investigation. The [v0.8 research log](V08.md) covers mapping replication, sensitivity and review materials. The [v0.7 research log](V07.md) records acquisition, denominators, timing and reproduction steps. Earlier [source reconstructions](V04.md), [calibration](V05.md) and [coordinate checks](V06.md) document how these hypotheses arose. Access to the reserved families remains closed pending a prospective protocol.
