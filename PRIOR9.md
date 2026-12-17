# Prior art update and proposed comparisons

On 14 December 2026 we extended the [initial screen](PRIOR8.md) with a [third Europe PMC query](literature9.py) for analytic validity, matching, strand, allele alignment, scoring files and genome build. The extension was motivated by gaps in the initial terms. It returned 11 records. Four were already present. Of seven additions, three were retained, two linked to apparent journal versions and two excluded as general application reviews. The [combined log](results/prior9.csv) contains 28 distinct accessions from 34 hits, with 16 retained, seven version links and five exclusions. This remains a targeted computational screen with selective full-text checks. It is neither a comprehensive systematic review nor evidence of priority.

## Closest overlaps

**Harmonization and transferability.** A [Samoan lipid study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13594622/) reports approximately 9% matching for PGS000889 and 99.6–99.7% for PGS000888. In our [file comparison](results/files.csv), both representations of PGS000889 contain 9,009 rows and pass the structural checks. Both observations can hold because one comparison concerns two files and the other concerns a target dataset. The contrast cannot isolate the effect of harmonization from different weights, model construction or population differences. We have no access to those individual-level data.

**Technical reproducibility.** The [analytic validity study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13238075/) examines repeated genotyping, weight-dependent missingness, a quality statistic and weight adjustment. This overlaps with our variance-based sensitivity analysis. Our example instead holds the synthetic genotypes fixed within each comparison and varies the treatment of a repeated term. Neither a variance statistic nor the agreement of two implementations establishes that an input term was intended.

**Provenance.** The [OMOP integration study](https://doi.org/10.3389/fdgth.2026.2007409) addresses representation of computed scores and their metadata. Scorecheck's evidence unit is the upstream artifact, source, transformation and disputed rule. Downstream systems need enough version information to trace an affected calculation. No clinical integration was tested here.

## Prospective comparisons

The [Catalog calculator report](https://pgsc-calc.readthedocs.io/en/latest/explanation/output.html) already summarizes matching and exclusions. A future paired comparison should preserve its native reasons, overlap thresholds and software version, then compare them with source-level flags on identical fixtures. Separate four endpoints before running any tools.

| Perturbation | Relevant question | Independent evidence |
|---|---|---|
| Shared omission from both distributed versions | Does a count or source check detect it? | Locked original term list |
| Correct file, missing target markers | Does the workflow describe lost coverage? | Target matching log and known marker masks |
| Repeated term in both files and primary table | How does each implementation count it? | Original scoring code, if accessible |
| Conflicting identifier and repeat-length allele | Do position and identifier joins yield different results? | Reference sequence and versioned genotype representation |

Record out-of-scope results separately. Report agreement, workload and abstentions by model family. These comparisons have not been performed against other software. Expanded searches, independent double screening and archived implementation comparisons are needed before a novelty claim.
