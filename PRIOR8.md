# What existing work already tests

**Question.** Where does a discrepancy between a distributed coefficient, its source table and the apparent intended dosage enter an existing quality check?

## Search and screening

On 14 December 2026 we queried [Europe PMC](https://europepmc.org/) for first publication dates from 2000 through the search date. The [literal queries and screening decisions](literature8.py) are frozen. Search A combines polygenic score terms with file, harmonization and misspecification terms in titles or abstracts. Search B uses score terms in titles plus pipeline, quality control, reporting and reproducibility terms. We retained reusable methods, infrastructure and reporting guidance relevant to producing, checking or documenting scores. We excluded standalone training, confounding and clinical association applications. We linked apparent preprint and article versions by title and topic, preferring the article.

A returned 7 records and B returned 16. Two accessions occurred in both sets. The [screening log](results/prior8.csv) records 21 accessions, 5 provisional version links, 3 exclusions and 13 retained records. Retained records include preprints and commentary. The DOI and accession identify each record even if the index changes. Supplemental documentation below was located separately and is outside these counts.

## What to compare in a replication

| Existing evidence | Overlap | Test that would distinguish an additional contribution |
|---|---|---|
| [Catalog](https://doi.org/10.1038/s41588-021-00783-5), [file formats](https://www.pgscatalog.org/downloads/) and [quincunx](https://doi.org/10.1093/bioinformatics/btab522) | Metadata, harmonization and file access | Insert a shared omission in two versions. Compare what metadata reconciliation and a primary source reconstruction each recover. |
| [pgsc_calc](https://github.com/PGScatalog/pgsc_calc/blob/main/README.md) and [whole-catalog scoring preprint](https://doi.org/10.64898/2026.09.28.755102) | Matching variants and testing numerical agreement between implementations | Freeze a source-supported discrepancy in both inputs. Evaluate scoring parity separately from detection of the shared discrepancy. |
| [Privé et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC9465343/), [PGSXplorer](https://doi.org/10.7717/peerj.18973) and [STREAM-PRS](https://doi.org/10.1186/s13073-025-01539-0) | Summary statistic misspecification, genotype QC and model construction | Compare checks using identical association evidence, explicitly measuring abstentions when marginal effects cannot identify a joint model. |
| [Reporting standards](https://doi.org/10.1038/s41586-021-03243-6) and [application to cardiovascular disease](https://doi.org/10.1007/s11883-023-01104-3) | Documentation of model inputs and evaluation | Ask whether two independent readers recover the same counted allele, endpoint and term multiplicity from the reported information. |

The candidate contribution is a traceable comparison across these stages, with unresolved cases retained. These contrasts are proposed tests. We have no head-to-head superiority result. A successful implementation replay can reproduce an ambiguous specification.

## Limits before publication

This is a focused, single-pass computational screen of titles and available abstracts plus selected source checks. Phrasing, indexing and date limits can omit relevant tools. We have not independently double-screened, verified all version links or completed a systematic full-text review. Check for updates to the [Catalog functionality preprint](https://pubmed.ncbi.nlm.nih.gov/38853961/) when refreshing the screen. Before claiming novelty, expand to software registries, citation chaining and additional databases, archive versions and run competing tools on identical blinded fixtures. Record which discrepancies each tool is designed to detect before examining results.
