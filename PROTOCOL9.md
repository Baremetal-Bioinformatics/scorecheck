# Independent study of predominant assembly conflicts

**Draft for registration before new families are opened.** The calculations in this document are planning examples. No prospective validation data have been analyzed. The website, existing panel, blinded computational exercises and AI reviews of this release are development activities.

## Question and estimand

Among previously unseen model families with a predominant-build alert, what fraction have independent evidence that the distributed source build is wrong? The primary unit is one representative score per connected family. Agreement on this endpoint cannot establish allele identity, intended dosage, predictive validity or harm. Estimate the conditional confirmation fraction and show how unresolved families change its interpretation. The primary null comparator for a later paired study is the alert rate from checking for a simple majority of discordant declared coordinates alone. No hypothesis test or superiority claim is planned in this estimation study.

## Before sampling

1. Freeze the Catalog release, exact file hashes, all software versions, reference releases, exclusion log and source retrieval date. Use additive scores with an explicit GRCh37 or GRCh38 declaration and two available harmonizations. Report missing inputs, unsupported models and missing declarations before forming the frame.
2. Join models from the same publication or declared derivation, shared published model or identical normalized weight vector. Two curators must review ambiguous relationships before screening. Exclude the full connected component of every development example, training score and practice case. Record residual overlap risk. The existing reserve alone does not establish eligibility.
3. Choose the lexicographically first eligible accession per family before examining outcomes. This is a family-representative estimand. It cannot estimate the fraction of defective files or the chance that any member of a family is affected.
4. Freeze the frame digest and obtain an independently chosen seed after freezing. Run [validation9.screen](validation9.py) on each representative. It uses [buildcheck.inspect](buildcheck.py), which accepts either declared assembly, and abstains on mismatched accessions or header counts. The GRCh37-only development panel driver is excluded. Require at least 20 distinct eligible source rsIDs, each appearing once, with stable Ensembl identifiers and autosomal positions with distinct build coordinates and 90% agreement, including neither-build votes in the denominator. Scores favoring the opposite declared build enter the alert stratum. Scores supporting their declaration enter the negative stratum. All insufficient, inconsistent or unresolved inputs after selection enter the abstention stratum. No threshold changes or substitution of the alternative reference check.

## Sampling and review

Draw up to 120 alert families, 60 negative families and 60 abstaining families without replacement. Take a census within smaller strata. The proposed cap is 240 families, 480 initial readings and at most 240 third readings. Availability of independent reviewers and resources must be established before registration. Do not silently reduce the sample or replace inaccessible sources. The [sampling implementation](validation9.py) orders opaque family identifiers by a seeded hash within stratum. Record the seed, frame, draw size and stratum population separately from blinded material.

Two qualified readers independently evaluate the submitted file, author specification, original code or versioned source data where available, and mapping evidence from a route independent of Catalog harmonization. Hide detector output, adjudications, candidate substitutions, stratum and selection rationale. Record conflicts of interest and any prior familiarity. Preserve signed decisions and citations before reconciliation. A third reader adjudicates disagreements using the same materials. If evidence remains insufficient, keep the unresolved label. Do not infer provenance from the screening vote itself.

- **Conflict** requires evidence that the underlying positions used the other build despite a declared build, with direct author or implementation evidence and an independently mapped marker check.
- **Agreement** requires equivalent support for the declared build.
- **Mixed** requires positive evidence of both systems in one score. Neither isolated outliers nor a few alternative-position matches suffice.
- **Incompatible** denotes a source or model outside the scope discovered during review.
- **Unresolved** includes inaccessible primary evidence, ambiguity and irreconcilable evidence.

Record the independent label pair for every case, raw agreement and the complete confusion table. The adjudicated label is the endpoint. Source exhaustion occurs after both reviewers document searches of the original paper, supplements and linked code or archived materials. No direct contact without authorization.

## Analysis and stopping

Within alerts, let C be confirmed conflicts, A confirmed agreements and U all other outcomes, with n = C + A + U. Report C/(C + A) when defined, adjudicability (C + A)/n, and bounds C/n through (C + U)/n. Under simple random sampling within a stratum the inverse inclusion weights cancel in each ratio. No pooled estimate across strata is primary. Show separate flows for negatives and abstentions, including verified missed conflicts. Suppress undefined estimates for empty strata. Do not estimate sensitivity from alerts alone.

For the full alert population invert the hypergeometric distribution, taking the lower 95% limit for C and upper 95% limit for C + U. This conservative envelope covers both sampling uncertainty and worst-case unknown outcomes. It is distinct from the conditional estimate among adjudicable cases. Report counts alongside intervals. [Planning scenarios](results/planning9.csv) illustrate the cost of unresolved evidence. In a frame of 1,000 alerts with 120 sampled, 60 confirmations and 60 agreements give an envelope of 41.3–58.7%. With 48 confirmations, 48 agreements and 24 unknowns the conditional estimate stays at 50% but the envelope widens to 31.7–68.3%.

Stop after the fixed draw and documented source exhaustion. Report deviations and failures without replacing records. Retuning requires another untouched family frame. Separate authorization and validation are needed for scoring in individuals.
