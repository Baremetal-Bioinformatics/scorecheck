# Independent source review · Scorecheck

> **Update, 16 December 2026:** these instructions were written for a 90-case packet that won't be used, because its results are now public. New cases will be chosen after launch from scores with no results published here.

Open Review.html locally in an isolated browser profile. Use a pseudonymous reviewer ID and keep your decisions private until the coordinator collects both sets. The directory includes matched original and GRCh37 score files. The SHA256SUMS manifest identifies the snapshot. Catalog links are for provenance and may point to newer versions. Respect each file's license and do not redistribute the packet.

1. For each score, locate the original study, supplement or scoring code. Record the citation and exact table, column or code location used. Decide what higher score values mean before inspecting association signs.
2. Identify the intended model, dosage convention, counted allele, coefficient transformation, units and handling of non-additive terms. Record ambiguities explicitly.
3. Compare both input files against that specification. Reconcile row counts with model terms and unique loci. Separate duplicate terms, blanks, precision changes, unavailable positions and recoded alleles. Record row numbers and a reproducible comparison. For large files give the number examined and sampling method.
4. Save one decision with evidence per case. Use **Discrepancy** for a demonstrated mismatch and identify which two artifacts differ. Use **Intentional** or **Expected method difference** only with documentary support. Choose **Incompatible** when the comparison is inappropriate. Choose **Verified agreement** only within a stated scope. Use **Unresolved** when evidence is insufficient. Record additional open issues in the notes.
5. Export decisions as JSON before closing. Use separate files for each reviewer. No decisions are sent by this page.

Include these fields in each note.

- Source and version
- Intended endpoint and direction
- Model, counted allele and scale
- Scope examined and result
- Alternative explanations and confidence

Coordinator instructions follow. Keep the original exports. Import both into the corresponding full report only after the two reviews are complete. Ask a third reviewer to reconcile conflicts. Retain disagreements and unresolved cases. An import validates report identity, without authenticating reviewers. Do not infer prevalence from this panel.
