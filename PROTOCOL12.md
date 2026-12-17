# Sequence compatibility pilot

Lock the coordinate rule before scoring. Use the 20 exposed v1.1 accessions
and pinned UCSC hg19/hg38 chromosomes 20–22. No reserve. This is a
retrospective pilot on a narrow region with known previous abstentions.

For each distinct source coordinate with exactly one row and two different
forward A/C/G/T alleles, inspect the base at that same one-based location
on both references. Exclude unavailable or ambiguous reference bases.
Vote for a build only when its base alone occurs in the allele pair.
Require at least 20 exclusive votes, at least 90% of votes on one side
and at least 95% compatibility with that reference across callable rows
(including ties and neither). Otherwise abstain. Do not use IDs or
harmonized coordinates for natural calls. Compare with declarations as
descriptive concordance only. Never overwrite a source or override an
identifier-based result.

For controlled checks reuse v1.1 eligible anchors with reciprocal projection,
retaining unchanged forward reference bases across the projected pair.
Pair that base with a deterministic alternative selected by hash independently
of off-build matches. Test pure 37, pure 38, hash-mixed, plus-one shifted
37 and sparse (first 19). Expect recovery in pure conditions and abstention
in controls. Evaluate each score once per condition, retain abstentions and
separate the 12 without source IDs. Constructing alleles from the reference
favors recovery. This tests implementation and specificity under limited
perturbations, not accuracy in independently labelled studies.

Separately summarize nonempty and numeric rsID row counts by observed file
size and recorded weight class for all 2,118 previously paired originals.
Fewer than 20 numeric rows precludes 20 unique informative votes. This is
a lower bound on abstention, not the actual two-build decision rate.
