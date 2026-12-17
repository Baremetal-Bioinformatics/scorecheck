# Prospective coordinate challenge · internal lock

Before acquiring the challenge pairs, freeze frame11.py and results/frame11.csv.
Test whether the 1.0 screen detects wrong declarations on new accessions from
already exposed publications. This is a development experiment. It cannot
substitute for PROTOCOL9.md or estimate natural error rates.

Take the smallest eligible score per represented publication (ID breaks ties).
Use both harmonizations from the PGS Catalog. Verify accession, publication,
build labels, aligned source fields and declared row count. Retain acquisition
or integrity failures separately in all planned denominators. No replacement.

Keep row multiplicity, source rsID (empty if absent) and both harmonized
mapping fields. Replace source coordinates in both files with either the
GRCh37 harmonized autosomal position or its unique same-chromosome,
different hg19-to-hg38 projection using the pinned chains8 forward chain.
Blank both alternatives for ineligible anchors. Never select on agreement
with the GRCh38 harmonization. Cross both position sets with both build
declarations. For each direction report correct, wrong, abstain and failed
out of all planned scores. Expect alerts on discordance and negatives on
concordance. Report conditional correctness only alongside coverage.
GRCh37 reuses a checker input, so recovery is partly mechanical.

Two secondary controls declared GRCh37 use the first 19 eligible GRCh37
anchors only (expect abstention), or assign GRCh37 and projected GRCh38
by the low bit of the first SHA256 byte of the source rsID (even selects
37, expect mostly abstentions). Report all exceptions. Cells within scores
are paired. No pooled inference, rule tuning, or claims about author intent.
Treat every selected accession as exposed for future study design.
