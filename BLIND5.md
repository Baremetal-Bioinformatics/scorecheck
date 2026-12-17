# Independent computational review 5

## Plan recorded before opening files

Use only the 20 designated pairs of catalog files. Check header identity, row counts, schema and parsing. Compare original scoring terms with GRCh37 by row where possible. Examine repeated identifiers and coordinates for identical, conflicting or complementary terms, nonfinite weights, and special model fields that change interpretation. Distinguish source anomalies from mapping losses and collisions. Label a pair "review" for unexplained structural or model ambiguity, "mapping" for mapping issues alone, "clear" for no detected issue. Report scope limits. No human adjudication or inference about clinical validity.

## Results

Run `python3 -B blind5.py` then `python3 -B -m unittest test_blind5` with Python 3.10+ and assertions enabled. See results/blind5.tsv for all labels and one-based logical data rows. All 20 pairs retained their source terms in order, allowing case differences and equivalent floating-point representations for weights and frequencies.

Ten pairs have structural questions in both files.

* PGS000158 has 10 of 11 declared rows. Its description specifies a product and the weight type is odds ratio over expected risk. A simple sum would require justification.
* PGS005307 has 65 vs 64 declared. PGS002284 through PGS002287 all contain the same 285 variant and allele tuples vs 286 declared. Count those four as one shared discrepancy when assessing independent evidence. Counts alone cannot identify omitted or extra variants.
* PGS000028 has 86 vs 83 declared. Source hg38 position 6:13722291 appears for rs204247 and rs2046210 with opposite effect alleles. GRCh37 assigns 6:13722523 and 6:151948366 respectively. Collapsing by source position could discard a distinct term.
* PGS005322 repeats rs3918226, allele T and weight 0.1119489, twice unchanged. Summing both doubles its contribution. Intent is unknown.
* PGS000148 lacks the effect allele at rs7229639. G is the other allele. Position alone cannot identify the intended effect allele.
* PGS005164 is valid quoted TSV with 109 terms. A newline inside the rs8176636 other allele breaks physical-line parsers and remains inside the parsed sequence. Verify before removing whitespace. Some indel positions differ by one across representations, which need not indicate an error.

Two additional review labels indicate **model compatibility only**. PGS000021 contains five HLA diplotypes and three haplotypes. PGS000814 contains six APOE diplotypes including a zero-weight reference. Their absent single-site mappings are expected. Excluding these terms changes the model. Eight pairs were clear under these checks. No mapping-only findings.

This computational pass used the paired catalog files alone. It does not establish intended models, correct reference alleles, variant identities, or human confirmation. It does not test downstream software or performance. Clear labels refer to the limited checks here, including coordinate uniqueness and presence, without reference genome validation.
