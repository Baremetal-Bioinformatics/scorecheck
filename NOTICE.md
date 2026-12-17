# Third-party data

The [MIT license](LICENSE) covers the code and documentation written for this project. It does not cover data from other people, and it gives you no rights to that data.

## Where the data comes from

- Scoring files and metadata from the [PGS Catalog](https://www.pgscatalog.org/about/). Use is subject to the [EMBL-EBI terms](https://www.ebi.ac.uk/about/terms-of-use) and any license the score's authors set. Some scores are more restrictive. PGS000825, for example, is CC BY-NC-ND 4.0. Check the license on each score's Catalog page.
- Association results from the [GLGC](https://csg.sph.umich.edu/abecasis/public/lipids2013/) and the [GWAS Catalog](https://www.ebi.ac.uk/gwas/).
- Reference sequence, chain files and variant records from [UCSC](https://genome.ucsc.edu/), [NCBI dbSNP](https://www.ncbi.nlm.nih.gov/snp/) and [Ensembl](https://www.ensembl.org/).
- Supplementary tables from the papers cited in the [white paper](WHITEPAPER.md) and research logs.

Please cite the original authors when you use their scores or data.

## What this repository includes

We don't redistribute scoring files or association datasets. The scripts download them from the original source and check their hashes.

The tables in `results/` contain our own measurements: counts, hashes, comparisons and outcomes. Some also list the variant identifiers, positions or alleles needed to point to a specific observation, and a few quote individual source values. The `alleles-01` case in the review kit includes four variants from [Tian et al. (2024)](https://doi.org/10.1186/s13073-024-01355-y), used under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and reformatted.

The score lookup in `site/scores/data/` also includes descriptions of each score from the [PGS Catalog](https://www.pgscatalog.org/), as released on 24 November 2026: traits, papers, methods, ancestry and license terms. If you use it, please cite the Catalog ([Lambert et al., 2024](https://doi.org/10.1038/s41588-024-01937-x)) and the paper behind each score.

An early pilot archive, `Scorecheck-kit.zip`, held extracts from 256 scores and is not distributed. Scripts that replay the pilot look for it at `cache/Scorecheck-kit.zip`, and the tests that need it are skipped when it is absent. Current tools do not use it.

## No endorsement or warranty

The PGS Catalog, the data providers and the score authors have not reviewed or endorsed this project. Some scores are named as examples and others because a check raised a question. Neither is a judgment of the score, the study or its authors. If you think we have something wrong, please [tell us](CONTRIBUTING.md#comment-on-a-result).

This is research software, provided as is. Do not use it for diagnosis, treatment or any other clinical decision.
