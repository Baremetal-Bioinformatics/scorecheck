# Scorecheck

Scorecheck helps you check a polygenic score file before you use it. It looks at whether the weights point the expected way, whether the positions match the stated genome build, and whether rows are missing or repeated.

A polygenic score file lists genetic variants, an allele to count at each one, and a weight. Scorecheck compares those details with the file's own labels and with a reference you choose, then shows you anything that doesn't line up.

> **Status: beta, open for validation.** The checks and results have not been peer reviewed or independently confirmed. A flag is a prompt to look closer, not a verdict on the score or the people who made it. A file with no flags can still have problems the checks don't cover. Not for clinical use.

## Try it

You need Python 3.11 or newer. There is nothing to install.

Check which genome build a public score uses:

```sh
git clone https://github.com/Baremetal-Bioinformatics/scorecheck.git
cd scorecheck
mkdir -p cache
for build in 37 38; do
  curl -f -o cache/PGS000718.$build.gz \
    https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS000718/ScoringFiles/Harmonized/PGS000718_hmPOS_GRCh$build.txt.gz
done
python3 buildcheck.py cache/PGS000718.37.gz cache/PGS000718.38.gz
```

The output includes `"declared_build": "GRCh37"`, `"call": "GRCh37"` and `"predominant_build_conflict": false`, so the positions match the stated build.

Check the direction of a score against a reference study, using the synthetic example:

```sh
python3 prsqc.py examples/score.tsv examples/reference.tsv Demo GRCh37 \
  --direction higher --policy primary > cache/demo.json
python3 build.py reports cache/demo.json
```

Open `Scorecheck.html` to browse the result. This example is reversed on purpose, so it is marked for review.

To check your own score you need a table of association results in the format of [examples/reference.tsv](examples/reference.tsv). The [usage guide](USAGE.md) covers input rules, matching policies and the review workbench.

## What we've tested so far

- **Public score files.** We compared the original and harmonized files for 2,118 scores in the [PGS Catalog](https://www.pgscatalog.org/). Most passed, and 33 needed review for row counts, repeated rows, formatting or numeric precision. We chose the scores deliberately, so these counts are not an error rate for the Catalog.
- **Known genome builds.** We set the positions in 20 scores to a known build. The check gave the expected answer for 8 and no answer for the other 12, which have no variant IDs to look up. See the [coverage test](V11.md).
- **Scoring tools.** In tests with made-up data, PLINK, PRSice and pgsc_calc ran reversed weights without an error. They calculate the score they are given, so direction needs a separate check. See the [scoring comparison](V10.md).

Some checks raised questions about individual scores. In five lipid scores from two studies, the weights point the opposite way to a large reference study, although the files match the papers' own tables. In two LDL scores, the positions match a different genome build from the one stated. We don't know the reason in either case, and the original scoring code could change how we read them. The [white paper](WHITEPAPER.md) sets out the evidence, other possible explanations and the limits of each check.

You can [look up any score](https://scorecheck.baremetalbio.dev/scores/) to see where it came from and what we checked in its file.

## Help validate it

AI agents did much of the analysis, coding and review so far. We need people to test the checks independently, and a result that shows a check doesn't work is as useful as one that shows it does. You can:

- run Scorecheck on a score you know well and tell us whether the result makes sense
- look at the evidence for a score or study you know, and tell us what we missed
- work through the [practice cases](site/kit/README.md)

The [contributing guide](CONTRIBUTING.md) explains how. The [validation plan](VALIDATION.md) describes the independent study we think is still needed.

## What's in here

| Path | Contents |
|---|---|
| [prsqc.py](prsqc.py), [buildcheck.py](buildcheck.py) | The direction and genome build checks |
| [USAGE.md](USAGE.md) | Detailed instructions |
| [WHITEPAPER.md](WHITEPAPER.md) | Methods, results and limitations |
| [results/](results) | Result tables behind the findings |
| [site/](site) | Public web page, the score lookup, and an offline review kit with seven practice cases for people and AI agents |
| [findings/](findings) | Where reviewed findings are submitted |
| `V04.md` to `V12.md` | Research log for each version, with steps to reproduce it |
| `PROTOCOL*.md`, [VALIDATION.md](VALIDATION.md) | Study designs, including the independent validation still to be done |

Most other scripts at the top level are numbered by the version they belong to. They are kept as a record of the research and often need large downloads.

## Research log

| Version | Topic |
|---|---|
| [1.2](V12.md) | Comparison with the pgsc_calc workflow, and build checks without variant IDs |
| [1.1](V11.md) | Coverage test with a design fixed in advance, and comparison with PRSice |
| [1.0](V10.md) | Decision rules frozen, and comparison with PLINK |
| [0.9](V09.md) | Survey reaches 252 million rows, and conflicting variant IDs |
| [0.8](V08.md) | Second source for position checks, and effects on ranking |
| [0.7](V07.md) | Genome build inference, and simulated effects on scores |
| [0.6](V06.md) | Large files, coordinate checks and source tables |
| [0.5](V05.md) | Survey of 2,006 scores, [lipid follow-up](LIPID5.md) and [calibration](CALIBRATION.md) |
| [0.4](V04.md) | Tracing the five lipid scores to their source tables |
| [0.3](FILES.md) | First paired file audit, with notes on [intent](INTENT.md), [partial reversals](PARTIAL.md) and [coordinates](COORDINATES.md) |
| [0.2](STUDY.md) | Initial study design |

This repository's history starts with the public release. The logs and [results/rules10.csv](results/rules10.csv) mention a few earlier commit IDs from private development, which can't be opened here.

The numbers mark research milestones. 1.0 means the decision rules were frozen, not that the science has been validated.

## License

The code and documentation are under the [MIT license](LICENSE). Polygenic scores, association results and published supplements belong to their authors and keep their own terms. See [NOTICE.md](NOTICE.md).
