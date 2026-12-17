# Contributing

Thanks for helping. Scorecheck is in beta, and the most useful thing you can bring is an independent test of whether its checks work.

## Test a check

Run Scorecheck on a score you know well, then open an issue with:

- the score ID, its source and the version you used
- the command you ran and the result
- what you expected, and why

Tell us about results that look right, results that don't, and times when the check gave no answer. All three help us learn where it works. Only use public score files.

## Comment on a result

If you know a score or study we discuss, open an issue with:

- the score ID and the statement you are commenting on
- what you think we should change or add
- a public source, such as a paper, table, version or scoring code

There is often a good reason for a difference, and learning about it improves the tool. We especially welcome comments from the people who made the scores.

## Review a practice case

The [review kit](site/kit/README.md) has seven small cases that run offline. To submit a finding:

1. Label the rows yourself before looking at the reference answers.
2. Prepare and check your finding with the kit.
3. Open a draft pull request that adds one JSON file under `findings/`, using the [finding template](.github/PULL_REQUEST_TEMPLATE/finding.md).

You can disagree with the reference answer. Explain why and cite your evidence. Maintainers follow the [review procedure](findings/README.md).

## Change the code

You need Python 3.11 or newer. From the repository root:

```sh
python3 -m unittest
ruff check .
```

GitHub runs both on every pull request. Most tests use only the standard library. Tests that need NumPy or large local downloads are skipped when those are missing, so note any skips in your pull request. Reproducing older analyses may also need pandas or python-docx. The research log for each version lists what it used.

Keep each pull request to one change, add a test for any new behavior, and open an issue first if you want to change a decision rule.

### Files that must not change

- **Frozen rules.** [results/rules10.csv](results/rules10.csv) records hashes of the 1.0 decision logic, including `prsqc.py`, `buildcheck.py` and `matching.py`. The tests fail if any of them change, even in formatting. A new rule needs a new version and manifest, with a comparison of the decisions that changed.
- **The released review kit.** [site/manifest.json](site/manifest.json) lists the hash of each kit file. Changes need a new version in `portal8.py`. Leave the 1.0 archive as it is. You can edit the web pages freely: [site/index.html](site/index.html) by hand, and the practice page through `portal8.html`, followed by `python3 portal8.py`.
- **The score lookup data.** `python3 lookup.py` builds `site/scores/data/` from the tables in `results/`. Edit those tables or the script, not the output. The script explains which Catalog files it needs.
- **Past protocols and results.** Add a dated correction instead of rewriting them.

## Data rules

- Never commit genomes, participant data, clinical information, unpublished data or credentials.
- Don't commit scoring files, association datasets or supplementary tables. Add a script that downloads them and checks the hash. Keep downloads in `cache/`, which Git ignores.
- Respect the license on each score. See [NOTICE.md](NOTICE.md).

## Writing about results

Describe what you observed and keep it separate from what might explain it. Say how many scores or variants you checked and how many could not be assessed. Keep the tone neutral: describe files, not people, and don't assign blame. Don't call a score wrong, or suggest corrected weights, without confirmation from the source.

## AI assistance

AI-assisted work is welcome. Say so in your pull request, check the output yourself, and don't present it as independent human review. For findings, choose `agent-assisted` as the method.

## License

By contributing, you agree that your work is released under the [MIT license](LICENSE).
