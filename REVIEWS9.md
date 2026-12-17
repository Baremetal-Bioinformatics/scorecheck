# Independent AI reviews of the v0.9 candidate

Three AI reviewers worked separately with fresh contexts and different briefs after the 40-pair run finished. They reviewed the same candidate, then checked revisions to their findings. This report summarizes their feedback and the subsequent changes. Their work does not constitute external peer review, independent human source adjudication or a rerun of the entire Catalog. The models may share blind spots. No reviewer contacted contributors or opened a PR.

## Methods

The reviewer reconciled the published counts and flagged an important ambiguity in the proposed validation study. The historical panel driver only accepts GRCh37 declarations. A separate local checker already supported both builds. The protocol now names the symmetric checker, defines uniqueness by rsID, and tests agreement and conflict in both directions. This leaves the original development results unchanged.

The study estimator now verifies the draw against the frozen family frame and seed, rejects omitted strata and reports adjudicability, sample bounds and a population confidence envelope separately. The reviewer reproduced the 48/48/24 example. The paper qualifies the LDL evidence, reports the 20 informative shifted anchors and corrects the figure numbering. Follow-up feedback prompted explicit abstentions and tests for CSV and compressed-stream errors.

**Assessment.** Suitable for further methods review as an exploratory draft. Registration, independent ground truth and an eligible unseen family frame remain outstanding.

## Software

The reviewer reproduced a failure in the isolated maintainer CLI. It could not import its sibling validator. The CLI now loads the trusted module by its resolved path. An end-to-end regression creates a temporary Git proposal, validates the receipt and replays it with the recorded digest. Testing across Python 3.11 and 3.15 also exposed an argument-order difference, addressed by allowing intermixed options.

The reviewer identified stale output after an empty position comparison and a browser rounding discrepancy for a fractional coordinate. The recheck now replaces stale results with a header-only file, and the browser compares decimal strings before any floating-point conversion. Browser fixtures include a near-integer fractional value and a trailing decimal point. The reviewer verified the original fixes and the published evidence totals without rerunning the large downloads.

**Assessment.** The original release blocker was reproduced and resolved. Local audit history still requires separate protection of the recorded tip.

## Contributor experience

The reviewer obtained the single-case input for alleles-01, preserved predictions before consulting the baseline, agreed with four of four labels and validated an agent-assisted draft offline. This is a workflow exercise on selected examples.

The browser previously cited all rows in a draft. Reviewers now select supporting rows and can recover their first comparison labels after editing. The manifest specifies the extraction directory and shows how to write a new finding template. The reviewer checked the changes and hashes from source. Separate Chrome tests exercised browser behavior, including ZIP and case downloads, a deliberate disagreement, evidence selection and first-pass export.

**Assessment.** Ready for private practice. A human contributor pilot and review of distribution terms remain open before a public launch.
