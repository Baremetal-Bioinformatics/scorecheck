# Reviewer submissions

Submit one validated JSON file per draft PR. Start with [the kit](../site/kit/README.md). Use a fresh filename that describes the case. Keep the benchmark revision and original evidence intact. A contribution can disagree with a reference decision. New cases and changes to evaluation logic require separate review.

Maintainers should use a trusted checkout of the target branch. Inspect submitted JSON as untrusted data. Reject links, oversized files, code, binaries and unexpected changes. Run the validator with the case ID and path to the proposed finding. Keep a record of the independent decision and escalate unresolved conflicts. Never automatically apply an edit to score files.

From the clean trusted base checkout with the proposed commit already fetched, run `python3 -I check_pr8.py FULL_HEAD_SHA`. This inspects the proposed diff since the merge base and reads a single new regular blob directly. Use a lowercase filename with letters, digits, hyphens or underscores, up to 80 characters before .json. Record the verified head SHA. Check the discussion and final diff again before merge. This check cannot establish reviewer independence, detect all private information in prose or verify the scientific claims.

## Maintainer lifecycle for v0.9

Use the same trusted base checkout and a locally fetched proposal throughout the review. Record the base and head commit IDs. Keep sensitive information out of the rationale. The following examples use synthetic rationales.

```sh
python3 -I history9.py FULL_HEAD_SHA received --reason "Recorded a synthetic demonstration."
python3 -I history9.py FULL_HEAD_SHA needs-evidence --reason "The source table version remains unclear."
python3 -I history9.py FULL_HEAD_SHA unresolved --reason "The source version could not be determined."
python3 -I history9.py FULL_HEAD_SHA --base ORIGINAL_BASE_SHA --expected-tip SAVED_SHA256
```

Each invocation rechecks the proposed blob against the local trusted kit. The head, base, benchmark digest and finding digest identify the review. Use the original base and compatible kit after a merge. A revised PR head starts a separate record. One maintainer at a time should append events. Save the returned tip digest separately to detect deletion or rewriting. The ignored cache is local working history. It cannot authenticate reviewers, establish scientific truth or serve as durable shared storage.

From received, choose needs-evidence or a disposition of supported, not-supported or unresolved. Each disposition requires an explicit reopened event before reassessment. A supported finding remains a finding only. Any proposed change to a score or rule requires a separate process.
