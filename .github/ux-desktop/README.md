# Installed-application test (test tooling; the application is not changed)

The workflow `installed-app-test.yml` builds the desktop application as `distributable.yml` does, installs it on the same
runner and drives it from outside (mouse, keys, the page's debugging port) with the synthetic files under `tests/testdata`.
Nothing built is uploaded or cached: only screenshots, text logs and small synthetic tables (`guard.py` checks each upload).

- To test another commit: merge it into this branch and push a change of `run.txt` (any text) without `[skip ci]`.
- `queue.json`: for each system and job, the rounds of scenarios (`inst.js <scenario>`). A job runs round 1 and then waits
  up to 60 minutes for each later round in the branch, so that a repaired driver does not need a new build. A round `"end"`
  ends the job; for an unattended run write every round followed by `"end"`.
- Each scenario writes `checks.tsv` (check, ok, detail) beside its log.
