# Installed-application test (test tooling; the application is not changed)

The workflow `installed-app-test.yml` builds the desktop application as `distributable.yml` does, installs it on the same
runner and drives it from outside (mouse, keys, the page's debugging port) with the synthetic files under `tests/testdata`.
Nothing built is uploaded or cached: only screenshots, text logs and small synthetic tables (`guard.py` checks each upload).

- To test another commit: merge it into this branch and push a change of `run.txt` (any text) without `[skip ci]`.
- `queue.json`: for each system and job, the rounds of scenarios (`inst.js <scenario>`). A job runs round 1 and then waits
  up to 60 minutes for each later round in the branch, so that a repaired driver does not need a new build. A round `"end"`
  ends the job; for an unattended run write every round followed by `"end"`.
- Each scenario writes `checks.tsv` (check, ok, detail) beside its log.

## The standard list

`queue.json` on this branch is the unattended list for the final test: every job runs its rounds and ends by itself (seven rounds
are the most a job can have, 88 minutes the most for one scenario, 358 minutes for a job). It is long: 9 jobs on Linux and 12 on
Windows, each with its own build. For a smaller test keep only the jobs that are needed.

- Not yet run on any build when this was written (28 December 2026): `t-<route>` (comparisons changed after an analysis) for the
  routes in the list, and the small-screen journeys of DIA, limpa and LFQ. A first failure there can be a fault of the driver.
- `ph-<route>` (Windows): page heap for every R program. It counts only when page heap was active, one engine lived from start to
  end, the journey reached the report and, for proteins, the heat map was drawn twice with the Save window open.
- `fd-<route>`: on Windows no channel of an R program may be a pipe. On Linux the engine's output is a pipe by design and is only
  written down.
- Crash dumps stay on the runner: the text of the debugger is kept, the dump is deleted.
- A check with `-` was not decided; a `NO` can come from the driver, so read the log and the picture before calling it a fault.
