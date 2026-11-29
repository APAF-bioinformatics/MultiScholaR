# Merge train 39 of 2026-11-30: KIT-228 (a Summary Save that does not publish a new integration input removes the earlier one)

**Not stacked.** Branched from `origin/v0.9-staging` at `94ee2aef2dfdf4901ebde522b219c9ea4311ceb5` (VAL-404). Branch `merge-train-20261130a`, worktree `/home/doktersmol/Projects/APAF/MultiScholaR-train39`.

## Run

**Run id 46322355570** (`run-tests train39-58abe59a`), request `.github/run-tests/requests/train39-58abe59a.json` on `run-tests` (commit 2d3a757df). Package commit (head, bound by the run): `58abe59a516fd7fa875c8edf55fc3d20477b39ab`; base `94ee2aef2dfdf4901ebde522b219c9ea4311ceb5`.
55 files (the 54 of KIT-228's D2 comparison, plus `test-kit219-enrichment-files-current.R`), 4 shards per side, `check` true on both sides, `blas` reference, env `MULTISCHOLAR_TRX_MANIFEST_NOTE=1`, per-file timeouts 120 min for `test-kit247-design-resave.R` and the four GUI-entry files (45 min otherwise; `test-kit266-limpa-combined-qc-figure.R` and `test-prot-norm-core.R` are not in scope).
Files are dealt by position; the order puts `test-kit247-design-resave.R` (about 69 min) alone with 12 short files in shard 4 and balances the other three shards at about 59 test minutes.
**Plan and ceiling:** ceiling 45 core-hours (675 job-minutes; core-hours = job-minutes x 4 / 60). Expected about 600 job-minutes (about 40 core-hours): 2 x (247 test + 4 x 10 setup) = about 574, checks about 23, plan and results about 2.

Predictions (`merge-train-20261130a-predictions.tsv`, committed at 58abe59a before the request): every file the same as its latest staging record (train 38 for the files it ran, train 37 otherwise; equal to KIT-228's D2 base for all 53 files); `test-kit228-integration-input-refused-save.R` only-on-head 179/0/0/0; `test-kit219-enrichment-files-current.R` 157/0; R CMD check identical on both sides (0 ERROR, 3 WARNING, 3 NOTE, 6 findings).
