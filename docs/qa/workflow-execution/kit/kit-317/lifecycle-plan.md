# KIT-317 lifecycle plan

Ceiling 10.5 core-hours (raised from 6; 3.4 spent in pass 1, at most 4.5 in the repair pass) for both steps (4-core runner, wall time x 4). One attempt each; an instrument defect (no result) may be
fixed and re-run under VAL-54, a result keeps one correction.

| step | request (branch `run-tests`) | what it runs | pass rule |
|---|---|---|---|
| 1 fill | `k317-cache-fill-<head8>` | `k317-fill.R k317-fill-out` (timeout 45 min); cache miss expected, so the run saves | script exit 0; `fill.tsv` has 45 rows (41 distinct whole files incl. the ExFold table and 4 IonStar member rows; 46 manifest rows, 44 distinct SHA-256) all `ok=TRUE`; `fill-verify.tsv` all `size_ok` and `sha_ok`; `cache-summary.txt` shows blobs=44, bytes=1877289251 (measured over blob files); `input-cache.txt` shows `restore_hit=false`, `will_save=true`, `save_refused=none`; the run log shows the cache saved under the key |
| 2 restore | `k317-cache-restore-<head8>` | `k317-restore-check.R k317-restore-out` (timeout 15 min) | `input-cache.txt` shows `restore_hit=true`, `will_save=false`; `restore-check.tsv` all `ok=TRUE`: marker and manifest, every row's size and SHA-256 (46 rows), every whole file through `k317Download`, IonStar members, a damaged blob refused with no file left, an absent blob and an unknown URL refused |

Decision: both pass means the cache is usable by the 0.9.2 counted requests; either failing is reported with the table, not retried
beyond the instrument-defect rule. Reading the results: `.github/run-tests/fetch.sh <run id>` on branch `run-tests`.

Not covered by the lifecycle: wiring `k317Download()` into the 0.9.2 counted scripts (done with that re-cut harness; the hook is two
lines in `k295FetchTicket`), and sha-checking of the extracted members of cox (`valFetchInputs` does that downstream).

## Outcome

Pass 1 (2026-12-04): key `k317-inputs-v1-37534e19...`, fill run 47434122196, restore run 47440989004, both passed (superseded by the repair pass, F-01 ExFold row).

Repair pass (2026-12-04/05), package commit `90ec5d6c`: fill run 47444694900 (scripts job 43.05 min, script 1,975 s, 45/45 rows ok, saved,
`save_refused=none`); restore run 47450710368 (scripts job 11.1 min, script 36 s, `restore_hit=true`, no save, 10 of 10 checks TRUE incl. the
ExFold row, 46 of 46 rows hash). Key `k317-inputs-v1-2f90d8d25de5eadfc35009b88d1b2f39`, manifest sha256
`2f90d8d25de5eadfc35009b88d1b2f39644a5249b6b70b48ea7c7c4145196aa9`, 44 blobs, 1,877,289,251 bytes, 1.44 GiB stored. The pass-1 entry
(1.44 GiB) still exists and expires unused.
