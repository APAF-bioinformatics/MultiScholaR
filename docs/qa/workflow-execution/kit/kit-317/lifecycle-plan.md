# KIT-317 lifecycle plan

Ceiling 6 core-hours for both steps (4-core runner, wall time x 4). One attempt each; an instrument defect (no result) may be
fixed and re-run under VAL-54, a result keeps one correction.

| step | request (branch `run-tests`) | what it runs | pass rule |
|---|---|---|---|
| 1 fill | `k317-cache-fill-<head8>` | `k317-fill.R k317-fill-out` (timeout 45 min); cache miss expected, so the run saves | script exit 0; `fill.tsv` has 43 distinct rows (45 manifest rows) all `ok=TRUE`; `fill-verify.tsv` all `size_ok` and `sha_ok`; `cache-summary.txt` shows blobs=43, bytes=1877285165; `input-cache.txt` shows `restore_hit=false`, `will_save=true`; the run log shows the cache saved under the key |
| 2 restore | `k317-cache-restore-<head8>` | `k317-restore-check.R k317-restore-out` (timeout 15 min) | `input-cache.txt` shows `restore_hit=true`, `will_save=false`; `restore-check.tsv` all `ok=TRUE`: marker and manifest, every row's size and SHA-256 (45 rows), every whole file through `k317Download`, IonStar members, a damaged blob refused with no file left, an absent blob and an unknown URL refused |

Decision: both pass means the cache is usable by the 0.9.2 counted requests; either failing is reported with the table, not retried
beyond the instrument-defect rule. Reading the results: `.github/run-tests/fetch.sh <run id>` on branch `run-tests`.

Not covered by the lifecycle: wiring `k317Download()` into the 0.9.2 counted scripts (done with that re-cut harness; the hook is two
lines in `k295FetchTicket`), and sha-checking of the extracted members of cox (`valFetchInputs` does that downstream).
