# KIT-285 memory step re-send (run 46402861655 read): predictions, written before the dispatch

Dispatch: `gh workflow run distributable.yml --ref kit-285 -f stage=library -f platform=windows -f k285_memory=true`; the parse gate is clean. The only change is the in-run sum() check (observed values only; `memory-record.md`) and its carry into the run table.
Predictions: the instrument checks PASS again; every run completes as before with the same page hashes and the same peaks within run-to-run spread (S5 1.1 to 1.3 GiB above baseline, D5 about 1.0, D4 0.7, F5 about 0.18); `tmp_left` 0; and the in-run check prints
"200 groups of the first run recomputed with sum(): 0 raw and 0 normalised mismatches" for S1, S3, S5, D4 and D5. Any non-zero count with the corrected check is a RESULT: stop. Cost: Windows about 38 job-minutes = 2.5 core-hours (ceiling 4.5).
