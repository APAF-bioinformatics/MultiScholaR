# KIT-285: the state and the merge conditions (written while the work is in progress)

Not the final outcome (no lanes, no memory run, no comparison yet). This file holds what must be true before the port merges.

## Merge conditions
1. **fast_duckdb.** kit-285 pins a pull-request branch commit of fast_duckdb (`DESCRIPTION` Remotes and `INTERNAL_REMOTES` in `packaging/r/install-library.R`,
   the same commit). Before the port merges to MultiScholaR's staging, pull request #1 of APAF-bioinformatics/fast_duckdb must be merged to its main (the co-author's
   review) and the pin moved to that merged commit. **The evidence carries over only if the new pin's `fastduckdb/` tree equals the evidence pin's tree** (the VAL-442
   precedent): compare `git rev-parse <commit>:fastduckdb` of the two commits; a difference in `query.c`, `config.R` or `R/query.R` voids dispatches (a), (b) and (d).
   One library build on both platforms at the moved pin then confirms it (as run 46380820892 did at VAL-442). The co-author's review should start before dispatch (d).
2. **The Windows-only test entry.** `src/kit285_x87_win.c`, its registration in `src/init.c`, its `Makevars` lines and the check that depends on it (the forced 53-bit run in
   `packaging/verify/check-dia-query.R` and `check-internal.R`) are REMOVED TOGETHER in one commit before the merge to staging (decision K285I-07: the shipped package carries
   no routine that changes R's precision control on request). Dispatch (b) is the record that the guard works. Until then `tests/testthat/test-workflow-saved-installed.R`
   (which expects exactly the six routines `workflow_reclaim_pages`, `workflow_release_file_pages`, `workflow_allocator_snapshot` and the three `workflow_dia_ordered_*`) would
   find a seventh, `kit285_x87`, if it were run on Windows; the Windows job runs no testthat file, so nothing fails meanwhile. The prepared removal is
   `x87-removal.patch` in this folder (not applied).
3. **Two guarded workflow changes**, not one as the ticket ruled: `a6c398033` (Windows internal build required, DIA lanes, labels) and the memory step (opt-in input, 55-minute
   timeout, no upload). Both pass the KIT-284 runner-substitution simulation and fail all 23 tampered variants (`simulate-runner-guard*.output.txt`); the first had its
   real-runner plan run in dispatch (a) (run 46384779375); the second has it in dispatch (b).
4. Probe: removed, commit `e88da4647` (p1-record.md).

## What the new tests test (K285I-12)
`tests/testthat/test-kit285-windows-dia-gate.R`: tests 1, 2 and 5 are behaviour tests (pure functions; `native_platform` parsed from `src/build_dia_rsum.R`); tests 3 and 4 are mock
control-flow tests. On the old tree tests 1 to 4 fail because the functions `diaNativePlatform` and `diaQueryLibsFolder` are absent, test 5 fails by value (no `native_platform`
definition in the script). The per-platform manifest look-ups themselves are shown by Windows runs only (dispatch (a): admitted). No test of this ticket has been run locally.

## Stated limit of dispatch (d) (accepted by the coordinator, 2026-11-30)
The GUI-entry DIA lanes (`prot_dia`, `prot_dia_limpa`) print their record leaves (`FPRINT ... LEAF` lines) and are compared across platforms by `packaging/verify/compare-platforms.py`. The three e2e DIA
lanes (`proteomics-dia`, `proteomics-dia-limpa`, `proteomics-enrichment`) print no per-value lines (that would need a third guarded workflow change, not made): they are compared by their pass counts only.

## fast_duckdb CI
CI run 46389700860 on `d4e7c4e0` (the README commit): build and tests passed on ubuntu-24.04 and windows-2025.
