# KIT-314 Part B: the slice 1 re-send and the three new-file runs (predictions, committed before the requests)

Cause of the re-send: runs 47334515698 and 47334511013 (head ed46ac0e) ran no tests: R/utils_omic_gui_config.R:2122 closed the wrong
bracket (`...power C0 0.003"),` for `...power C0 0.003")),`), so the library install failed on every shard on both sides. Instrument defect with
no result: VAL-54 re-send 1 of 3 for each of the two slice 1 requests. Fixed in a new commit. Before any request: `parse()` of every file of R/ and of
tests/testthat/test-kit314-*.R at the head, run locally (parse only, no package loaded): all parse, recorded here.

Head of all runs below: the commit that holds this file (it carries the fix and all three slices). Base: b89778cac9432de47788a43419720b189b60ac67.

| Request | Tests | Base-file branch (base + only these files) | Predicted base | Predicted head |
|---|---|---|---|---|
| slice 1 new file | test-kit314-batch-options.R, test-kit314-batch-declaration.R | kit-314-base-file-b2 | options: as predictions-part-b.md (the guard test passes, the rest fail by name); declaration: the IA-02 test (proteomics Batch prefill) and the IA-04 expectations fail (new function and controls absent) with the rest as in Part A | 0 failed, 0 errors; declaration file 126 passed (122 + 2 IA-02 + 2 IA-04 expectations) |
| classic new file | test-kit314-batch-classic.R | kit-314-base-file-c | 0 passed, 8 failed | 8 passed, 0 failed |
| limpa new file | test-kit314-batch-limpa.R | kit-314-base-file-l | 0 passed, 4 failed | 4 passed, 0 failed |
| transcriptomics new file | test-kit314-batch-trx.R | kit-314-base-file-t | 0 passed, 6 failed | 6 passed, 0 failed |
| slice 1 dependents | the 18 files of kit314-b1-dependents-ed46ac0e, base against head | none | as predictions-part-b.md (same, except the named enumerations and panel-text digests) | same |

The slice 1 dependents run is against the head that carries all three slices, so a difference may come from a later slice; each failing test is matched to the
slice whose code it reads (classic: DA/record/readers; limpa: carrier and dpcDE; trx: trx RUV and DA) before it is named a regression of slice 1.
Counted cost: four new-file pairs about 1 core-h each, dependents about 8; the merged dependents run (incl. test-kit129-run-path.R, kit247 timeout 90) follows later.
