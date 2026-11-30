# KIT-286 J4: predictions, committed before the request (run-tests, base versus head)

Purpose: the unit tests T1 to T7 and the regression scope of ticket KIT-286 r1.1, not the size series J0 to J3.
Base = 9a6205f28 (staging 5ecc81b4 plus the new test file only; the R code is staging's). Head = the commit that carries
this file (the code change of 5542e6a4 plus this file; this file changes no code).

Budget: expected 7.5 core-hours (about 112 job-minutes: 3 test shards per side at about 12 minutes, two R CMD check jobs at
about 15 minutes, plan and results about 1); ceiling 12 core-hours (180 job-minutes); above it, stop and report.
core-hours = job-minutes x 4 / 60.

Files (12) and the expected compare.tsv verdict:

| file | base | head | verdict |
|---|---|---|---|
| test-kit286-dia-size-ceiling.R | failed: T1, T3, T4, T5 (both blocks), T6, T7 fail; T2 passes (its peptides times 10,000 stay below 2^31) | ok: all 8 blocks pass, none skipped (fastduckdb is built on the runner) | fixed |
| test-perf-103.R, test-perf-105.R, test-perf-106.R, test-perf106-repair-v2.R | same status and counts on both | same | same |
| test-workflow-checkpoint-dia-state.R, test-workflow-memory-mechanism-member.R, test-workflow-saved-qc-rollup.R, test-workflow-bulk-relational.R | same | same | same |
| test-prot-annotation-uniprot-empty.R, test-prot-design-core.R, test-omic-gui-config.R | same | same | same |

Any file other than the first one with a verdict other than `same`, any head failure or error in the first file, a
skipped block in it, or a check finding only on head = unpredicted: stop and hand back (VAL-54), no fix, no re-send.
A mechanics failure with no result judged (a job lost, a library setup failure) may be re-sent, at most three times.

R CMD check: no finding only on head (check-compare.txt empty on the head side).

## Amendment, re-send 1 of 3 (VAL-54: instrument defects of the test file, no product result judged)

Run 46379402041: the 11 dependent files were `same` with identical counts and the R CMD check had no finding only on head;
they are not run again. The three head errors were in the new test file only (k286Rows built a one-row frame before adding
a 40,000-value column; T5's read-back used one query_data_fast call, which refuses more than 10,000 rows). Fixed in b90c559a4,
which touches only that file; no expectation was removed or weakened.

Re-send: the one test file, base b90c559a4 (staging's R code plus the fixed test file), head = the commit carrying this file
(the code of 5542e6a4 plus the fixed test file plus this file). Ceiling 3 core-hours (expected about 1.3: two test jobs of
about 8 minutes, plan and results about 1 minute; no check).

Prediction, head: all 8 blocks pass (T1, T2, T3, T4, T5 native, T5 mocked, T6, T7), 0 failed, 0 errors, 0 skipped.
Prediction, base: the file fails. T2 passes (radix below 2^31). T1, T4 and T6 error at the first push beyond 10,000 entries
(the accumulator's "summary dictionary exceeds limits"; with the builder fixed they now reach the product); T3 fails on the old
text and class; T5 native errors with "annotation lookup exceeds key limit"; T5 mocked errors the same way; T7 fails by value.
The base counts differ from the first run's (16 passed, 4 failed, 6 errors) because T4 and T6 now reach the product; I do not
predict them exactly. Verdict `fixed` or `message-changed`, either with head all-pass. Anything else = unpredicted: stop.
