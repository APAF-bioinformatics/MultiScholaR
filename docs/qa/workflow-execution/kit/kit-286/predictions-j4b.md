# KIT-286 J4 (head-only, final build): predictions, committed before the request

Build: kit-286 with the owner's limits (VAL-456: N 40,000, M 240,000) and the V4L repair; staging 12f6b865 and kit-285 58780472 merged. Head only (no base side):
the failing-first evidence of the repair is run 46535380208. Files (14), 3 shards, R CMD check, install: test-kit286-dia-size-ceiling.R (T1 to T8, T4 at the
final M), test-kit286-qvalue-result.R (T1, T2), and the dependents by grep of the changed functions: test-perf-103.R, test-perf-105.R, test-perf-106.R,
test-perf106-repair-v2.R, test-workflow-checkpoint-dia-state.R, test-workflow-memory-mechanism-member.R, test-workflow-saved-qc-rollup.R,
test-workflow-bulk-relational.R, test-workflow-partitions.R (it calls computeDIAReferenceQvalue), test-prot-annotation-uniprot-empty.R, test-prot-design-core.R,
test-omic-gui-config.R. Declared: ceiling 55 job-minutes (the first J4's 111.1 for both sides with check, halved); file timeout 30 minutes; running ceiling 605.9 + 55 =
660.9 of 700. CPU stated from the run.
Predictions: every file `ok` with 0 failed and 0 errors. test-kit286-dia-size-ceiling.R: all blocks pass (T1 to T8; T4's boundary at 240,000 peptides, 40,000 entries and
10,000 runs; T3 at 1,030 runs and 140,000 peptides; T8 the value 240,000), none skipped on the runner. test-kit286-qvalue-result.R: 4 expectations pass (T1 now passes: no
counts element). The dependents pass with the counts of the first J4 (perf-103 85, perf-105 62, perf-106 193, perf106-repair-v2 75, checkpoint-dia-state 174 with 4
skipped, memory-mechanism 0 with 13 skipped, saved-qc-rollup 59 with 1 skipped, bulk-relational 45 with 3 skipped, uniprot-empty 327, prot-design-core 37,
omic-gui-config 1911, partitions 440 with 2 skipped); a count that moved because the merged tree differs is recorded, not judged (the staging and kit-285 merges changed
other tests' files only). R CMD check: no ERROR; the WARNING and NOTE counts as the first J4's head (3 and 3) unless the merges add findings, listed. A failure is a
result (never re-run); T4 on this build is the evidence that M = 240,000 is enforced as built.
