# KIT-286 merge-check line (CK-04 and K286-71): predictions, committed before the request

Build: kit-286 after the merge of staging 8e563ccf (KIT-285 merged); the repair of `publishDIAReferenceCorrelation` (`withWorkflowShortStaging`) and the new pins
(fastduckdb b757f100, fastlimpadpc 1e0c919a) are in. The J series stays closed at 670.1 of 700. This is a separate line (coordinator, CK-04).

Request, one: (a) chains, three scripts with the arguments of the recorded rows, driver series mc1 (J1's V4 DIA and V4 DIA_LIMPA chains, in process, default RUV, DA
published; the combined request's V4L DIA chain, default RUV), mc2 (J3's V4 and V5a DIA, managed), mc3 (J3's V4 and V5a DIA_LIMPA, managed); (b) the declared K286-71
check as declared: test-kit286-dia-size-ceiling.R, test-kit286-qvalue-result.R, test-workflow-checkpoint-dia-state.R, test-workflow-saved-qc-rollup.R,
test-workflow-partitions.R, one shard, no R CMD check, plus test-workflow-figure-paths.R (KIT-285's test of the repair) for the base-versus-head table; (c) base =
staging 8e563ccf plus kit-286's two test files only (commit 4367251e on branch kit-286-mc-base), head = the request's package commit. Instrument change: three series names
in driver.R (a composition of existing rows), nothing else.

Declared: expected about 245 job-minutes (chains about 220 from the recorded wall seconds, tests about 25); I expect up to about 265 with the base side and the
set-up of three jobs. Ceiling 320 job-minutes (21.3 core-hours). Script timeouts at least 1.4 times the recorded chain sums. One request, no re-send of a result.

Recorded values (step seconds, peak above baseline in GiB; CPUs of the recorded runs: J1 AMD EPYC 9V74, combined request 9V45, J3 7763):

| Row | Steps | Largest step recorded | Largest peak recorded | Correlation step recorded |
|---|---|---|---|---|
| J1 V4 DIA (in process) | 15 | normalization-ruv 509 s | 1.24 | step 14: 8.6 s, 0.335 |
| J1 V4DL DIA_LIMPA (in process) | 10 | protein_ruv_covariates 763 s | 1.13 | step 8: 8.8 s, 0.379 |
| V4L DIA (in process, combined request) | 15 | normalization-ruv 375 s | 1.37 | step 14: 6.6 s, 0.374 |
| J3 V4 DIA (managed) | 15 | normalization-ruv 777 s | 0.45 | step 14: 12.8 s, 0.011 |
| J3 V5a DIA (managed) | 15 | normalization-ruv 787 s | 0.44 | step 14: 12.8 s, 0.011 |
| J3 V4DL DIA_LIMPA (managed) | 10 | protein_ruv_covariates 1155 s | 0.77 | step 8: 14.3 s, 0.002 |
| J3 V5aDL DIA_LIMPA (managed) | 10 | protein_ruv_covariates 1180 s | 0.99 | step 8: 15.3 s, 0.004 |

Gate: in process, every step at most 900 s and 6 GiB above R's start (the J1 and combined rows pass it: largest 763 s, 1.37 GiB); managed (the plain launcher), completion of
every step within the worker's 1,800 s deadline and the 8 MiB result (largest recorded 1,180 s).

Predictions (by reading; CK-04's inference): every chain completes with every step `completed`, and the correlation step publishes (publish_ok TRUE); `counts_sha256` and
the final protein table hashes equal the recorded ones on each chain (the repair changes no value on Linux); the correlation step takes the recorded time plus a copy of
its files (a few seconds at most; a figure of 10 to 25 s per step is expected) and its peak stays within 10 percent of the recorded value or 0.05 GiB, whichever is larger;
the largest step per chain stays within the gate (in process at most 900 s and 6 GiB; managed at most 1,800 s). Step times on a different CPU model move by the CPU's
ratio (a recorded run of the same chain on another model varied by about 1.0 to 1.4 times); the 10 percent rule of the ruling is applied to the correlation step and the
peaks first, and a step time moved by more than 10 percent is stopped on and reported with the CPU stated, not judged. Tests: the five K286-71 files pass on head
(the counts of J4's head-only run: dia-size-ceiling and qvalue-result all passing, checkpoint-dia-state 174 with 4 skipped, saved-qc-rollup 59 with 1 skipped, partitions
440 with 2 skipped); on the base side the two kit-286 test files fail where the ticket says they fail (T1 to T7 on the base, the result-without-counts test), the other
files pass with the same counts; test-workflow-figure-paths.R passes on both sides (head carries the repair's test, the base is staging itself). A file that fails on head and not
on base stops the line. A result is never re-run for being unfavourable; a mechanics failure with no result may be re-sent at most three times (VAL-54).
