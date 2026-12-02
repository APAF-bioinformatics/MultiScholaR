# KIT-286 paired check of the correlation-step repair (coordinator's ruling after run 46713462541): predictions, committed before the request

Question: does `publishDIAReferenceCorrelation`'s repair (KIT-285 9cdd73b1, `withWorkflowShortStaging`) change the correlation step's time or peak on one CPU?
The J1 and combined-request rows ran on other CPU models than their records and cannot isolate it; the managed rows (same CPU) showed no cost.

Design: ONE request, ONE script job, so both arms run on the same runner and CPU, one after the other: the V4 DIA chain (store V4, DIA, in process, default RUV, the
rows of J1's V4 chain) run from the Q-value step to and including the correlation step (`stop_after=correlation`; the DA step is not part of the question and is left
out to save time).
- Arm A: head 3e58f975 as installed by the harness (repair present).
- Arm B: the same tree with ONE file replaced, `R/utils_workflow_dia_products.R` taken from e74b90f5 (kit-286 before the merge); `git diff e74b90f5 3e58f975` for that
  file is exactly the seven lines of the repair (:2101-2123), so B differs from A only by the repair commit 9cdd73b1's code change to that file (its NEWS lines are not in
  the installed package). B is installed into a second library (`R_LIBS`) on the runner from a copy of the checked-out tree. The script records, for each arm, whether
  `MultiScholaR:::publishDIAReferenceCorrelation` mentions `withWorkflowShortStaging` (A TRUE, B FALSE) before running it. Not used: 58780472 (it differs from the head
  in staging's other changes and in kit-286's own five files).
Order: A first, B second (no counterbalance in one request; a cold-cache advantage would fall to B's favour in the repair's disfavour only if A were slower; stated).
Instrument: series mcpa and mcpb in driver.R (identical rows, two names so that no store is reused), and the script `paired-arms.R`.

Declared: expected about 70 job-minutes (two chains to the correlation step about 24 minutes each, store generation, one extra install, set-up); ceiling 6 core-hours
(90 job-minutes). Script timeout 85 minutes. A mechanics failure with no result may be re-sent at most three times (VAL-54); a result is not re-run.

Prediction: both arms complete the 14 steps; every `counts_sha256` and `page_hash_sha256` is equal between the arms and equal to the recorded V4 DIA values (J1); the
correlation step's seconds differ by at most 10 percent between the arms (on this CPU about 10 s each; the pre-repair function draws the files straight into the staging
folder, the repaired one draws in a short folder and copies, expected +0 to +1 s); its peak above baseline within 10 percent or 0.05 GiB between the arms (0.34 GiB
recorded); every other step within noise (the same code runs).

## Decision rule (M-03 of AUDIT-KIT-286-merge-20261202; declared before the result is read)

1. STOP and report (nothing judged) if: either arm fails; any hash differs between the arms or from J1's V4 DIA values; or `arm-check.txt` does not show "ARM A
   short_staging TRUE" and "ARM B short_staging FALSE" (then it is an instrument fault: a mechanics failure with no result, re-sent at most three times under VAL-54).
2. Correlation step, A minus B in seconds: within 10 percent, CK-04 closes. Beyond 10 percent: record the difference in seconds as the repair's measured cost; CK-04 still
   closes, because a difference of seconds cannot change any chain's pass (the largest recorded correlation step is 15.3 s against 900 s in process and 1,800 s managed).
   Only a difference of the order of minutes is a product finding: stop and report.
3. Peak: within the larger of 10 percent and 0.05 GiB, as `predictions-mc.md` declared.

Limit of the arm check, stated now: `paired-arms.R` identifies each arm's library with a direct `Rscript` call. The step processes start through `run-scoped.sh`
(`sudo -n -E systemd-run --scope`); `-E` keeps `R_LIBS` and the runner's sudo rule is NOPASSWD ALL, so arm B's steps should load arm B's library (INFERRED). No step output
tells the two libraries apart, because on Linux the repair changes no file content; a "no difference" result therefore rests on that inheritance, and the outcome says so.
