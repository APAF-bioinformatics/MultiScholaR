# KIT-286 J3: predictions, committed before the request

Binding: kit-286 head 456c03845558b6934cd32a44a296529c33a3d133 plus this file only (records and predictions after the J1 binding 95bbddff).
Series j3 (driver.R): the MANAGED launch (the plain launcher of hosted runners, the product's policy: 1,800 s step deadline, 16 GiB memory_max as
a number handed to the step; the systemd worker is not exercised): V4 DIA, V5 DIA, V4 DIA_LIMPA, V5 DIA_LIMPA, each with the default RUV, from the
Q-value step through `da_stage` (the DA compute runs in the controller process, not published). `diag=0`. Declared: script timeout 265 minutes,
ceiling 275 job-minutes (18.3 core-hours: the in-process wall times of J1 and J2 times 1.3, plus generation), inside the series ceiling of 700 (374.4
spent). A result is a result; an instrument fault or a budget error found by the auditor stops the series and is handed back.

In-process references (wall seconds): V4 DIA 1286, V4DL 1608, V5 DIA about 3270, V5DL about 5813 (J1, J2). The managed multiplier is MEASURED here
(sum of managed step wall seconds over the in-process figure), not assumed; the proof on P0 gave 1.3 to 1.5 for small steps.

| row | prediction |
|---|---|
| V4 DIA managed | 15 steps `completed` through `da_stage`; DIA-typed; worker value total at the Q-value step about 5.6 MiB, below 8 MiB (V4's value, J1); every state equal to the GUI table; managed wall about 1.1 to 1.3 times 1286 s. |
| V5 DIA managed | 15 steps `completed` through `da_stage`; the Q-value step's whole-message total 7.21 MiB (J2) passes the write on the managed launch as in process (the same bound); every step at most 900 s and below the 1,800 s deadline (the longest in process: `normalization-ruv` 694 s); managed wall about 3,600 to 4,300 s. |
| V4 DIA_LIMPA managed | 10 steps `completed` through `da_stage`, DIA_LIMPA-typed; managed wall about 1,800 to 2,100 s. |
| V5 DIA_LIMPA managed | the step `peptide_accession_cleanup` ran 1,997 s in process, above the product's 1,800 s step deadline: predicted that the managed worker is stopped at the deadline (the poll returns a time-limit status, recorded `failed`, attribution `unattributed`, head unchanged) and the chain stops at step 4, after the log2 matrix (1,161 s in process, below 1,800 s) completes. If the managed worker is faster than in process and finishes inside 1,800 s, the chain continues through `da_stage` (the DPC 680 s and the covariates 1,092 s are inside the deadline). A time-limit stop is a RESULT, not an instrument fault; it is recorded, not retried, and it is not a reason to lower N (read-out rule of J2). |
| Memory | no memory reading on the plain launcher itself; the per-step cgroup scope (controller plus worker) is read: peak at most 6 GiB at every step (J2's in-process maximum 3.38 GiB). |
| Sizes | worker value total and largest element against 8,388,608 per step; the DA stage's largest published file only for the 64 MiB check (K286-59; not run published here). |

## RE-TARGETED J3 (coordinator ruling after audit section 14, K286-60; this amendment replaces the row list above; written before the driver change and before the request)

The first J3 (run 46502500007) was cancelled by the coordinator at about 5 minutes of script time (6.3 job-minutes counted, runs.tsv). Reasons: V5 DIA_LIMPA
would hit the product's 1,800 s worker deadline on the plain launcher; V5 is refused on the final build anyway (M = 240,000); V5a has no plain-launcher
row. Re-targeted rows, plain launcher, default RUV, from the Q-value step through `da_stage` (DA in the controller process, not published): V4 DIA, V4
DIA_LIMPA, V5a DIA and V5a DIA_LIMPA (V5a = 40,000 groups, 12 runs, 6 peptides, 5,760,000 precursor rows, 240,000 distinct peptides: the M rung).
Declared: script timeout 165 minutes; ceiling 175 job-minutes (11.7 core-hours); expected about 146 (in-process wall V4 1,286 s, V4DL 1,608 s, V5a DIA
about 1,950 s, V5aDL about 2,750 s = 7,600 s, times about 1.15, plus about 7 minutes of generation). Running ceiling: 380.7 spent + 175 = 555.7 of 700.
Predictions: all four chains complete through `da_stage` (15, 10, 15 and 10 steps), the right workflow type, states equal to the GUI table; every step
below the 1,800 s deadline (the longest in process: V5a DIA `normalization-ruv` about 600 to 700 s; V5aDL covariates about 1,000 s, accession cleanup
676 s); the Q-value step's worker value total below 8 MiB (V4 5.6 MiB; V5a about 7.2 MiB, the same strings as V5); no `worker_failed`, no time-limit
status. The managed multiplier is MEASURED: the sum of the managed wall seconds of each chain over its in-process figure (J1 for V4 and V4DL; J2 for
V5a, whose in-process chains stopped at IQ and DPC, so its in-process figure is the J2 steps plus V4's protein-stage steps as an estimate, stated as such).
Cgroup peak at most 6 GiB at every step. A time-limit or deadline stop would be a result, not an instrument fault.
