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
