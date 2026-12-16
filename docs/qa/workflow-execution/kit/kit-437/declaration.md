# KIT-437 declaration (Series A and W lifecycle and counted members), written before any send, 2026-12-16

Build: 56c4d142e3c5ab3e1164b6260fd3595c00246290 (library built by the lane's snapshot action; one build, no base). Lane: branch run-kit437-a from origin/run-kit209-memory (f808e92a1), edited in place; the diff of .github against that commit has sha256 57d025d27b326af5b0818e90b33120a727b5db21bcc46c143c6907a3003aa183 (file k437-lane.diff beside this declaration). Ticket: KIT-437 rev 5.1 (private); ledger VAL-992, VAL-993, VAL-1004, VAL-1005.

Lane edits made: k209-builds.tsv (build C only), k209-corpus.R (derived keys full50, full100, full200 as exact per-sample prefixes of the bound full recipe), k209-limits.tsv (units K8, K50, K100, K200, K300), k209-plan.sh (plans k437-life and k437-r1..r5; units K8..K300), k209-measure.yml (branch trigger run-kit437-a; attempt enum adds lifecycle; plan allowlist adds the k437 plans), k209-params.json. The journey body, the run-journey driver and the summariser are unchanged (their classification already checks the journey record first, adds oom_kill to every row and classes a kill as memory only without a record).

Units: K8 = screen corpus (8 samples, hand-set), K50 = full50, K100 = full100, K200 = full200, K300 = full (300 samples). Step set through the session export (step 17) is read from the per-step rows; refusals are marked, not rerun.

Lifecycle gates (series A): L1 = K50 completes 19 of 19 steps with every mark, e3_all_committed true, oom_kill 0; L3 = K8 under memory.max 900 MiB is killed after the baseline with oom_kill >= 1, class memory, step recorded; L4 = corpus rows within 1 percent of prefix sum x 1.0589 (50: 865,164; 100: 1,658,177; 200: 3,653,023; 300 bound 5,846,578; screen 320,872 bound), sha256 in corpora.tsv.

## Members, predictions and time limits (written before any send; exact lines copied into the declaration)

Units: `VmHWM` and `memory.peak` in MiB; wall in seconds; Windows working set and commit in GiB. "Through export" means step 17. Basis: KIT-209 U4 (8 samples, both builds): peak through export 1,201.7 to 1,248.0 MiB, step-sum wall through export 268.4 to 281.6 s, journey wall 289.3 to 322.9 s; U9 (300 samples, both builds): journey `VmHWM` 3,791.5 to 4,237.6 MiB (peak at the rollup), cgroup (whole member) 7,865 to 8,041 MiB, step-sum wall through export 2,370.9 to 2,647.9 s, DA plus report 122.9 to 142.0 s, journey wall 2,517.9 to 2,815.8 s. Sizes 50, 100, 200 are interpolated on rows (about 0.9, 1.8, 3.9 M against 0.32 M and 5.8 M) and are not measured. A wrong prediction is a result, not an instrument fault. Time limits: about 2.5 times the upper predicted whole-journey wall, capped at 3 h within the job (W1 about 2 times); KIT-209's own rule was 3 times a measured wall cut to the deadline.

| Member | Samples | n | Predicted peak through export (MiB) | Predicted wall through export (s) | Predicted end | Time limit (s) |
|---|---|---|---|---|---|---|
| A1 | 8 | 5 | 1,150 to 1,320 | 230 to 340 | refused at `da` after 17 steps, class `omics_da_no_biological_replication` | 900 |
| A2 | 50 | 5 | 1,400 to 2,000 | 450 to 900 | completes (DA, report complete) | 2,400 |
| A3 | 100 | 5 | 1,700 to 2,600 | 750 to 1,400 | completes | 3,600 |
| A4 | 200 | 5 | 2,500 to 3,600 | 1,300 to 2,200 | completes | 5,400 |
| A5 | 300 | 5 | 3,600 to 4,400 (whole-member cgroup 7,000 to 8,600) | 2,200 to 2,900 | completes | 7,200 |
| W1 (Windows, packaged bundle, in process) | 8 | 1 | working set 1.3 to 2.2 GiB, commit 1.0 to 1.8 GiB | 300 to 900 | refused at `da` after 17 steps | 1,800 |
| W2 (same) | 300 | 1 | working set 3.5 to 6.5 GiB, commit 3.0 to 5.5 GiB | 3,000 to 7,000 | completes all 19 steps | 10,800 |

Packing (D05): each A repeat runs its sizes largest first in one job (predicted about 2.6 h at upper predictions; job timeout 300 minutes, within the workflow's 340-minute maximum) so a deadline cut cannot fall on A5 (a deadline-cut stop is an instrument event). L5b, L5a and W1 go in one Windows dispatch with a 75-minute step timeout (the limits total 62 minutes before corpus generation); W2 alone in a dispatch of 240 minutes.


## Lifecycle record and counted dispatch (Series A), 2026-12-16 AEDT

Lifecycle run 49764990355 (runner AMD EPYC 7763, ubuntu22 image 20261207.385.1, 4 vCPU, 16,372,436 kB): L1 K50 completed 19 of 19, every state committed, oom_kill 0, wall 558.9 s (expected 380 to 1,000), peak through export 1,640.2 MiB (expected 1,300 to 2,200), cgroup peak 2,493.1 MiB. L3 K8 at memory.max 900 MiB: killed after the baseline, oom_kill 1, class memory, two steps recorded (design reached). L4 row counts 320,872 / 916,035 / 1,755,765 / 3,868,087 / 5,846,578, each within 1% of prefix sum x 1.0589; sha256 recorded in corpora.tsv (screen report.tsv differs from the bound value, the known KIT-209 finding with the same sha). Gates hold: the five counted repeat jobs (plans k437-r1 to k437-r5, attempt counted, job timeout 300 min) are dispatched by the push that carries this note.
