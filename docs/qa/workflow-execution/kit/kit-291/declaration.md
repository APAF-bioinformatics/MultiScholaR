# KIT-291 declaration (committed alone, before any counted run)

Ticket revision 1.4 plus the calibration audit (K291C-01..10, GO WITH CHANGES) and the coordinator's rulings of 2026-12-18 (VAL-1136 item 5; decisions and budget as VAL-449). Nothing is sent by this commit.

## 1. Binding

- **Package code.** `R/ src/ inst/ DESCRIPTION NAMESPACE` equal commit **97276856** (`git diff 97276856 <request package_commit> -- R src inst DESCRIPTION NAMESPACE` is empty, checked at 85463f36). IR1-05 (the counts in `ruv_w_guard_counts`) is fixed only before merge, after the counted run (K291C-08).
- **Scripts commit:** `85463f366ff5b76cc86f2ac2c3d71115232d4c0e` (branch kit-291). Every counted request's `package_commit` is the declaration commit (this file alone, committed on f2470d04, which differs from 85463f36 by `runs.tsv` alone); its tree differs from 85463f36 by `runs.tsv` and `declaration.md` and in no script or `R/` file.
- **Hashes (SHA-256).**
  - `sim-k291.R` ae0df55971e50f9e2ef5d3afdcb50df599ffda02fe5110e43a3acc95604c9ce2 (unchanged since the calibration)
  - `score-k291.R` **e44c0fa5fc60780446c1cae8fb7d5e66785f239f1ee51f58cda0b53ff41c28de** (corrected by K291C-01..03; its calibrate mode is unchanged from the 494fc4ae... scorer that scored the calibration)
  - `sim-k188.R` b569d1c69b6b20e4d168ee7884d35e490e613396b8a2e4b847bd2dcbb1aa7a17; `score-k188.R` ae666088981fb8c944c7c41cb32183f4546e4858b5f3f207e4a20ecec0acbe64 (the originals; the derived copies' diff is declared in the files' headers, K291-10)
  - `runset-k291.tsv.gz` 5d2a3bac34c34c915d2ef70dec9430204d39ce31479b71fe27d493c08d654654 (6,932 masked data sets: L12 3,552, M12 3,380; k > 0 in KIT-188's GA rows plus data sets 1 to 20)
- **Scorer self-test (X8)** on a runner at 85463f36: run **50114246987**, 29 of 29 cases TRUE (adds two X6 cases, three threshold cases, four gate-1 cases).
- `tools_ref` empty; `blas` reference; `extra_packages` ["sva"]; `base_commit` none; `tests` []. KIT-188's counted rows are in the tree (`../kit-188/counted/rows`, manifest-rows.tsv).
- Lifecycle L1 (send 2, 31b4a933) and the calibration both ran on this `R/`. No new lifecycle for the calibrated thresholds (K291C-10).

## 2. Thresholds (calibration, seeds 601 to 700, runs 46530639652, 46530645014, 46530649389 at 0baac002; scored by run 50107782704)

| Guard | Declared value | Calibration events in 1,200 data sets | Rule |
|---|---|---|---|
| G1 `"residual_df"` | **d_min = 4** | 1 (L12 data set 608, E2, LCMS_Pos F0311: 8 observed values, residual df 4, relative VIF 87.9, error 10.0 log2) | **NOT reached: case M6.** The most restrictive grid value is used as the ticket (4.4) pre-declares; M6 is a calibration flag, not futility, and does not change P5. |
| G2 `"variance_inflation"` | **c_max = 1.5** | 0 | reached (the only grid value with zero events; 2 and 3 leave one event each, M12 data set 679, residual df 0) |

Share of features moved off W: G1 at 4, 11.7 % of all (11.4 % of planted); G2 at 1.5, 5.7 % (6.2 %). Nothing the counted run shows can change a threshold. The calibration-set S5w is in-sample for the choice of c_max = 1.5 (K291C-09; stated in `outcome.md`). Calibration files: `calibration/`, `cal-diag/`, `cal-provenance/`.

## 3. Rules (unchanged from the ticket, restated)

- Design B (the route once, DA calls G0, G1, G2, then OR); relative VIF, per comparison, not-estimable features untested, one shared prior (P1); both cells L12 and M12, scenarios N0 N1 N2 E0 E1 E2, masks VD 5 % and VD 20 % (`none` is G0's rows), R = 400, seeds 188,000,000 + 100,000 c + 10,000 s + r.
- Family 288; S5w meets at zero events (upper limit below 0.01), fails from 14 of 400; margins S1, S2, S3 +0.01, power loss 0.02, `gross1` +0.005; A1, A2, A3; adoptable / not adoptable / inconclusive; cases M1 to M7 of 6.4. **`outcome.md` reports M6 for G1 beside the case, whatever G1's verdict** (K291C-04).
- Every counted request sets `K291_D_MIN=4` and `K291_C_MAX=1.5` (K291C-03). `score-k291.R gate1` and `counted` stop unless `guard_threshold` is 4 on every G1 row and 1.5 on every G2 row.
- **X6** compares G0, OR and NO of the data sets in the run set with data set at most 20 against KIT-188's GA, OR and NO rows (KIT-188's `none` rows have no counterpart and are outside the keys; K291C-01). A failure is M7: stop and return to the owner. X9 stops scoring on a tested-set difference.

## 4. Stages, the gate and the P5 rule (K291C-02)

- **Stage 1:** data sets 1 to 100 of the run set (L12 922 and M12 906 masked data sets), five jobs. **Gate 1** is `Rscript score-k291.R gate1 <rows> <KIT-188 rows> <run set> <out>`: threshold check, X6 on the replay sample (all in stage 1), X9, completeness of G0, G1, G2 for every stage-1 key, then per guard the masked conditions with at least one data set where S5w = 1 (one event makes A1 permanently false at R = 400: that guard is futile). **Both guards futile: stop, the owner decides. Otherwise stage 2 (data sets 101 to 400) runs with both arms in the same units** (the futile arm costs one DA call). No efficacy look and no threshold change at the gate.
- The first stage-1 job's X6 is read first (the replay data sets 1 to 20 are in job 1 of each cell): a failure is M7 and the other jobs are not started.
- Stage-1 outputs (simulated data) are copied into the branch so that gate 1 runs on a runner.

## 5. Jobs of stage 1 (sized on KIT-188's counted seconds, K291C-07)

L12 route + three DA calls + OR 75.7 s per masked data set, NO replay 360 s per data set up to 20; M12 54.2 s and 180 s (basis: KIT-188 counted seconds plus L1's measured extra DA call seconds; audit section 5). Four workers, plan = core-seconds / 4. `timeout_minutes` = 1.5 x plan rounded up to 5. Args `L <cell> <first> <last> <name>`; env `OMP_NUM_THREADS=1`, `K188_JOBS=k291`, `K188_JOB=<name>`, `K188_WORKERS=4`, `K291_RUNSET=docs/qa/workflow-execution/kit/kit-291/runset-k291.tsv.gz`, `K291_D_MIN=4`, `K291_C_MAX=1.5`; `out_pattern` `\.(tsv|gz|json|txt|md)$`.

| Job | Cell | Data sets | Core-seconds | Plan (min) | Timeout (min) |
|---|---|---|---|---|---|
| k291-s1-l12-a | L12 | 1 to 20 | 25,368 | 106 | 160 |
| k291-s1-l12-b | L12 | 21 to 61 | 26,116 | 109 | 165 |
| k291-s1-l12-c | L12 | 62 to 100 | 25,511 | 106 | 160 |
| k291-s1-m12-a | M12 | 1 to 41 | 26,201 | 109 | 165 |
| k291-s1-m12-b | M12 | 42 to 100 | 26,504 | 111 | 170 |

## 6. Budget (VAL-449 P5; ceiling 345 core-hours unchanged)

Spent before this declaration 58.08 core-hours (`runs.tsv`). Stage 1 expected about 40 (5 jobs x (plan + 10 set-up) x 4 / 60), at its ceilings about 58; **projected about 96 to 98 core-hours at gate 1 and 193 to 199 expected overall.** The ticket's earlier first-gate figure (about 49 to 57) and expected total (152 to 186) are exceeded; the first excluded the t1 to t3 tests and the VAL-54 re-sends (about 32 core-hours) and used L1 speeds. Recorded, not a stop. Each request carries its own ceiling in `runs.tsv` before it is sent; the running total is stopped and reported before any ceiling would be exceeded.

## 7. Attempts (VAL-54)

Each stage once; a mechanics failure with no result may be re-sent under the conditions of ticket 11.7 (at most three further runs per row); a run that produced a result is never re-run; scoring once, with one dated correction pass if a scorer defect is found afterwards. Per-feature calibration tables are simulated data; no real data, no `data/benchmark/` and no KC data is read.
