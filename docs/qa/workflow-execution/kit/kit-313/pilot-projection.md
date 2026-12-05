# KIT-313 5.2 pilot projection and shard plan (2026-12-05; pilot runs 47490507508, 47490511830, 47490513830, 47490516011 at freeze ecdb3c8d)

Pilot spend 11.37 core-h (all non-skipped jobs; `spend-validation.tsv`). Measured script core-seconds per cell-seed: `pilot-cost.tsv`
(C6, not used, dropped: 10 to 62 core-s per seed). Seeds, cells and the frozen rules are unchanged.

**Single-cell strata (V-02).** Pilot modal k = 1 in 20 of 20 seeds in every stratum except S4 G4 (14 of 20 at k 2): exact one-sided 95 percent lower
bound L = 0.861 (20 of 20) or 0.492 (14 of 20). S = max(1,500, ceil(1,000 / L x 1.1) rounded up to 100) and A = max(500, ceil(500 / L x 1.1)):
S 1,500, A 639 for every stratum, S4 G4: S 2,300, A 1,118. S + A at most 9,000 everywhere.

**Projection (core-h of script work, 4 workers, plus job overhead of about 11.4 minutes = 0.76 core-h per job, measured).**
| Simulator | Setting | Acceptance + held-out | Total script | Shards (setting + acceptance) |
|---|---|---|---|---|
| S1 | 44.9 | 27.0 | 71.9 | 13 + 9 |
| S2 | 47.3 | 27.7 | 75.0 | 14 + 9 |
| S3 | 191.2 | 108.1 | 299.3 | 54 + 31 |
| S4 | 63.4 | 37.4 | 100.8 | 18 + 11 |
| Total | 346.8 | 200.3 | 547.1 | 99 + 60 = 159 |
Overhead 159 x 0.76 = 121; projection 668 core-h; plus 10 percent = **735 core-h** (below the 1,200 at which the cut order applies; no cut).
Public run (75 core-h) and the probes are separate lines. Pilot 11.37 is booked under 5.2 and is not in the 668.

**Shard plan.** One request = one script job (about 54 min of script work on 4 workers, about 66 min job). `plan-setting.tsv` (99) and
`plan-acceptance.tsv` (60) list request, cells, first run, runs and core-h; `make-setting-requests.py set|acc <dir>` regenerates the request files
(package_commit = tools_ref = ecdb3c8d). At 60 concurrent jobs the setting is 2 waves (about 2.2 h), at 100 about 1.1 h; acceptance one wave.

**Findings to carry.** S2 held-out cell S5 crashes on 13 of 20 seeds in every arm, arm 1 included ("No residual degrees of freedom in linear model
fits"): an instrument property of that cell with limpa (not checked against the base script), so S2 has fewer held-out seeds than 500 and the
held-out minimum there is reported as not met unless the coordinator decides otherwise. No other crash in any simulator.
