# KIT-167 counted declaration: DRAFT 1 (2026-12-18). NOT FROZEN. Nothing here is a stage folder and nothing was dispatched.

Prepared on `run-k167-counted-r14`, cut from the r1.4 lineage head 43e171358 (lifecycle closed, VAL-1169). It is for the Opus audit that precedes any freeze; the freeze needs its own first-add commit. `declaration.json` here is the counted declaration as it would read, with every value that still needs a runner step or a decision marked `PENDING`.

## 1. What the counted stage runs

- **Release and harness:** release commit 47a2b795985ef01f064de876953e784be6c9bb47, harness tree ddf9fe35c01a2de345e612882c0b8c241e554769, as the lifecycle (r1.4). Phase `counted`, one attempt (`attempts.counted` 1), no blinding.
- **V8 (E8a primary, E8c, E8b, E8d, E8h):** four data sets, one per reference (UP000000625, UP000008816, UP000000265, UP000000750), each 10 counted units: seeds 1 to 5, a main and a disjoint construction (`k167CountedUnits()`, 40 units, never seed 0, arm `map`). Construction seeds as the ticket (6.3): 20261123 + 10 x reference index + 1..5; the lifecycle seed 20261163 (SF370 seed 0) is not in any table. The decision of E8a, E8c and E8b is the pooled key-level exact interval of `gate-f7.R` (`k167E8Decide`), not a harness interval.
- **Checks (arm `chk`), five data sets so that each job fetches and runs what it needs** (proposal, see section 6): `checks_core` (25 units: V1 x4, V2 x4, V3, V5 x4, V6 at threads 4 in two masking settings x4 strains = 8, V9/V9b x4), `checks_v4` (4), `checks_v6t1` (8: V6 at threads 1), `checks_det` (8: the determinism repeat of V6 at threads 4, a separate job), `checks_v10` (4: blastp comparator, 4 strains both directions). V7: the Linux lines are V6's decision hashes at threads 1 and 4; the Windows lines come from the `kit167-validate` stage of `distributable.yml` (not a harness data set).
- **Cells:** 40 V8 + 49 chk = **89 cells** (`expected-cells.tsv`, no cross cells).

## 2. Invocation plan and reader rule (K167C-02, K167S-08)

- `design-invocations.tsv` pins nine requests (dataset, arms, no `--units`, `--chunks 4`, script timeout) and the job each runs in: L1 (V8 x4, `checks_core`, `checks_v4`), L2 (`checks_v6t1`), L3 (`checks_det`), L4 (`checks_v10`); the Windows leg is a separate stage. `expected-cells.tsv` pins the cell set. Both are in the `code` list, hence hashed.
- `plan-reader.R` `k167PlanCheck(plan, cells, provenance, expected, expect)` runs before any decision: the union of the requests' `cells.tsv` equals the pinned set exactly once; every cell completed; every request's provenance has the expected phase (`counted`), package commit, harness tree and declaration commit (not merely one shared value, K167S-08); any plan request missing or extra means no result. `gate-f7.R` `k167E8Decide` and `plan-reader.R` `k167ReadCheckCounts` fail closed on a missing, repeated or malformed row; V7's `k167V7Read` already did.

## 3. Changes from the lifecycle declaration (r1.4) (`changes_from_lifecycle`)

| file | change | finding |
|---|---|---|
| `score-k167.R` | the mapping status travels in the scored `estimate` (index in `K167_STATUS_LEVELS` x 1e8): E8d has a real source; `k167EncodeDa` stops on a status outside the vocabulary | K167S-02 |
| `gate-f7.R` | `k167E8Decide` fails closed (exactly one well-formed row per counted unit and metric); `k167E8Note` writes the exact-limit lines for the results note | K167C-03, K167S-11 |
| `plan-reader.R`, `design-invocations.tsv`, `expected-cells.tsv` | new | K167C-02, K167S-08 |
| `units-*.tsv` | counted tables (9) | |
| `expected-v4b.tsv`, `fetch-record.tsv`, `derive-v4c.R` | the widened V4 table replaces `expected-v4.tsv` (44 items, sha256 44fc146f...; 8 of 8 files retrieved by ftp, run 50114430377) | VAL-1145, D5 |
| `constructions-counted.R` | replaces `constructions-lifecycle.R` | PENDING |
| metrics | `e8d`, `e8h40`, `e8h60`, `e8h80` added (descriptive: the margin and `fixed` are placeholders and no outcome is read) | K167M-06 |
| `ticket.R`, `arms-k167.R`, `construct-v8.R`, `checks.R`, `coverage-k167.R`, `gate-v9.R` | unchanged from r1.4 | |

## 4. The results note (K167S-11)

The results note names, beside each E8a, E8c and E8b verdict, gate-f7's exact key-level limit (`k167E8Note`: Clopper-Pearson, scope `within_run`, over the pooled keys). The harness's `comparisons.tsv` and `results.md` carry a run-level `paired_t` row over the per-unit rates for the same metrics: it is informational, it is not the E8 interval, and it decides nothing.

## 5. Records carried (K167C-05, -07, -08)

- **V7 dependency set (K167C-05):** the Linux lines come from `v7-linux.R`, which sources `ticket.R`, `arms-k167.R` and `score-k167.R`; the V7 path uses `k167PinnedUnit` and `k167VerifiedUnit` from `ticket.R`, `k167EnsureEngine` from `arms-k167.R` and `k167V7ConstructionLines` from `checks.R`, plus `b7-windows.R` on Windows; not `prepareInputs`, `mapArm`, `chkArm` or `unitTruth`. `b7-windows.R`, `checks.R`, `v7-linux.R` and the V7 functions of `arms-k167.R` are unchanged from the lifecycle; the lifecycle V7 evidence (Windows run 50133263554, Linux lines) was produced under revision 1.0 and carries to r1.4 on byte identity of those functions.
- **Budget counters (K167C-07):** lifecycle attempt: single, closed (run 50186612281, VAL-1169). Correction passes: the one of VAL-1155, plus the owner-authorised r1.3 (VAL-1164) and r1.4 (VAL-1166). VAL-54 mechanics reruns of the lifecycle: 50136909999 = 1, 50148876178 = 2, 50171549717 = 3, 50186612281 = the owner-authorised run 4 (VAL-1165, VAL-1168). Counted: `attempts.counted` 1, none used. The counted stage gets no fresh mechanics budget from the re-rooting.
- **Windows leg ref (K167C-08):** `distributable.yml` and `T-FOLD` now name `refs/heads/run-k167-counted-r14`. If the frozen counted declaration is cut on another branch, that one name changes again before the Windows dispatch.

## 6. Projected runner time against the 18 rh counted ceiling (VAL-1064)

Method: measured lifecycle cell seconds (rerun 4) scaled by (reference proteins / 1,690)^2 (a deliberately high scaling, since the fixed part of a cell does not grow), a per-invocation set-up of 390 s measured in reruns 3 and 4 (both lifecycle invocations: 404 s and 432 s wall for 24 s and 439 s of cells), 10 min set-up per job, and cells running at half the chunk parallelism (four 4-thread searches on four cores). V6 at threads 1 uses the measured 1.5x of threads 4; V4 is a placeholder of 20 s per unit; the Windows leg is the lifecycle leg's 24 min (bundle build included) plus 8 V6 mappings at 1.5x the Linux time.

| job | requests | expected (min) | expected (rh) | ceiling of the ticket (min, rh) |
|---|---|---|---|---|
| L1 | V8 x4, `checks_core`, `checks_v4` | 105 | 1.74 | 180, 3.0 |
| L2 | `checks_v6t1` | 35 | 0.58 | 90, 1.5 |
| L3 | `checks_det` | 29 | 0.48 | 60, 1.0 |
| L4 | `checks_v10` | 27 | 0.45 | 280, 4.67 |
| W | V7 Windows (`kit167-validate`) | 75 | 1.25 | 200, 3.33 |
| **counted batch** | | **271** | **4.5** | **13.5** |

The counted batch is about 4.5 rh expected and 13.5 rh at the ceilings, against the 18.0 rh account of VAL-1064. The account's earlier spend is not summed here: `runs.tsv` carries the running total only up to the record twin (6.42 rh, run 50004802992); the actual API job hours since then must be summed before a send (K167P-05). Still to be paid before the counted batch, by the ticket's list: `gen-constructions.R counted` (about 0.2 rh), the counted record phase (a twin of the record, ceiling 1.0), and the narrower-check N3 comparison for the final tree (0.5 measured, 2.0 ceiling) if the tree changes.

## 7. Open (not done in this draft)

1. **Counted check arms.** `k167CheckUnits()` and the `chk` arm implement the lifecycle's blind and toy units only (`stopifnot(identical(set, "lifecycle"))`). V1 on four references, V2/V3/V5/V6/V9 on the four real strains, V4 on the real GFFs and V10 on four strains need `k167CheckUnits("counted")`, their roles in `k167CheckRoles` and tests. This is a build, not a pin; the unit ids in `units-checks_*.tsv` are the proposal the arms would implement.
2. **`constructions-counted.R`** (the four hashed files of each of the 40 constructions): `gen-constructions.R counted` on a runner, no network.
3. **Counted `inputs.tsv`** by the record phase: the lifecycle's 52 rows plus the 8 retrieved V4 files (sizes and sha256 in `fetch-record.tsv`) and the counted check inputs, with the `members-*.tsv` files; its sha256 enters `inputs.sha256`.
4. **Descriptive metric specs** (`e8d`, `e8h40/60/80`): the declaration needs a margin and `fixed` for every metric; the placeholders and the rule that no outcome is read are for the auditor to confirm.
5. **Check-declaration for the counted stage** needs a committed stage folder (a freeze), so it was not run.
6. Measurement-based ceilings of the per-request script timeouts are proposals (150 min per Linux invocation, 270 for V10), to be confirmed against the account at freeze.
