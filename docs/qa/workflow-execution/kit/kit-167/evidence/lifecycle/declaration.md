# KIT-167 lifecycle declaration (revision 1.2, 2026-12-18; re-root of revision 1.1 (87171eab6) after lifecycle run 50148876178)

Stage `lifecycle` of the validation of the reference mapping (KIT-167, 6.5 and 27.15 to 27.16 of the ticket). Blind: nothing of any counted unit is generated, mapped or scored here. Single attempt (`attempts.lifecycle` 1).

## What the lifecycle runs

- **Data set `v8_UP000000750`** (V8, route none): the two never-counted units of the sixth SF370 seed (20261163): `UP000000750_s0_main` and `UP000000750_s0_disjoint`, arm `map` (the package's own `mapStrainToReference`, plain headers, threads 4). Metrics E8a (primary), E8c and E8b, as per-unit rows beside their counts in `status`; E8h is not declared at the lifecycle (D3). The regenerated constructions are checked against the pinned hashes of `constructions-lifecycle.R` before any mapping.
- **Data set `checks`**: one unit per check arm, arm `chk` (`arms-k167.R`), each returning one result row whose `call_statistic` carries the counts: V1 on the shipped SF370 self-mapping; V2 (shuffled and reversed R') and V3 on the blind seed-0 strain; V4, V5 and V9 on toy fixtures generated in memory from the blind seed-0 construction; V6 on the real HKU419 strain against the shipped SF370 reference at threads 4, threads 1 and with DIAMOND's tantan masking; V10 (blastp comparator) on the seed-0 inputs. The V6 units are a real descriptive result; every other check unit is a computation test on blind or toy input, never a result.
- **Windows leg** (B7, `kit167-validate` with `run: lifecycle`): only the seed-0 SF370 main construction, at threads 1 and 4, stage label `win-lc`, against the same construction's `linux-lc` lines from `k167V7ConstructionLines` on Linux, read with `k167V7Read(..., strains = "SF370s0")` and compared by `k167V7Compare`. Without that reading the Windows lines decide nothing.

## The wording the ticket requires

- **V4:** V4 at the original items (`expected-v4.tsv`, sha256 f9d778ebef6adc336a81c5c518f668eff4db7e1b2fd93a985c3c89c69af2b22e, derived by derive-v4 run 50013729538); the correction-pass items are not derived (3 VAL-54 reruns failed on PRIDE refusals); owner decision D5 pending before the counted declaration.
- **E8a, E8c, E8b (D2):** the frozen exact-interval rule decides. The classifier's answer, or its refusal for lack of a `clopper_pearson` regime at the pooled n (the harness has regimes only for n = 10, 21 and 250), is recorded beside the result as information only and is never read as a failure. No harness regime is added.
- **V9 coverage:** the `key_block` jackknife regime of `coverage-k167.R` (12 cells, 2000 simulations, level 0.95, seed 167401), run on the runner (run 50098091074): 36 rows, all pass, two-sided coverage 0.944 to 0.960; pinned by `ticket_coverage` (`lifecycle/ticket-coverage.tsv`, relative to the evidence folder as the harness reads it).
- Metrics and the per-seed rule as in 6.5; the per-seed rows for E8a, E8c and E8b are read by gate F7 (`gate-f7.R`) on the lifecycle outputs before the counted declaration; absent rows stop the ticket for the owner.
- **Out of this lifecycle (section 11, store, replay and record half of the HKU419 item):** only the V6 map units (real HKU419 against the shipped SF370 reference, threads 4 and 1, tantan masking) are declared. The store, replay and record half is NOT declared here, because it exercises the package's mapping store on real strains and is a counted-stage measurement whose inputs (the four real strains) the lifecycle does not retrieve; the lifecycle's purpose is to prove the arms, metrics and instruments on blind and toy input. It is to be declared with the counted stage. This is a deliberate omission, not an oversight.
- **Linux V7 lines:** check unit `v7_s0` prints the stage `linux-lc` lines; the Windows leg prints `win-lc`; `k167V7Read(..., "linux-lc", strains = "SF370s0")` and `k167V7Read(..., "win-lc", strains = "SF370s0")` are compared by `k167V7Compare`.
- Platform wording (K167P-07): ubuntu-22.04 and windows-2025, threads 1 and 4.

## Pins

Release commit the bind 47a2b795985ef01f064de876953e784be6c9bb47; harness tree ddf9fe35c01a2de345e612882c0b8c241e554769 (the run branch's, unchanged by the product); inputs recorded by run 50087555628 (`inputs.tsv`, 52 rows); library table sha256 as in `environment` (R 4.6.1, ubuntu-22.04). Chunks 4 (C71 applies). The Windows build time of this leg re-sizes the counted Windows ceiling before the counted declaration (K167P-06).

## Revision 1.1: the correction pass (the one correction of the lifecycle)

Lifecycle run 50136909999 refused every cell (`val_input_undeclared` at step `arm`). Two defects, corrected together:
- **Engine path (code):** `ticket.R` now resolves the DIAMOND path in `prepareInputs`, in the parent process, into each unit's `files$diamond`; `mapArm` and `chkArm` read `inputs$files$diamond`. They no longer call `valInputPath` inside a cell (the registry exists only in the parent). `ticket.R` is the only code file changed; its pinned hash is updated. Nothing V7 depends on changed: `b7-windows.R`, `checks.R`, `construct-v8.R` and `constructions-lifecycle.R` are byte-identical, so V7 (Windows run 50133263554 and the Linux lines) stands.
- **Cross cells (invocation):** the harness has per-invocation arm selection (`--arms`) and `not_under_test`, but no per-data-set arms in the declaration. The lifecycle is run as two invocations: `--dataset v8_UP000000750 --arms map` (2 cells) and `--dataset checks --arms chk` (12 cells). The declaration's arm and metric lists are unchanged.
- **Members files:** the five `members-*.tsv` files of the record (added after the first declaration, commit a9c9ef79) are now in the pinned `code` list, with the hashes of run 50087555628's `outputs.sha256`.

## Revision 1.2: the scoring correction (VAL-1155, VAL-1161), the same correction pass

Lifecycle run 50148876178 (rerun 2 of 3) completed all 14 cells, but its V8 scoring failed (the harness's scored table has no `call_statistic`; `k167RowsToCalls` found 0 rows) and its check metrics were `not_applicable` (known instrument fault K167S-04: the checks leg's exit 0 was a false pass). Revision 1.2 maps to the earlier heads as follows: r1.1 = `87171eab6` (tag `k167-validate-3-record`), the amended-phase branch = `9e776120c` (tag `k167-validate-4-record`). Phase `amended` is not used, because it would run the lifecycle unblinded (VAL-11); the declaration is re-rooted as VAL-1153 did and run in phase `lifecycle`.
- **Changed pins (the only JSON changes besides `revision`):** `ticket.R` 54083aea... to e9b8218f... (`mapArm` returns `k167EncodeDa(...)`), `arms-k167.R` c843baef... to 573ba3ec... (the check count travels in `estimate`), `score-k167.R` eae90487... to ff6d67fe... (the V8 partner and candidate flag are encoded in `estimate` of every row; `k167EncodeDa` stops on a called row without a partner code (K167S-03); `k167MetricE8d` has no result when the scored table carries no status (K167S-02, fail closed)).
- **What a cell computes is unchanged:** the mapping, the thresholds and the check computations are as in r1.1. The arm and metric lists are unchanged.
- **Not pinned, in the same ancestor commit:** `gate-f7.R` (kit copy fail closed, K167C-03), `plan-reader.R`, `check-declaration.R` (phase argument), `runs.tsv`, the tests.
- **Budgets:** correction pass used (VAL-1155); VAL-54 mechanics reruns 50136909999 = 1, 50148876178 = 2, next = 3 of 3. `declaration-amendments.json` (sha256 e4117252..., label scoring-correction-1) is dropped; it served the amended-phase check only.

