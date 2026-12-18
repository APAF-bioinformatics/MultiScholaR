# KIT-167 counted declaration: DRAFT 2 (2026-12-18). NOT FROZEN. Nothing here is a stage folder and no counted run was sent.

Prepared on `run-k167-counted-r14`, cut from the r1.4 lineage head 43e171358 (lifecycle closed, VAL-1169). Draft 2 answers the audit of draft 1 (K167D-01 to K167D-13 and rulings (a) to (e)). The freeze needs its own first-add commit and the audit that precedes it. `declaration.json` here is the counted declaration as it would read; a value that still needs a runner step is marked `PENDING`.

## 1. What the counted stage runs

- **Release and harness:** release commit 47a2b795985ef01f064de876953e784be6c9bb47, harness tree ddf9fe35c01a2de345e612882c0b8c241e554769, as the lifecycle (r1.4). Phase `counted`, one attempt (`attempts.counted` 1). Nothing is blinded in effect (phase `counted` is unblinded); the schema requires the field, so `blind.seed` is the lifecycle's 167201, unchanged.
- **V8 (E8a primary, E8c, E8b, E8d, E8h):** four data sets, one per reference (UP000000625, UP000008816, UP000000265, UP000000750), each 10 counted units: seeds 1 to 5, a main and a disjoint construction (`k167CountedUnits()`, 40 units, never seed 0, arm `map`). Construction seeds as the ticket (6.3): 20261123 + 10 x reference index + 1..5; the lifecycle seed 20261163 (SF370 seed 0) is in no counted table. The SF370 data set's seed is 167004 here (the lifecycle's was 167001; the data set seed is a harness field and does not enter any construction).
- **Checks (arm `chk`), five data sets (a grouping for the jobs, not a saving: every invocation fetches the whole manifest, section 6):** `checks_core` (25 units: V1 x4, V2 x4, V3, V5 x4, V6 at threads 4 in two masking settings x4 strains = 8, V9/V9b x4), `checks_v4` (4), `checks_v6t1` (8: V6 at threads 1), `checks_det` (4: the determinism repeat, `v6_<S>_map_t1_rep`, K167M-14), `checks_v10` (4: blastp comparator, 4 strains both directions).
- **V7 route (one, K167D-08, route (i)):** the Linux lines are rendered by the pinned reader (`counted-reader.R`, `k167V7LinuxLines`) from the cell texts of the eight `v6_<S>_map_t4` and `v6_<S>_map_t1` units: each carries the six fields `decision_sha256`, `full_sha256`, `rows`, `status_counts`, `cpu_model`, `avx512f`, giving 8 cells x 6 fields = 48 lines under stage `linux`. The Windows lines come from the `kit167-validate` stage of `distributable.yml` (`b7-windows.R`, stage `win`, 48 lines). `k167V7Read` accepts only exactly 48 lines per platform (a missing, repeated, malformed or empty line is no result) and `k167V7Compare` decides on the decision-table hash; the full-text hash is reported beside it. `v7-linux.R` is not used in the counted stage.
- **Cells:** 40 V8 + 45 chk = **85 cells** (`expected-cells.tsv`, no cross cells).
- **V5 (descriptive, built):** per strain, the population is every DIA-quantified protein with an authors' hit, read from the sheet `AllProteinsNorm` of the public PRIDE CC0 `Results<strain>.xlsx` (strain accession = column `Name`, authors' accession = column `Uniprot`; for B36 the sheet has 2,335 rows and 2,229 hits, as the ticket's population). B36's authors' reference is the shipped K-12 reviewed (`sp|`) entries, compared by accession; KPC2, BPH2900 and HKU419 use the captured UniParc proteomes UP000001734, UP000000530 and UP000002436 (partner and authors' accession both as UPI, through `authors-accession-upi.tsv`). Categories and the exact interval come from `k167V5Categories`; below 90 % resolved the strain is "not evaluable". The workbook layout was checked on `ResultsB36.xlsx` only (sheet names, header row, counts and value shapes; sha256 201efa11... matches `inputs.tsv`); the other three workbooks are assumed to have the same layout.

## 2. Invocation plan, dispatch protocol and reader rule (K167C-02, K167S-08, K167D-02, K167D-06)

- `design-invocations.tsv` pins nine requests (dataset, arms, no `--units`, `--chunks 4`, script timeout) and the job each runs in: L1 (V8 x4, `checks_core`, `checks_v4`), L2 (`checks_v6t1`), L3 (`checks_det`), L4 (`checks_v10`); the Windows leg is a separate stage. `expected-cells.tsv` pins the cell set. Both are in the `code` list, hence hashed.
- **Dispatch protocol (K167D-02):** a run is started by pushing its request file to the branch `run-tests`, and by nothing else (no manual `gh workflow run`, no `[skip ci]` in that request commit). Before the push the request name is checked against the run list. If a second run of the same request appears anyway, both are recorded and reported. Linux jobs L1 to L4 are started at least 7 min apart (one manifest fetch each takes about 6.5 min and PRIDE is paced; four simultaneous paced streams were never tested, so the stagger is the mitigation, not a measured guarantee).
- **The counted reader (K167D-06)**, `counted-reader.R` `k167CountedDecide`, fails closed (stop, "no result") at every step: it reads the nine runs' `cells.tsv`, `calls.tsv`, `metrics.tsv` and `provenance.json`; `k167PlanCheck` with `expect` built from the frozen commits (phase, package commit, harness tree, declaration commit); `k167E8Decide` per reference over its ten units; the per-seed rates and counts beside each E8a, E8c and E8b verdict; V1 (i) to (iv) per reference from `wrong_partner`, `self_missing`, `group_not_tie`, `unlisted_long`; V2; V4 over the 76 items of `expected-v4.tsv` (32) and `expected-v4b.tsv` (44); V6 and the determinism repeat; V7; V9 per strain from the 20 deletion values through `k167V9Decide` (lower limit 0.80) with the shuffled control (at most 0.05). F6 passed on all four references (`feasibility.md`), so V9 carries its criterion on each strain.
- **Frozen wording (6.5 iii):** for a reference, the favourable sentence for E8a (E8c, E8b) is written in the results note, and that check counts as passed for D1, only when no seed's observed rate exceeds twice the margin; otherwise the outcome row reads **"per-seed rule failed: no claim"** and the gate stays shut. The class in `comparisons.tsv` is the harness's, unchanged. `k167E8PerSeedLines` prints each seed's rate and counts and this sentence.
- **Outputs allow-list (K167D-07):** the declaration has no `outputs` block. The reader takes every verdict from `calls.tsv` and `metrics.tsv`. Lists of individual items (the unsupported V9 pairs, the E8d deviation list, the E8h false-pair lists) are **not** produced by the frozen reader and are not published; they would need an `outputs` declaration and arms that write them, which this draft does not contain.

## 3. Changes from the lifecycle declaration (r1.4) (`changes_from_lifecycle` lists each path with its reason)

The list in `declaration.json` is generated from the hash difference against the lifecycle declaration (code entries and `inputs.tsv`) and is the authority; in outline:

| file | change | finding |
|---|---|---|
| `ticket.R` | `K167_CHECK_SET` is `counted`; check inputs resolved through `k167RolePath` (archive members) | K167D-11 |
| `arms-k167.R` | counted unit table, roles and arms (V1 per reference; V2, V3, V4, V5, V6, V9, V10 on the real strains); a robust threads parse; the six V7 fields in V6; the 20 V9 deletion values | K167D-05, -08, -11, -12 |
| `score-k167.R` | the mapping status travels in the scored `estimate`: E8d has a real source | K167S-02 |
| `gate-f7.R` | `k167E8Decide` fails closed; exact-limit note; per-seed lines and the frozen sentence | K167C-03, K167S-11, K167D-06 |
| `plan-reader.R`, `counted-reader.R` | new: plan check, check-count and check-field readers, the counted reader | K167C-02, K167S-08, K167D-06 |
| `design-invocations.tsv`, `expected-cells.tsv`, `units-*.tsv` | counted plan, cell set and tables | |
| `expected-v4.tsv` kept, `expected-v4b.tsv`, `fetch-record.tsv` new | both V4 tables (32 + 44 = 76 items; 8 of 8 files retrieved by ftp, run 50114430377). `derive-v4c.R` is not pinned: sourcing it would run the PRIDE fetch in every cell (K167D-04); its record is `fetch-record.tsv` | K167D-04, K167D-05, VAL-1145 |
| `groups-v1.tsv` | new: the identical and contained groups of the four references, written by `gen-constructions.R counted` | 27.15, K167D-13 |
| `constructions-counted.R` | replaces `constructions-lifecycle.R` | |
| `units-checks.tsv` | removed (the lifecycle's) | |
| metrics | `e8d`, `e8h40`, `e8h60`, `e8h80` added with `higher_is_better` true for `e8d`; see item 6 | K167M-06 |
| `inputs.tsv` | **unchanged**: the lifecycle's (sha256 15aebd28...); no counted record phase (ruling (c)). The 8 retrieved V4 files already match existing rows by sha256 and roles resolve independent of the data set name | ruling (c) |
| `coverage-k167.R`, `gate-v9.R`, `checks.R`, `construct-v8.R` | unchanged | |

## 4. The results note (K167S-11)

The results note names, beside each E8a, E8c and E8b verdict, gate-f7's exact key-level limit (`k167E8Note`: Clopper-Pearson, scope `within_run`, over the pooled keys). The harness's `comparisons.tsv` and `results.md` carry a run-level `paired_t` row over the per-unit rates for the same metrics: it is informational, it is not the E8 interval, and it decides nothing.

## 5. Records carried (K167C-05, -07, -08, K167D-10, -13)

- **Seen at the lifecycle (K167D-10):** `v1_UP000000750` (the shipped SF370 reference mapped against itself) is the computation of the lifecycle's V1 unit, whose result (0 wrong partners, 1,690 proteins) is published in VAL-1155. `v6_HKU419_map_t4`, `v6_HKU419_map_t1` and `v6_HKU419_tantan_t4` are the lifecycle's descriptive real-HKU419 units (values 1,574, 1,571 and the identical t1 and t4 decision hash on Linux, VAL-1155). They are labelled **"seen at lifecycle"** in the results note. Owner decision (VAL-1172): `v1_UP000000750` counts toward D1 with that label; `v6_HKU419` carries the same label. No V8 seed 0 appears in any counted table.
- **V7 (K167C-05):** the lifecycle V7 evidence (Windows run 50133263554) was produced under revision 1.0 with the seed-0 construction; the counted V7 is the real four-strain cells above on both platforms.
- **Budget counters (K167C-07, K167D-02, K167D-13):** lifecycle attempt: single, closed (run 50186612281, VAL-1169). Correction passes: the one of VAL-1155, plus the owner-authorised r1.3 (VAL-1164) and r1.4 (VAL-1166). VAL-54 mechanics reruns of the lifecycle: 50136909999 = 1, 50148876178 = 2, 50171549717 = 3, 50186612281 = the owner-authorised run 4 (VAL-1165, VAL-1168). Reruns 3 and 4 each ran twice (duplicates 50171653439 and 50186700662, same request, outputs not read; 0.89 rh together), recorded in `runs.tsv`. **Counted rerun allowance, as written (K167P-02):** the counted stage and each counted item has **one** VAL-54 instrument rerun, paid from the account; `attempts.counted` 1 is documentary (the harness does not enforce it). The counted stage gets no fresh budget from the re-rooting.
- **Windows leg ref (K167C-08):** `distributable.yml` and `T-FOLD` name `refs/heads/run-k167-counted-r14`. If the frozen counted declaration is cut on another branch, that one name changes again before the Windows dispatch.
- **V1 groups (K167D-13 item 4):** the groups are computed in each V1 cell by `k167Groups` over the reference's proteins of at least 30 residues; `groups-v1.tsv` is the committed record of the same function's output (generated by `gen-constructions.R counted`) and is pinned in `code`. The cell does not compare itself with the file.

## 6. Projected runner time (K167D-09) against the ceilings of section 11

Set-up per job is about 14 min (measured, rerun 4). Every invocation re-fetches the whole 52-row manifest (about 390 s, 11 PRIDE rows), so L1 (six invocations) fetches six times. Splitting the checks into five data sets multiplies fetches; it is done only so that the jobs can run in parallel and each stay inside its ceiling. VAL-1136 (3) ("no later job contacts PRIDE") is not met by the counted stage: every counted invocation contacts PRIDE; VAL-1144 recorded that deviation for the derivation only. Each script timeout is **mechanical**: the sum of a job's timeouts plus the 14 min set-up equals its ceiling.

| job | requests (timeouts, min) | sum + 14 = ceiling (min, rh) | expected (min, rh; estimate) |
|---|---|---|---|
| L1 | V8 x4 (20 each), `checks_core` (60), `checks_v4` (26) | 166 + 14 = 180, 3.0 | about 120, 2.0 (14 set-up + 6 fetches + cells) |
| L2 | `checks_v6t1` (76) | 76 + 14 = 90, 1.5 | about 27, 0.45 |
| L3 | `checks_det` (46) | 46 + 14 = 60, 1.0 | about 24, 0.40 |
| L4 | `checks_v10` (266) | 266 + 14 = 280, 4.67 | about 36, 0.60 |
| W | V7 Windows (`kit167-validate`) | 200, 3.33 | 75, 1.25 |
| **counted batch** | | **810 min, 13.5 rh** | about 282 min, 4.7 rh |

The expected figures are estimates from measured lifecycle cell seconds scaled by (reference proteins / 1,690)^2 and the 390 s fetch per invocation; they are not measurements of the counted cells. Account (owner decision, VAL-1172): the KIT-167 ceiling is **45.0 rh** for the whole ticket, of which 22.71 rh are spent; 45.0 - 22.71 = 22.29 rh remain against the counted ceilings of 13.5 rh (and 0.23 rh paid for the constructions run 50206391130). Not paid yet: the narrower-check N3 comparison for the final tree if the tree changes (0.5 measured, 2.0 ceiling). Paid in this draft: `gen-constructions.R counted` (about 0.2 rh).

## 7. Open before a freeze

1. **Descriptive metric specs (ruling (d), accepted):** `e8d`, `e8h40`, `e8h60` and `e8h80` carry placeholder `margin` 0 and `fixed` 0 because the schema needs both. They are descriptive; every comparison on them comes out refused or `NA` in the replay (for example "regime C2 is flagged ...", "not_evaluable", "no passing coverage regime"), so no verdict can arise from them and none is read.
2. **Real-file arms never exercised on real inputs (stated limit):** V4 and V5 (GFF, GTF, DIA shared strings, DDA `proteinGroups.txt` member, count table) and V9 (strain GFF order, genome GFF order, `reference_locus` join) are tested on synthetic files only; the first run on real files is the counted run, with no instrument rerun budget beyond the one of K167P-02.
3. **Counted check-declaration**  run at the freeze head.
