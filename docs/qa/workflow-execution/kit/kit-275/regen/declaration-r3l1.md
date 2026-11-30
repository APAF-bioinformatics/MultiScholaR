# KIT-275 R3-L1 (the blind rehearsal of the regeneration, VAL-11): declaration, committed alone and last, before the request (ticket R3.3, R3.5, R3.7; VAL-406; audit Q3-1 to Q3-3, O4)

## 1. Nature and purpose

Blind. R3-L1 proves the new instrument (the pair rows, the sums over the features tested in both, the identity gate, the blind scorer) through completion and failure before the counted regeneration. **It writes no ρ, no π, no B, B' or any estimand, and no sum, no row and no pair row leaves the runner: every journey row, pair row and sum stays under `tempdir()`;** the files it uploads are checks (verdicts and bookkeeping counts: |T_P|, |T_Q|, |S|, |S_se|, |S_u|, the number of valid and invalid pairs), timing, provenance and the blind scorer's coverage table. It changes no counted row, threshold, level or label; nothing already scored (r2.1: outcome R1, A, C, C') is replaced or re-judged. **It runs once** (instrument defects only, VAL-54).

## 2. Binding

- **Bound commit `bfbcb34dfc888637d879e89029a9ee86505b476a`** (as r2.1; not re-merged). The request's `package_commit` is this declaration's own commit. **Tree checks at this commit, stated:** `git diff --stat bfbcb34dfc88 <this commit> -- R/ src/ DESCRIPTION NAMESPACE inst/ packaging/ .github/actions/ tests/` is **empty** (the provenance records this as `package_paths_vs_bound`, `git_status` 0 and an empty `diff_stat`; `tests/` added at the auditor's point). **Outside the ticket's folder the branch differs from bfbcb34d by one file only, `docs/methods-decision-ledger.md` (+1 line: the ledger row draft of r2.1, commit 4fcacc659): a documentation file;** the provenance's `package_tree_vs_bound` (the whole-tree field of r2.1) will therefore read that one line, `git_status` 0, which is expected and is not a difference of the package. The package paths and `tests/` are identical to the bound commit's and to r2.1's counted tree (`0c236901`).
- **Scripts re-used, unchanged (SHA-256, first 16 hex):** `sim-k275.R` d972252dee0bb81a, `score-k275.R` ee99cbb40e5c621d, `fixture-k275.R` 407949a9a6c0f90f, and r2.1's `crosscheck-k275.R`, `e0-r2.py`, `selftest/*`, `pilot/seeds-disjoint.py` (unchanged against `0c236901`; `e0-r3.txt` lists them). **New (first 16 hex at this commit; the provenance records the full hashes):** `regen/regen-core.R` 4b3c1ab037fbfe6e, `regen/regen-k275.R` 24e7a5257e1e7510, `regen/score-regen.R` 93e56f1e6a557534, `regen/seeds-disjoint.py` c92e3963b1e7f58a, `regen/selftest/make-regen-selftest.py` 5f0149451fb5bd9e, `regen/selftest/check-regen-selftest.py` fc814a4175313e4e, `regen/selftest/run-regen-selftest.R` 957b53a1303fb1d1, `e0-r3.py` 3ce04e271038cbbd.
- **Why a new runner and not a mode of `sim-k275.R`:** `regen-k275.R` sources the counted sim unchanged (it stops unless the sim's hash is d972252d…) and re-uses `generate`, the plant, `makeVersion`, `plantedShares`, `runArm`, `journeyRow` and `lxRow` exactly as r2.1's `runUnit` called them; the sim and the scorer stay at their counted hashes, so `e0-r3.txt` shows **0 hunks for every counted script** and the identity gate compares the same code; the additions are the new files, every top-level definition of which is tagged with the R3 clause it implements (0 untagged), and the functions copied from `score-k275.R` are byte-identical (checked). The scorer likewise is a new file that runs r2.1's `score-k275.R` unchanged inside the cell-level gate.

## 3. What runs: the pair subset beside the full r2.1 unit plan (R3.5)

The rehearsal's **48 units** (3 designs x 2 tiers x 8): per design and tier,
1. **three pair units on r = 9801, 9802, 9803** (the regenerated subset: tier D V1a LM2, V1a GK2, VD LM1, VD GK1 and the two LX rows; tier K V1a LG2 and VD LG1), with their pair rows;
2. **E9's repeat of the first (r = 9801)** as a fourth pair unit;
3. **one pair unit on r = 2001, the ONE declared exception (audit O4):** r = 2001 is a counted data set of r2.1 and of the counted regeneration; its journey rows are compared with r2.1's committed rows (the identity gate on a counted seed). **O4's four conditions:** (1) only equality verdicts per column and the counts |T_P|, |T_Q|, |S|, |S_se|, |S_u| are written, no N, no U, no dot, no Σx², no mean logFC difference; (2) its pair rows, and all other rows, stay under `tempdir()` and are discarded; (3) the counted job regenerates r = 2001 itself and reuses nothing from the rehearsal; (4) `regen/seeds-disjoint.py` names r = 2001 as the one declared exception (the rehearsal's other seeds, r = 9801 to 9803, are disjoint from every earlier range: 0 shared);
4. **three full r2.1 units on r = 9801 to 9803** (r2.1's own `runUnit`, tier D 17 rows, tier K 17 rows, each in its own child process), beside the pair subset on the same data sets.

## 4. Checks and predictions (mechanical only; nothing about any outcome is predicted)

| Check | What it requires | Predicted |
|---|---|---|
| Self-test step (script 1) | the counted hashes as declared; the four new scripts parse; E0: 41 hunks, 0 unmarked; `e0-r3`: **0 untagged, changed or non-identical** (r2.1's scripts unchanged, 22 COPY functions identical); `seeds-disjoint`: 0 shared and the r = 2001 exception line `True`; the regeneration self-test **20 cases, 235 predictions, 0 differ** (duplicate journey keys and duplicate pair keys found, and none found: the scorer's named stop; pair arithmetic: S when the T sets differ, an empty S invalid, S_se and S_u smaller than S, a non-finite logFC named, a journey not ok; the gate on identical rows, one changed column, seconds and warnings ignored, a missing row, a changed status; the cells: B, B', pi labels and values by the declared rules, coverage 179 of 200 and 180 of 200, an undefined jackknife limit printed as undefined, pi_b = pi_a x phi, and **no cell written when the gate fails**) | all met |
| E3 | the route defaults of 5.2 | 1 of 1 TRUE |
| `G3_side` (R3.5 (ii)) | per tier, design and rehearsal data set: the pair subset's journey rows equal the full unit's on the common journeys, every column but `seconds` and `warnings` (the two LX rows included for tier D) | 18 of 18 TRUE |
| `G3_warn_pattern` | the `warnings` differences between the pair subset and the full unit on the common journeys, on the unit's first journey and on the others (Q3-1: r2.1's first legacy-manual journey of a unit carries one more warning: V0 LM2 10 against 9; the pair unit starts with V1a). **Tier D (first journey V1a LM2): +1 expected; a 0 is reported and does not fail. Tier K (first journey V1a LG2): 0 or +1** (the +1 on V1a LG2 cannot be inferred from r2.1's rows, so both pass and the value is printed). **Every other common journey: 0**; any other pattern fails | 18 of 18 TRUE; tier D +1 expected, tier K 0 or +1 |
| `E9` | the repeated pair unit equals the first except `seconds` | 6 of 6 TRUE |
| `G3_unit`, `G3_row` (R3.5 (v)) | on r = 2001 per design and tier: every expected journey regenerated and equal to r2.1's committed row except `seconds` and `warnings` (tier D 6 rows incl. the two LX rows, tier K 2 rows) | `G3_unit` 6 of 6; `G3_row` 24 of 24 TRUE; `G3_warn` 24 printed |
| `G3_tie` (Q3-2) | the pair's tested counts and signatures and the journeys' own sums equal the journey rows' | 60 of 60 TRUE (20 pair rows per design) |
| `G3_S` | S within both tested sets, no larger than either, at least |T_P| + |T_Q| - 250; S_se and S_u within S | 60 of 60 TRUE |
| `G3_counts` | bookkeeping counts of every pair (|T_P|, |T_Q|, |S|, |S_se|, |S_u|, valid, reason) | 60 rows; **all pairs valid expected** (every r2.1 regenerated journey was `ok`; |S| of at least about 199 by inclusion-exclusion, since r2.1's tested counts ran from 219 to 242) |
| `G3_perturb` (R3.5 (iii)) | on r2.1's committed text (no estimand): identical rows pass; one changed column fails; a change of `seconds` and `warnings` only passes | 3 of 3 TRUE |
| Environment (Q3-3, R3.5 (vi)) | the fetched `library.tsv` of the run equals r2.1's: `sha256sum` first 16 hex **2fd05f08978203eb** (R 4.6.1) | checked after the run by hash; a mismatch stops before any counted request as an environment defect, not a void |
| Blind scorer (R3.5 (vii)) | `score-regen.R --blind` on the rehearsal's pair rows: parse, coverage, bookkeeping counts; exit 0; **60 pair rows**, 12 coverage lines (tier D x LM2, GK2, LX and tier K x LG2, per design); "estimands: none written" | met |
| Provenance | `final` true, `rehearsal` true, `counted` false; `bound_commit`; `package_paths_vs_bound` `git_status` 0 with an empty `diff_stat`; `package_tree_vs_bound` `git_status` 0 with `diff_stat` = the one ledger line (section 2) | as stated |
| Units | 48 units, 0 with an error, no `unit_completed` false row, no instrument row, no guard stop | met |

**The pass rule.** R3-L1 passes iff every check above is met, with the differences between the pair subset and the full unit, and between the regenerated rows of r = 2001 and r2.1's committed rows, **confined to the columns `seconds` and `warnings`** and the `warnings` pattern as stated. Any other difference (a column, a status, a missing journey) is recorded and handed back, nothing is repaired in place and no counted request is sent (a script or mechanics failure with no result is an instrument defect under VAL-54: its four conditions, at most three further sends, `runs.tsv`, the ceiling unchanged). **P-3:** the rehearsal's timings and wall time are used to re-plan the counted jobs only through the ticket's rule and L1-style means of THIS run (R3.7 priced them from r2.1's measured times); nothing of the pilot's or the diagnostic's is used.

## 5. The request, the budget and the running line

| # | Script | Arguments and environment | `timeout_minutes` |
|---|---|---|---|
| 1 | `regen/selftest/run-regen-selftest.R` | `K275_REGEN_SELFTEST_OUT=k275-r3l1-selftest`; out `k275-r3l1-selftest`, pattern `\.(tsv|txt)$` | 15 |
| 2 | `regen/regen-k275.R` | `--rehearsal k275-r3l1`; `OMP_NUM_THREADS=1 K275_WORKERS=4 K275_REGEN_JOB=r3l1 K275_REGEN_DECLARATION=docs/qa/workflow-execution/kit/kit-275/regen/declaration-r3l1.md`; out `k275-r3l1`, pattern `\.(tsv|json|txt)$` | 77 |

Request fields: `blas` `reference`, `os` `ubuntu-22.04`, `extra_packages` `["sva"]`, `tests` `[]`, `check` `false`, `tools_ref` `""`, `base_commit` `none`, **`fetch_refs` `["kit-188-ruv-default-calibration"]`** (the self-test's E0 reads commit 0866982f). Every `timeout_minutes` is explicit and at most 280.
- **Ceiling by the ticket's rule (R3.7): 102 job-minutes = 6.80 core-hours** = rehearsal compute 50.9 -> timeout ceil(1.5 x 50.9) = 77, + self-test and blind scorer 15, + 10 of set-up. Expected by the rule 78.9 -> 5.26.
- **Running line (core-hours; ceiling 527.50, VAL-402):** used about 375.1 (`outcome.md`) + this request 6.80 + the rest of R3 at ceilings 75.87 (tier D 618, tier K 183, scoring 40, reserve 150, correction 147 = 1,138 job-minutes) = **457.77, at most 527.50; the report point 406.90 is passed during the counted jobs (at ceilings)**, as R3.7 states. A request is sent only if used + its ceiling + the ceilings of everything still planned is at most 527.50.

## 6. Interpretations the implementation made where R3's text did not fix them (for the script audit; none changes a reading, level, label or margin)

1. **The cell-level gate is the whole of r2.1's `cells.tsv` and `decision.tsv`,** not only the cells the ticket names: the scorer runs r2.1's own `score-k275.R` (unchanged) on r2.1's rows with the regenerated rows substituted and requires **every** cell and decision line to equal r2.1's (stricter than the named cells; with row-identical journeys it is implied).
2. **The in-unit gate runs on r2.1's counted data sets only** (r 2001 to 2200): the rehearsal's own data sets have no committed rows (their check is the side-by-side with the full unit).
3. **`library.tsv`** is a run-tests artefact, not a file of the scripts: R3-L1 checks it by hash after the run; the scorer reads every regeneration job's committed `library.tsv` and stops as an environment defect on a mismatch.
4. **π on a pair with S empty or a journey without a DA table is invalid** (excluded from both sums, counts against coverage); a non-finite logFC inside S (cannot occur) is named and also invalid.
5. **Undefined jackknife limit:** `ratioStatR3` equals `ratioStat` (estimate, bootstrap limits, n) and returns the jackknife limits beside their inner values; a limit whose inner value under the square root is negative is NA ("undefined"), never NaN; labels rest on the bootstrap limits as in r2.1.
6. **Reported cells** the scorer also writes: ρ_unmod of LM2 and GK2 and ρ_mod and ρ_unmod of LG2 (95 % two-sided, no label), pi_b (denominator over all 250 features, with φ in the note, never labelled).
7. **The 'tie-in' sums** (journeys' own tested counts, SE sums and unmoderated sums) are compared to the journey rows with a relative tolerance of 1e-9 (the sums are recomputed from the per-feature tables); counts and signatures exactly.
8. **Unmoderated variances** are computed per feature by a copy of `unmoderatedReading`'s body (`unmoderatedVector`) on the matrix and model `journeyRow` reads (printed as a diff in `e0-r3.txt`); LX's table by a copy of `lxRow`'s fit (O6); the gate and the tie-in prove they equal the committed rows' sums.

## 6a. For the counted declaration (audit items 2 to 5; NOT implemented in R3-L1 and not part of its checks)

- **Item 2:** the scoring request sets `K275_G1` to r2.1's G1 table (`docs/qa/workflow-execution/kit/kit-275/l1r2/out/scripts/2/out/g1.tsv`), which r2.1's scorer inside the cell-level gate requires.
- **Item 3:** the counted declaration states, before any request, what at scoring is a VOID of the regeneration (a difference of a gated row, tie-in, unit check, duplicate key or the cell-level gate: nothing opened, no re-run of a result) and what is an INSTRUMENT defect (a script or mechanics failure with no result: VAL-54's four conditions), including the environment case.
- **Item 4:** every counted job's `library.tsv` is hashed as the job lands (first 16 hex 2fd05f08978203eb), before the next request is written.
- **Item 5:** a counted job that does not complete is re-sent whole (a pair unit has no partial re-run), inside the reserve and under the running-ceiling rule.

## 7. Handed back

The coordinator: this declaration's commit, the request file (committed locally on `run-tests`, not pushed), and the audit reads everything before any send. After the run (not part of this file): `runs.tsv` rows, the verdicts, and the post-run hash of `library.tsv`.
