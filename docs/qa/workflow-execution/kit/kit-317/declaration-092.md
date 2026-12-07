# KIT-317 declaration-092: the freeze record of the 0.9.2 counted re-run

Assembled 2026-12-07 for the freeze commit of branch `kit-317-freeze` (from the harness tip `bfc5d9cb0`). This file is part of the freeze commit and cannot
name its own sha; the freeze commit sha, the ledger row, the request commit and the first send are recorded in "Push record" below by the coordinator, in the
order of ticket section 2. Nothing here was computed on the laptop except `python3 -I`, `git`, `sha256sum` and `gh` read probes. No R was run. No file under
`data/benchmark/` was opened except `data/benchmark/public/MANIFEST.tsv` (names, sizes, hashes). No job log or `console.log` was read; of the L0 outputs only
`l0-status.tsv`, `blind-compare.tsv` and `scripts.tsv` were read, for statuses and counts.

## 1. Binding

| Item | Value |
|---|---|
| Ticket | KIT-317 r0.7 (VAL-689 re-pin), snapshot `freeze/KIT-317-r0.7.md`, sha256 `f7bc93fb9abd62b819d589fe25782b8d183e4c095b9288e52bc48623944480f5`, byte-identical to `tickets/kit/KIT-317.md` and `tickets/kit/kit-317/r0.7/KIT-317-r0.7.md` (`cmp` equal at assembly) |
| Bound package commit (RC-092) | `694cc9326b2f485eb232c06737f0ed7f142b50f6`, the KIT-321 merge (VAL-682) |
| Run branch | `kit-317-freeze` = `694cc9326` plus files under `docs/qa/workflow-execution/kit/` only. `git diff --name-only 694cc9326 bfc5d9cb0 -- . ':(exclude)docs/qa/workflow-execution/kit'` is empty; `k317-hunk-table.py --check` repeats it for the freeze commit (section 9) |
| Harness for the counted runs | branch `kit-317-s4` code head `7f56afa1add325ff6ae061275ad50dc3a20795cb`; the branch tip `bfc5d9cb0` differs from it by `kit-295/declaration-inputs.md` only (`git diff --name-only 7f56afa1 bfc5d9cb0`), a text no script reads |
| `R/`, `DESCRIPTION`, `NAMESPACE`, `inst/` | frozen from the freeze commit until the last counted run completes; `git diff --quiet 694cc9326 <freeze commit> -- R DESCRIPTION NAMESPACE inst` must be empty |
| Counted ceiling | 160 core-h; campaign 230.7 core-h (`freeze/spend.tsv`) |
| VAL-537 | in force (VAL-688); the ledger row of each send states it |

## 2. Predictions (3.2, 10)

| File | sha256 | Check |
|---|---|---|
| `freeze/predictions/r0.5/counted-predictions-0.9.2-r0.5.tsv` | `3683898071860e4a6e74b80a243adff7152cc5dfd2fd79e61a390b4098fcbf91` | equals the VAL-682 pin; 164 rows |
| `freeze/predictions/r0.5/make_pred.py` | `78988e9b5efc13cdb52492548a0141ff6b36edce80483d2dc6a683933fa4377e` | equals the VAL-682 pin; `python3 -I make_pred.py --out <scratch>` reproduces the TSV hash above and `diff-summary-vs-r0.4.txt` `496a4ab0...` (rows 164, source 72/44/48, basis class 72/82/10) |
| `freeze/predictions/r0.5/edits-r05.tsv` | `decb73520f66d3d7ecd871006f74f26ff175aff432cd868fee785899e580525b` | equals VAL-682 (127 edits) |
| `freeze/predictions/r0.4/counted-predictions-0.9.2-r0.4.tsv` | `07c20c861b17f1e4eb770ab86752b8d2ac914dca86111359b5f5772731dcc757` | input of `make_pred.py` |
| `freeze/predictions/r0.5-S2-rows.tsv` | `ab0e6873c5ec97f7038b6dd6af36c3667a2197bd71718fda4cd8031e9580d256` | S2 rows, input of `make_pred.py` |
| `freeze/predictions/predictions-092.md` | see `pin-table.tsv` | derivations of 4.2 and 4.4 |

The r0.7 text changes nothing in the TSV (VAL-686, VAL-689); the document read against is the r0.5 TSV.

## 3. Counted plan, plan config and the 17 request files

- `kit-295/plan-config.tsv` is not changed by this freeze: its bytes equal the `759d4abd5` file (sha256 `81ab124e32520000...` in `pin-table.tsv`; `git diff 759d4abd5 HEAD` empty). The declared batch reaches the cells as the `batch_main` of `plan-config.tsv` (`k295-cell.R:871`), entered through the design tab by `k295BatchDesignScript` (`k295-cell.R:209-233`); the `bd` and `bdn2` tokens of `counted.R` (`BD_PLAN` of the generator) select the cells. `design_overrides` carries only the supplied list (`arms.R:246`, `driver.R:1013-1027`). So no row is added; the ticket text (3.1 item 1, section 2 last paragraph) words it as `design_overrides` and is not edited, the freeze ledger row notes the wording. Ticket 3.2 words this as "gains one row per batch family"; the pinned instrument holds none, and it is reported here, not changed.
- The generator `kit-317/harness/k317-make-requests.py` (blob `00e7f5116718aa9a...`) writes, in counted mode, `requests/*.json` (17), `records/*.record.json` (17), `plans/*.skeleton.tsv` (17) and `sizing.tsv`. It does not write a file called `counted-plan.tsv`: the 0.9.1 `kit-295/counted-plan.tsv` (14 requests) is the 0.9.1 record and stays untouched, and the 0.9.2 plan is the generator's `sizing.tsv` plus the skeleton plans and records. The cell rows themselves are written in each job by `plan-writer.R`.
- **They cannot be in this commit.** Each request carries `package_commit` = the freeze commit, so the 17 request files, `sizing.tsv`, the plans and the records can only be produced after the freeze commit exists and are added in the request commit (order of section 2). `k317-pin.py requests --requests <dir> --out requests-sha256.tsv` writes their sha256 for the request commit.
- The generator calls the local `Rscript` for its plan check, so it is generated on a runner by the generation wrapper `kit-317/harness/k317-counted-generate.R` (the counted-mode twin of `k317-l0-generate.R`, `kit-317-l0gen3` `b9648228`: same `system2("python3", c("-I", generator, ...))`, copying the outputs and a sha256 of each; it drops `--l0` and the baseline arguments, passes `--package-commit` from its second argument and records `head-check.txt`). The wrapper cannot hold the freeze sha (it is in the commit), so the request passes it.
- A pure-python dry run of the generator's `build_counted` (no R, no write outside a scratch folder) gave 17 requests, 38 scripts, every timeout at most 280 minutes with margin at least 1.58, longest job 299 minutes against the 345 cap. The plan checks (R) were not run.
- Generated requests carry no `label` field; the L0 sends added one (the plan job requires it, `r0.5/L0-send.md`). The 0.9.1 counted requests carried one. The coordinator adds it at the request commit.

## 4. Pin table (section 2, F9)

`freeze/k317-pin.py pins` writes `freeze/pin-table.tsv` (path, sha256, git blob id, bytes, source, via) by the walk: `scripts[].path` (without request files, the two scripts the generator allows in counted mode: `kit-295/counted.R`, `kit-295/score-job.R`), then the `source()` calls followed recursively, then the declared reads of section 2 (runner, scorer and its tests, harness, cache client and manifest, preparations `kit-160` to `kit-168` `prepare.R`, `inputs.tsv`, `tests/test-prepare.R`, baseline manifest and folder hashes), then the msrval package tree (git tree id and every file), then the freeze files. Last, a completeness check: every quoted file name in a pinned R file that resolves to a file of the kit tree and is not pinned is listed in `freeze/unpinned-refs.txt`; at assembly the list is empty and the three `source()` arguments the walk cannot resolve (`k295-cell.R` to `k295-lib.R`, `plan-writer.R` looping over `scorer-*.R`, `k317-harness-lib.R` to `k317-cache-lib.R`) name files that are pinned.

- `python3 -I k317-pin.py verify --table pin-table.tsv --rev <commit>` re-reads every row from the commit; it reads 0 mismatches at assembly on the working tree.
- Preparations: the 14 `prepare.R` and `inputs.tsv` hashes equal the `759d4abd5`, `9df15aeb5` and `1e223c96b` files (checked by `git show` and `sha256sum`), and the last pin of each in `step-p-pins.tsv` (`k317-s8-check.py`).
- msrval: the tree changed since `9df15aeb5` by `b622e6a9e` only (`arms.R` hunks at `:174`, `:192`, `:196`, `:242` of the current file; `driver.R`, `scripts.R`, `tests/.../test-arm-builders.R`), the legacy and off blocks of `arms.R` carry no hunk (S6).
- Pinned instrument files that moved since 0.9.1 (S10, L-06): `freeze/moved-pins.tsv` lists, for each pinned `kit-295` runner and scorer file, its sha256 at `9df15aeb5`, at `1e223c96b` and now, with the commits since. Ten of 30 moved: `k295-lib.R`, `k295-cell.R`, `counted.R`, `plan-writer.R`, `score-job.R`, `message-patterns.tsv`, `tests/test-k295-pure.R`, `scorer/scorer-cell.R`, `scorer/scorer-lib.R`, `scorer/scorer-set.R`; every commit is a KIT-317 harness or scorer commit named in ticket 3.1, 3.3 and 8.1.
- Request-file hashes: written at the request commit (section 3). The blind-compare script, its fixtures, the three maps, `l0-cells.tsv`, the allowlist and the guard are rows of the table.

| Harness pin (at `7f56afa1`, equal at the freeze tree) | sha256 |
|---|---|
| `harness/k317-blind-compare.R` | `4b3b3dfadf63c1fef90eef611ea3fcd3c91b95ebdec4a1f089ea3ba0a128688f` |
| `harness/tests/test-k317-harness.R` (fixtures) | `876996b33ec298e6936d61e51bdb19068aa1d5735ceef492eb72587222e5e373` |
| `harness/l0-cells.tsv` (15 rows) | `77bca74c8bbfd4d8148a094a0d8764fbefa7f0ccb8cddabba95822d92081031d` |
| `harness/l0-map-a.tsv` | `ac63915e94b970a533df85d3b4709bef78ca055d58d7223ac3e3d4bf2ca1ab37` |
| `harness/l0-map-b.tsv` | `6d8a98a2f3413f2a5deaaadfd5fd93fefd883e3f24738c8cb8d879ce452e6928` |
| `harness/l0-map-c.tsv` | `f02dbd8778ca947d04223af1fe61ca775f4a2c8cf0053f8237948692bf899b0d` |
| `harness/l0-maps.sha256` | `7ffd9935b1e78b1193e98edef4c756293f2ba6d1493f1d5e5d599b3adea86c08` |
| `harness/k317-harness-lib.R` (allowlist and guard) | `5376f2a7338bccc5d514ff6d51178ffd4297edb77337ea8a0f4c3a184ca66c23` |
| allowlist `out_pattern` (`k317-harness-lib.R:38`) | `(^|/)(schema-check|l0-status|blind-compare)\.tsv$|started\.txt$|units-of-request\.tsv$|error-class\.txt$` |
| `kit-295/k295-cell.R` | `314e5d533c0559dcb95bc94f12c892405361f6334cc18de89a53c018bf5633e2` |
| `kit-295/message-patterns.tsv` | `d9ba29acf80421f503ce5d7331711b82081bea1bd5aa5b9efdfd0539b2ed6c1f` |
| `kit-317/input-manifest.tsv` | `2f90d8d25de5eadfc35009b88d1b2f39644a5249b6b70b48ea7c7c4145196aa9` |

All equal the values of ticket 8.1 (j), VAL-682, VAL-686 and 3.1 item 9 (read back with `sha256sum`).

## 5. Cache manifest and the S8 check

`kit-317/input-manifest.tsv` (46 rows, 44 distinct blobs), cache key `k317-inputs-v1-2f90d8d25de5eadfc35009b88d1b2f39`. `freeze/k317-s8-check.py` (static half of S8) compares it with the ticket `inputs.tsv` files (45 rows; the ERCC ExFold row is the declared extra), `members-*.tsv` (4 IonStar members), `data/benchmark/public/MANIFEST.tsv` (41 whole-file rows, hashes, names and sizes only) and the last pin of every preparation in `step-p-pins.tsv` (21): result `S8 static check: empty diff` (run on the working tree with `--public-manifest`). The run-time half is `harness/k317-check-artifacts.R` on each counted job's `input-cache.txt`.

Cache-fill run: **47444694900** (request `k317-cache-fill-90ec5d6c`, success, 2026-12-04T23:11Z; it created the key above), the run that ran `k317-fill.R`. Its `fill.tsv` (`freeze/fill.tsv`, sha256 `4cb62116c5c62e40467e603fef76ab61c023ccfcea28d3780f8ce365fd9018c2`, 45 rows: 12-hex sha256 prefix, name, bytes, ok, serving scheme, seconds, message) was downloaded from the run's `scripts` artifact (not expired) and checked to hold names, schemes, seconds and hashes only; it is the scheme and time record of section 6 and is pinned in `pin-table.tsv`. The manifest has no scheme or time columns itself.

Cache state read by `gh cache list` at assembly (2026-12-06T19:58Z): key above, created 2026-12-04T23:55Z, last accessed **2026-12-06T18:19:50Z** (the L0 job c restore), 1,550,096,635 bytes, ref `refs/heads/run-tests`; the second entry `k317-inputs-v1-37534e19...` is the superseded key. GitHub evicts after 7 days without a read, so the entry is safe until about 2026-12-13T18:19Z; the 6-day rule of section 6 requires the first send by **2026-12-12T18:19Z**, otherwise a warm-up job precedes it. (VAL-691 cites the earlier read of 2026-12-05T00:07Z and the date 2026-12-11; the L0 restores moved the clock.)

## 6. Baseline (section 9, S13, S16)

`docs/qa/kit-317/baseline-091/` is in `694cc9326` (merge `117e619e9`, S16) and unchanged since (`git diff --quiet 694cc9326 HEAD -- docs/qa/kit-317`). `manifest.tsv` sha256 `08884d4f3463ea6a98cdcc245a41ae89f73982a23eb99c40e911f12ba4b0bbca` (933 rows, 16 run folders, 35,583,294 bytes) equals VAL-682. `sha256sum -c SHA256SUMS`: 935 of 935 OK (the 933 manifest files, `manifest.tsv`, `README.md`); every manifest row equals its `SHA256SUMS` entry (0 mismatches). `SHA256SUMS` sha256 `12ab7a16d794bbfbcd3e98d9f83fe619a16fcff971d99cadf77055581f75ba3b`. Folder hashes: `freeze/baseline-folders.tsv` (per run folder: files, bytes, sha256 of its `SHA256SUMS` lines). The 16-hex prefix match against the 0.9.1 audit was done when the folder was filled (S16 evidence) and is not repeated here.

## 7. Workflow blobs (3.4, S10)

Read at `origin/run-tests` `9c7d931780...` on 2026-12-07 (`git show origin/run-tests:<path>`): `.github/workflows/run-tests.yml` `d7d75265c410aeeeac8f10d8592e796a54429ce5` and `.github/workflows/run-tests-requests.yml` `4d143680345df8830e8f655982549e623443349a`, both unchanged and equal to the pins; copies in `freeze/workflow/` (git blob ids checked with `git hash-object`). Each counted run records the blob of its own run head sha (`git rev-parse <run head sha>:.github/workflows/run-tests.yml`).

## 8. KIT-311 snapshot, spend skeleton

`freeze/kit-311-ticket-snapshot.md` is `git show kit-295:docs/qa/workflow-execution/kit/kit-311/ticket-snapshot.md`, sha256 `3f649f963a7f1e2bbbfadc6938cc78dcedd8be4fbbc3ec3f5ce87134190dda45`, equal to the line in `kit-295/ticket-snapshots.sha256` and to `tickets/kit/KIT-311.md`. `freeze/spend.tsv` is the skeleton with the ceilings.

## 9. The R/ hunk table of 10.1 extended to 694cc9326

`freeze/k317-hunk-table.py` (git reads only) recounts every range with `git diff -U0 <from> <to> -- R inst` (`R inst DESCRIPTION NAMESPACE` for M15), checks that every merge is an ancestor of `694cc9326` and, with `--check <rev>`, writes the R-freeze and section 2 exclusion checks. Output `freeze/hunk-table.tsv` (with the files and hunk counts of each range). Every count equals the figure the ticket's 10.1 states.

| Mechanism | Range | Files | Hunks | Lines |
|---|---|---|---|---|
| base (M1 to M5, KIT-312 and KIT-315) | `9df15aeb5..234316c36` | 41 | 279 | +1126 / -181 |
| M6 KIT-320 (merge `3b431f05f`) | `3b431f05f^1..3b431f05f` | 12 | 29 | +83 / -27 |
| M7 KIT-318 (merge `f615868fe`) | `f615868fe^1..f615868fe` | 6 | 17 | +67 / -12 |
| M8 KIT-313 head A (merge `b51b7ba19`) | `b51b7ba19^1..b51b7ba19` | 15 | 113 | +752 / -101 |
| M8 KIT-313 head B (merge `60d04a3eb`) | `60d04a3eb^1..60d04a3eb` | 3 | 14 | +95 / -30 |
| M9 KIT-314 (no merge commit) | `64993307c..9c44a2811` | 22 | 186 | +776 / -140 |
| M10 KIT-302 (merge `d549238b7`) | `d549238b7^1..d549238b7` | 10 | 40 | +874 / -18 |
| M11 KIT-319 (fast-forward) | `a20f9a16a..d77fde682` | 1 | 3 | +115 / -0 |
| M12 ONDISK F-02 (merge `499bdf5a3`) | `499bdf5a3^1..499bdf5a3` | 1 | 9 | +69 / -5 |
| M13 VAL-643 (3) (merge `d085b5dfa`) | `d085b5dfa^1..d085b5dfa` | 2 | 9 | +16 / -19 |
| M14 KIT-316 (merge `d2a34250f`) | `d2a34250f^1..d2a34250f` | 14 | 29 | +2561 / -9 |
| M15 KIT-321 (merge `694cc9326`) | `694cc9326^1..694cc9326` | 2 | 18 | +101 / -15 |
| total | `9df15aeb5..694cc9326` | 66 | 626 | +6531 / -453 |

At assembly (tree `bfc5d9cb0` plus the freeze files): `R DESCRIPTION NAMESPACE inst` diff `694cc9326..HEAD` empty; section 2 exclusion diff empty. Both are repeated on the freeze commit before the push (see "Push record").

## 10. Slot closure (section 11 and 11.1)

"Closed" cites its evidence; "open" names what closes it. L0 evidence is the three standing runs (job a: re-send 47667543675; job b: first run 47647267335; job c: third run 47683509997, VAL-688, VAL-690), read as statuses and blind-compare rows only.

| Slot | State | Evidence or what closes it |
|---|---|---|
| S1 RC-092, R/ freeze | **release suite: decided in the freeze ledger row VAL-692; the rest closed** | `694cc9326` is the re-pin (VAL-682); every merge of KIT-313 (A, B), KIT-314, KIT-302, KIT-318, KIT-319, ONDISK F-02, VAL-643 (3), KIT-320, KIT-316 and KIT-321 is an ancestor (`k317-hunk-table.py`); the R/DESCRIPTION/NAMESPACE/inst diff `694cc9326..bfc5d9cb0` and the exclusion diff are empty; the 10.1 table is extended (section 9). **Decided in the freeze ledger row VAL-692.** Facts: VAL-629 places the full suite "at the KIT-317 freeze checkpoint before the counted runs" and VAL-680 sets a release-checkpoint allowance of 80 core-h (head only, one correction pass); no run of it is recorded in the ledger rows I read (VAL-682 to VAL-691) |
| S2 KIT-313 rows | **closed** | VAL-682 pinned the r0.5 TSV; S2 rows `ab0e6873...`, nine reproductions and ten predictions; the `quartet_batch` refusal and Cox refusal were observed at L0 as outcome classes (`ruv_factors_follow_groups`) |
| S3 KIT-314 options, batch input, observable, SC-7 | **closed** | L0 `l0-status.tsv`: TMT batch cells `completed` with `ruv_batch_column` = `batch`, levels 1 to 5 (five); SEQC batch cells `completed`, `batch`, levels 1 to 4; `qpair` and `lipid_s3` batch cells `invalid_option_reset` with class `aliased` and pairs `D5\|D6` and `A\|B` (F8 observable works); `quartet_batch` and Cox `first_pass_nulls` `refused` with class `ruv_factors_follow_groups` (pattern row maps); `message-patterns.tsv` `d9ba29ac...` carries `ruv_k_above_limit` and `ruv_factors_follow_groups`; the SC-7 test is in `scorer/tests/test-scorer-317.R` and the scorer run `47465934263` at `a0414a38e` (scorer files unchanged since) concluded success. Not read: the sealed `schema-check` rows (outside the allowed L0 reads); the VAL-683, VAL-685, VAL-690 readings record no schema fault beyond the F-C rows the ticket expects |
| S4 batch edit and fingerprint | **closed** | blind-compare of the standing runs: 0 `not equal` in any job (a: 30 equal of 32 pairs, 2 by design; b: 149 equal of 156, 2 missing on refused cells, 5 by design; c: 54 equal of 59, 2 missing on the refused Cox cell, 3 by design); every design A carried pair equals 0.9.1 (the TMT carried rows, 16 pairs, included); the TMT BD triplet pairs `l0-tmt:bd:N1:batch`, `:groups` and `:none-vs-A` equal on fingerprint and `matrix_pre_ruv`. The 11.1 sub-items (the 0.9.1 TMT design records' column names and level counts, the consumer list of the design `batch` column at the release candidate) were not done; the closure rests on the section 11 criterion, the L0 equality |
| S5 runner list rule | **closed on the disjunctive reading of 1.4 ("p15 or TMT, SEQC, T-L4"), recorded in the freeze ledger row; per-route labels below** | the supplied checks (a) and (b) read TRUE and TRUE on TMT, SEQC, T-L4 (A15), Cox and IonStar (and the lipid and metab supplied cells); the import-time matched counts are written inside the job (`controls_matched` pairs read `differs by design (VAL-588)`) and are not exported at L0. **Per-route labels (job a, the standing re-send run; the first run's job a was not re-read):** p15 limpa supplied reads (a) TRUE and (b) FALSE **by construction**, because the route writes no exemption count (`utils_workflow_dia_products.R:1784-1785`; `k317-harness-lib.R:178`); p15 DIA supplied reads (b) FALSE as **observed, cause inferred and not verified** (peptide-level rescue); TMT, SEQC, T-L4, Cox and IonStar read TRUE/TRUE. **Check (c) is recorded, not tested, on every supplied route; the row-pooling steps are not named per route.** This is not one of the proteomics presence labels of 3.1 item 4. Also: `record_fields_all_present` reads FALSE on proteomics, lipid and metab supplied cells (expected, 3.1 item 4, U-1) and on the `qpair` and `lipid_s3` N1 `first_pass_nulls` cells and the reset cells; on the two `first_pass_nulls` cells it is a presence label (cause: the no-W branch of `ruvDesignCorrelationCheck`, `R/func_ruv_first_pass.R:318-330`; no k is inferred) |
| S6 lipid/metab arms | **closed** | `arms.R` hunks since `9df15aeb5` at `:174`, `:192`, `:196`, `:242` of the current file only (the `gate(FALSE)` lines of the legacy and off blocks at `:205` and `:226` carry none); L0 lipid and metab carried pairs equal in blind-compare |
| S7 KIT-316 6.3 order | **closed (decided)** | VAL-691: it runs after the freeze, is not folded, no folded minutes |
| S8 cache | **static half closed; per-run half runs at each send** | section 5: `S8 static check: empty diff`; cache read 2026-12-06T18:19:50Z, send-by date 2026-12-12T18:19Z (a later send is preceded by a warm-up); `restore_hit=true` with blob count and bytes per counted job is checked by `k317-check-artifacts.R` after each run |
| S9 display, Q2 | **closed** | VAL-586 (Q2 bounds), VAL-562 (15), VAL-629 (KIT-314 landing); SC-7 reads "proposed, final at S3" in the ticket and S3 is closed |
| S10 scorer and harness counts, pin table, hashes, blobs | **open: the pass run at the freeze commit and the request hashes** | closed parts: pin table (section 4), moved pins listed (`moved-pins.tsv`), workflow blobs compared (section 7), predictions reproduced. Existing pass runs of unchanged code: harness 47679877429 at `7f56afa1` (74 of 74, 0.69 core-h); scorer 47465934263 at `a0414a38e` (conclusion success; the 84-test count is recorded for `243b44ec` in `scorer/runs.tsv`, not for this run) and `git diff a0414a38e HEAD -- kit-317/scorer kit-295/scorer` is empty. Open: the ticket (3.3) re-runs the scorer tests at the freeze commit and 8.1 (i) item 6 the allowlist and guard fixtures; send the two test requests of section 11 on the freeze commit and record run ids and counts. Request hashes: at the request commit |
| S11 order and concurrency | **closed (decided)** | VAL-691: all 17 jobs at once, send order = request order, no request changed for a concurrency limit |
| S12 | replaced | F14 |
| S13 baseline manifest | **closed** | section 6 |
| S14 owner answers | **closed** | VAL-586 |
| S15 harness closure | **decided in the freeze ledger row VAL-692** | the allowlist, the guard, blind-compare and their fixtures are pinned and pass (74 of 74); L0 ran through them. Facts: 8.1 (i) item 6 asks for one L0 lifecycle request with a planted file showing an empty output folder and a `failed` row in `scripts.tsv`; I found no run of it in `harness/runs.tsv` or the ledger rows read. |
| S16 baseline store | **closed** | `117e619e9`, section 6 |
| TSV | **closed** | VAL-682 |
| Per run | n/a at freeze | `results-092/` within 7 days of each run |

## 11. What runs on a runner (nothing here ran)

1. **Generation of the 17 request files**: a request on `run-tests` with `package_commit` = the freeze commit, script `docs/qa/workflow-execution/kit/kit-317/harness/k317-counted-generate.R`, args `["k317-gen-out", "<freeze commit sha>"]`, `out_pattern` `\.(json|tsv|txt)$`, timeout 20, the other fields as `k317-l0gen3-b9648228.json` (extra packages `sva`, `lme4`, `qvalue`, `blas` reference, `os` ubuntu-22.04, plus a `label`). Compare `head-check.txt` (`equal`) and `generator-exit.txt` (0), then take `gen/requests/*.json`, `gen/sizing.tsv`, `gen/plans/`, `gen/records/` and `generated-sha256.txt` into the request commit.
2. **S10 pass runs at the freeze commit**: `harness/run-harness-tests.R` (args `["k317h-out"]`, out_pattern `\.(tsv|txt)$`, timeout 20, as `k317s5-head-7f56afa1.json`) and `scorer/run-scorer-tests-317.R` (args `["<label>", "all"]`, env `OMP_NUM_THREADS=1`, out_pattern `\.(tsv|txt|md|log)$`, timeout 30, as `k317sc4-head-243b44ec.json`). About 1 core-h together (ceiling 1, section 7.1).
3. **S1 release suite** and the optional **planted-file lifecycle request** (S15), if the coordinator wants them closed rather than waived.

## 12. Push record (the coordinator fills; the next step does not start before the previous record exists, section 2 F18)

| Step | What | Remote sha reported | Time (UTC) | Note |
|---|---|---|---|---|
| 1 | freeze commit (branch `kit-317-freeze`) | `d666b660f9034960a0b042b0196ca3380a8c4b9a` (ls-remote equal) | 2026-12-06T20:27:29Z | `git diff --quiet 694cc9326 <sha> -- R DESCRIPTION NAMESPACE inst`; exclusion diff empty; `k317-pin.py verify --rev <sha>` (VAL-692: pin table 200 rows, 0 mismatches) |
| 2 | freeze ledger row (section 14: declaration frozen at the freeze commit, snapshot sha256 `f7bc93fb...`, `declaration-092.md` sha256, ceilings 160 and 230.7, VAL-537 state) | `592d69f56` (VAL-692, branch `v0.9-staging`) | 2026-12-06T20:27:54Z | `declaration-092.md` sha256 at the freeze commit `be827dba0858be566f1550a8a03d8e5abdce9bcd124cc6656cb528172c769373`; this section 12 and `freeze/spend.tsv` were filled after the send (record commit, branch `kit-317-freeze-record`), so the file's sha256 differs from the VAL-692 value from that commit on |
| 3 | request commit (17 request files, `requests-sha256.tsv`, `sizing.tsv`, plans, records, generation run id, S10 run ids) | `945db3c0bf29b8143438c6c9d236784ae5332cff` (ls-remote equal) | 2026-12-06T20:49:28Z | generation run 47697860882 (exit 0, head-check equal); S10 scorer 47697865507 (84 of 84), harness 47697863104 (74 of 74) at `d666b660f` (VAL-693) |
| 4 | first send | `run-tests` `4cb8bc8a4` (ls-remote equal to the pushed sha) | 2026-12-06T20:49:46Z | 17 requests, hashes equal `requests-sha256.tsv`; dispatcher 47700046204, jobs 47700090899 to 47700134295 (VAL-693). Re-send 1: `run-tests` `df5820ce4` at 2026-12-06T23:51:47Z after ledger VAL-695 (`d31bde5eb`); jobs 47718763893 (r4a) and 47718766672 (r6c) |

Left to the freeze ledger row VAL-692: S1 (release suite), S15 (planted-file lifecycle request), the S5 reading. Still open by evidence: S10 (pass runs at the freeze commit, request hashes), S8 per-run half.
