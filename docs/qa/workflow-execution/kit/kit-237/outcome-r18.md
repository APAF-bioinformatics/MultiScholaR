# KIT-237 on branch kit-237: the WJ' driver, the hand-off H-1/H-2 and the re-binding (r1.8 work; nothing has run)

Status: declared, built, not run. No R was run (none on this machine). Nothing here is evidence of any Windows result;
the earlier records (WL 45637098269, WL' 45653739806, and the others) are on `origin/run-k237-journey` and are not copied.

## 1. STEP 0 (the implementer brief)

**Work item.** The journey code that the ticket says is owed before WJ' (ticket r1.7, "Owed before WJ'"), so that WJ' at the
release commit and a standalone WL' on today's staging are dispatched from the same code by a request file alone:

1. a WJ' entry point (`run: "WJprime"` in `journey-win.R`; `k237Main` ran only WL or WLprime);
2. KIT-261's H-1/H-2 hand-off in `k237StepNormOmic` (lipidomics and metabolomics), and "WJ' re-presses nothing";
3. the binding to the release commit as a parameter (section 2), and the journey stage on current staging's workflow.

**Files.** `docs/qa/workflow-execution/kit/kit-237/` (`journey-win.R`, `journey-route-omics.R`, `known.tsv`, this file,
`fetch-journey-log.sh`); `.github/workflows/distributable.yml` (stage `journey` only). Nothing under `R/`, `tests/`, `inst/`,
`packaging/`; no new dependency.

**Checks (no R).** The workflow parses as YAML; its upload guard region is byte-identical to staging's and the file still has
exactly the four upload steps; the request check (`jq`) is run on a valid and on invalid requests; the driver's new code is
read against `journey.R` at 76e4b519. PowerShell and R were not parsed (no `pwsh`, no R here): the audit reads them; the
first run is the parse.

**Exit.** Branch pushed, independent audit reads it, then the coordinator dispatches. This hand-back dispatches nothing.

**What the ticket (r1.7) says that is stale against staging today (2efeaa8a).** The ticket wins where it is still true; these
are the places where it is not.

| Ticket text | Today |
|---|---|
| 5.4: one admitted upload `journey-results`, guard count 4 uploads (snapshot, 2 parity, journey) | staging's guard (KIT-282, 082b8abe) allows exactly four uploads: snapshot, 2 parity-results, `k282-upload`. A fifth upload fails the plan job. The stage here has no upload; its checked tables are printed to the job log between marker lines (section 4). The ticket's E-2 alternative, with its stated loss: no screenshots for the blind review. |
| 5.4, E-1: the stage lives on the run branch only, never on staging | the stage is built on staging's workflow and works from either place; whether it is merged to staging is the coordinator's ruling (recommendation in section 4) |
| K1 (known.tsv): the enrichment download writes no archive on Windows, "KIT-241 not merged" | KIT-241 merged (VAL-258): at today's tree a kind-3 finding on S9.d is a finding, not a known defect; WJ' requires the archive to open (row WJ-3) |
| K14: the first press of "Run Normalization Pipeline" is refused "A step is still running" | KIT-261 merged (VAL-326, train 16): a refusal at S6.1 on first press is now a finding against the fix, unless the press met the residual race that H-1 closes |
| K13 (trx design keys): KIT-222 merged | unchanged (finding if seen) |
| OD-2 and section 12: Windows 11 named "only after KIT-052's manual install passes" | VAL-413: the runner evidence qualifies the installer; a tester's desktop install is an observation, not a gate. The paper's wording is the owner's (VAL-41); noted, not applied here |
| section 7/8: WL' is "sent once before the release commit" (the line spent on 45653739806) | a standalone WL' on today's tree is a new send of changed code (H-1/H-2, the WJ' entry): it needs the coordinator's budget ruling (open point 1) |
| the release commit "does not exist yet" | unchanged; the binding is a request field (section 2) |

## 2. The binding to the release commit is one request field

`commit_under_test` in the request file. The workflow computes the package commit as the merge base of the run branch's
head and `origin/v0.9-staging` (`packaging/package-commit.sh`, `package_commit_rule`), which is the last commit of the
release line merged into the run branch whenever the package source equals it. So:

1. Merge the commit to test (today staging's head; later the release commit) into `run-k237-journey`, with no change to
   `R/`, `inst/`, `src/`, `man/`, `data/`, `DESCRIPTION`, `NAMESPACE`, `packaging/` and `.github/` besides this branch's
   workflow.
2. Write a new request file under `docs/qa/workflow-execution/kit/kit-237/requests/` with `commit_under_test` = that
   commit, `journey_commit` = 76e4b519 (KIT-233's `journey.R`, on `origin/kit-233-journey`), `route_commit` = the commit
   of this branch (or its merge) that holds the route files, and the inputs' SHA-256 (as in the earlier requests).
3. The early check (the step after "The package commit") and the journey step's full check (commit under test against the
   installed `VERSION.json`, `packaging/` unchanged, `.github/` differing only in `distributable.yml`) stop the job before
   anything is launched if the request names another commit. The planted wrong commit still runs first (WL-0).

No commit hash is written in any R file or in the workflow (read at the head of this branch).

## 3. Declared before any run

### 3.1 The standalone WL' on today's staging (run `WLprime`, test mode, `e2e` false, `gui_entry` false)

Purpose: prove the instrument on the build the release will be cut from, with the repaired outbound probe (r1.7), H-1/H-2
in the lipid/metab S6.1 and the WJ' code present but not used. Decides: "instrument proven" for the route and driver files at
`route_commit`, on the tree merged. Bounds as declared for WL' (journey step 45 minutes, internal deadline 35). Ceiling 90
job-minutes (6.00 core-hours), expected 68 (4.53), as the ticket's WL' line (section 8); the last WL' took 69.

Expected, row by row (all as in 45653739806 unless said; "22 rows" are its passing rows):

| Row | Expected | May differ from 828dd105, and why |
|---|---|---|
| WL-0: commit check, planted wrong commit, test tools, Chrome, entry answers, launcher `process`, attach, firewall rules (40 programs, 0 unruled), `LongPathsEnabled` 0, `.libPaths()` bundle only, no `MSR-TEST-FEATURES` | pass | Chrome and the runner image may be newer (recorded); the installer is built from a newer tree |
| WL-0 outbound (probe repaired, r1.7): shell connected True; R's message "failed: ... cannot be opened"; case 1 (a DROP for R logged) or case 2 (no DROP in 60 s) | pass (cases 1 or 2); the DROP row `recorded` | first run of the repaired probe. Case 3 (R connected) is a result, reported before any citation. Cases 4 and 5 (no address, the shell did not connect, R's message not a connection failure) are instrument faults of the row (stop rule 8 in WJ'; here a re-send under VAL-54 with the three-run limit) |
| WL-2 refusal on a missing base directory, with `-terminal.png` | pass | none expected |
| WL-3 tree kill, S2 `crashed`, port refuses | pass | none expected |
| WL-4 (a), (b), (c) planted wrong outputs | pass | none expected |
| WL-5 digest and DOM signals agree, four routes | pass | a signal read by a text or stepper that a later ticket changed would show as `disagree`; the ids and message texts the routes read were found in `R/` with the same counts as at 828dd105 (checked by reading) |
| WL-D planted deadline; WL-M planted dialog 75 s | pass | none expected |
| WL-0u chooser, four routes (LFQ to S8, recorded not judged) | pass | none expected |
| Label-free S8 significant count | recorded (not judged); N2 tab equals file | 17 at 828dd105 (KIT-201); later trains (KIT-280/281 flags, KIT-211, others) may move it; a different count is not a defect and no label-free count from before train 8 may be cited |
| lipid/metab S6.1 | **complete on the first press, no `S6.1w` row**; a new observation "Run Normalization Pipeline disabled for N s" | at 828dd105 the first press was refused and the second (30 s later) completed. This is the H-1/H-2 prediction. If S6.1 is `refused` at the first press, the refusal is a finding against KIT-261 (K14) and, in WJ', ends the record |
| lipid/metab S5.4 "Analyze Internal Standards" | `refused` (known K12: no standards in the fixtures; the stop at `R/func_omics_qc_shared.R:335` is still there) and S5.5 completes | KIT-242 changed how an assay without standards is handled in the normalisation, not this stop |
| S5.1 intensity filter, S6.2 correlation filter | complete | KIT-217 adds two inputs (values per group 2, groups 1 at their defaults) and KIT-255 a notice when a sample is set missing; step counts and seconds may change; a warning in the `warnings` column is not a refusal |
| step seconds | within the earlier ranges (S6.1 lipid/metab 80 s at 828dd105) | tree and image changes |

Not predicted (named so they are not mistaken for results): the screenshot-level look of any page (no screenshots are
returned, section 4); wording changes of KIT-258/363 (not read by any criterion by reading).

### 3.2 WJ' (run `WJprime`, user mode, at the release commit)

Order in one job: lifecycle, GUI-entry lanes (`gui_entry` true), e2e lanes (`e2e` true), then one journey step: the four
evidence journeys in user mode (label-free, lipidomics, metabolomics, transcriptomics; one session each, the whole route),
then WL' in fresh starts on the same installed build with its own deadline. Request: `deadline_minutes` 105 (evidence),
`wlprime_deadline_minutes` 45, `timeout_minutes` 160; the plan step checks 105 + 45 + 5 = 155 <= 160 (J02: WL' measured 31.2
minutes at 828dd105, so 25 was too short; the four evidence journeys measured 19 minutes in total). 45 is to be adjusted
before the WJ' request to max(45, ceil(1.4 x the new standalone WL' session span)), and the figure recorded before the request. Ceiling 250 job-minutes
(16.67 core-hours), expected 128 (8.53), the ticket's WJ' line.

Per-step bounds (J06, ticket section 7): finding bound 10 minutes (a step over it is a kind-5 finding), hard wait 35 minutes
(2100 s, above the worker deadline of 1,800 s) in WJ'; WL and WL' keep a hard wait of 600 s.

Verdict rules (J03): the verdict file names the outbound case (1 to 6 of the six-case table; case 6 is classified by hand from
`environment-workflow.tsv`). Case 3 (the installed R reached the network) is a result, reported before any citation, never an
instrument fault. A failed WL-5 makes WJ' not citable until the coordinator rules (stop rule 1: user mode relies on DOM
signals). WL' not proven for any other reason is an instrument fault (stop rule 8).

Rules fixed here, as the ticket says: nothing is pressed twice (no "still running" re-press, no permissive value; a refused
step ends the route and is recorded; S9 is excepted); a failed step that is a real defect moves the release commit, a
failure from the run's conditions is named in the paper (VAL-223); WL' not proven makes WJ' an instrument fault (stop rule
8), not a result.

Rows judged per route, session `WJ-<route>` (declared now, not changed after the run):

| Row | Judged |
|---|---|
| WJ-1 | the record-quality rows of WL-1 for that session (every step has an outcome and seconds; the last action reached; at least one step ran in a worker process; every screenshot and JSON exists; the named files listed; N3 (and N1, N2 on label-free) computed; the S9 download recorded (label-free); the tab check; no progress modal read as terminal; the R log present) |
| WJ-2 | every step S1 to S8 and S10 is `complete`, except S9 and, on lipidomics and metabolomics, S5.4 (K12) |
| WJ-3 | label-free only: the S9 download is a zip that opens (KIT-241 merged) |
| WJ-4 | lipidomics and metabolomics: S6.1 is `complete` at its first press, with no `S6.1w` row; the seconds the button was disabled are recorded |
| WJ-5 (J04) | judged: no finding of kind 2 to 6 (and no D-1) in a WJ session. Expected findings and no others: label-free S9 kind 1 (the offline refusal) and lipid_canonical and metab_lc S5.4 kind 1 (K12). Any other finding is reported to the coordinator and classified under VAL-223 before any citation |

The verdict file states both parts: the evidence rows (pass or fail, with the steps that were not complete) and the WL'
result at this commit.

Expected (prediction): all four routes complete S1 to S8 and S10; S9 on label-free refuses offline ("Enrichment needs protein
annotation and this project has none...") and its download opens as a zip holding only `enrichment_analysis_summary.txt`;
lipid/metab S5.4 refuses (K12); the label-free significant count is whatever the release tree gives (cited from this run
only).

## 4. How the stage is carried (the smallest change) and where

- Staging's workflow plus the stage `journey` only: a stage choice and a `journey_request` input, the plan step's request
  check, the early package-commit check, the changed `if:` of the GUI-entry, e2e and both figure steps, the journey step,
  the journey check step (it moves any file that fails its check out of `journey-out/`), and the journey log step. No upload
  step is added and no line of the plan guard is changed (`git diff` of that region against staging is empty; the file has
  the same four `upload-artifact` steps).
- Results: the journey log step prints each top-level `*.tsv` and `*.txt` of `journey-out/` and each application log's
  `MSR-` lines to the job log, between `@@@journey-table <name> <bytes> <sha256>` and `@@@journey-end <name>`;
  `fetch-journey-log.sh <run id>` cuts them out again. Screenshots and the notification and console JSON stay on the runner
  and are lost with it. The alternative that keeps them, a `journey-results` upload, needs a fifth guarded upload in the
  plan guard (an edit of the guard that KIT-282 just set); it is not made here.
- Recommendation (the coordinator rules): merge this branch's workflow to staging. The stage runs only by dispatch on the ref
  `run-k237-journey` with a committed request, so on staging it is inert; then the release commit's workflow is the tested
  workflow (the diff the ticket asks the paper to cite is empty, and a "stage full" build and the journey build use
  byte-identical build steps, which matters for VAL-413's "the installer is qualified by the runner evidence"), and each later
  merge of staging into the run branch stops conflicting on this file. If it is kept on the run branch instead, the run branch
  takes this branch's workflow (merging `kit-237` into `run-k237-journey` and resolving the file to this version) and the
  recorded workflow diff cites the difference.
- To dispatch on the run branch: merge staging's head and then this branch into `run-k237-journey` (the run branch's older
  copy of the workflow, with its own upload and guard, is replaced by this version);
  commit the request; `gh workflow run distributable.yml --ref run-k237-journey -f stage=journey -f platform=windows
  -f journey_request=<request name>`; one dispatch at a time (stop rule 7).

## 5. Not checked

PowerShell of the stage and R of the driver were not parsed or run. That the `@@@` markers survive Windows log timestamps in
`fetch-journey-log.sh` (written for the log format `gh run view --log` gives; first use will show). That the H-1/H-2 wait
removes the first-press refusal on a Windows runner (the prediction above). Whether the runner's firewall log gives case 1
or case 2 for the repaired probe. That `origin/kit-233-journey` stays published (the job fetches `journey.R` from it by
commit).

## 6. What is built (r1.8) and the dispatch, not made

Built on this branch, by commit: the journey files of `run-k237-journey` b31421bb unchanged (aa263480; copied, not
cherry-picked, because the run branch's history is merges and run records); this file (ba37ab7b); the stage on staging's
workflow (26dec463); the driver (73f8790a: `run: "WJprime"`, `k237WJprime`, `k237VerdictWJ`; `k237WaitRunEnabled` for
H-1/H-2; the second "still running" press switched off by `G$no_repress`; K1 and K14 re-read); `fetch-journey-log.sh`.

Checked locally (no R): the workflow is valid YAML; the plan job's guard step, run as written against this file, passes
and its text is identical to staging's; the plan step's bash parses; the request check accepts a valid WL, WLprime and
WJprime request and refuses the nine planted bad ones (a missing `wlprime_deadline_minutes` on WJprime, one on WL, a
total over the timeout, a bad run name, a command in a commit field); brackets balance in both edited R files.

**Dispatch, after the audit** (the coordinator merges staging's head, then this branch, into `run-k237-journey`; commits a
new request file with a name never used; the plan job refuses a reused name):

```
gh workflow run distributable.yml --ref run-k237-journey -f stage=journey -f platform=windows -f journey_request=<name>
gh run watch <id> --interval 60          # background
fetch-journey-log.sh <id> <empty folder>  # after the run
```

Standalone WL' on today's tree (J12: the name `wlp-20261126` is taken; this request is `requests/wlp2-20261130.json`), shaped as that file on the run branch with `run` "WLprime",
`commit_under_test` = the staging head merged, `route_commit` = this branch's head merged, `journey_commit`
76e4b519ba32490fa44cc788683f86dd8c0ac787, `mode` "test", `e2e` false, `gui_entry` false, `deadline_minutes` 35,
`timeout_minutes` 45, `test_features` false, the same `routes` and `inputs` (all ten SHA-256 are still in
`tests/testdata/e2e/manifest.json` at staging's head; the fixtures did not change since 828dd105).
Expected 68 job-minutes (4.53 core-hours), ceiling 90 (6.00), the ticket's WL' line; the last WL' took 69.

WJ' at the release commit: `run` "WJprime", `commit_under_test` = the release commit merged, `mode` "user", `e2e` true,
`gui_entry` true, `deadline_minutes` 120, `wlprime_deadline_minutes` 25, `timeout_minutes` 160, the four routes and the same
inputs. Expected 128 job-minutes (8.53 core-hours), ceiling 250 (16.67), the ticket's WJ' line (37 set-up + 16 + 16 + 160 + 3
+ 18 margin at the ceiling).

## 7. Open points for the coordinator

1. **Budget of a standalone WL' now.** The ticket's WL' line was one send (45653739806, spent, "not re-sent"). This send is
   changed code on a new tree (H-1/H-2, the WJ' entry), not a re-send of that run; it is not an instrument rerun of a
   defect either. It needs a ruling: a new line of 4.53 expected / 6.00 ceiling core-hours, or drop it and let the first
   proof of H-1/H-2 be WJ' itself (then a first-press refusal ends a route at the release commit, stop rule 4).
2. **Results without an upload.** The stage returns tables in the job log, not screenshots and not the per-step JSON. If the
   owner wants the screenshots for the blind review, a `journey-results` upload and a fifth entry in KIT-282's guard are
   needed (a guard edit, not made).
3. **Merge to staging or keep on the run branch** (section 4; recommendation: staging).
4. **trx S6.1** has no H-1/H-2 wait (the hand-off names lipidomics and metabolomics; transcriptomics has no entry figures,
   KIT-261 section 2). It follows the ticket; a refusal there would be a finding.
5. **`origin/kit-233-journey`** must stay published: `journey_commit` 76e4b519 is fetched from it by the job.
6. **The release commit's two Windows runs** (stage full with the encrypted upload on the release line; this stage on
   `run-k237-journey`) build the installer by the same steps, so with the stage on staging they run one workflow file.
7. Not mine, recorded: the ticket's R1 to R3 status and `AUDIT-KIT-237` closure of r1.7 were not re-read for this work.

## 8. Rulings of 2026-11-30 (coordinator, after AUDIT-KIT-237-r18-20261130)

(a) Budget line for the standalone WL' on today's tree: 4.53 expected / 6.00 ceiling core-hours, a new item for changed code
on a changed tree. Run 45653739806's outbound result STANDS ("not proven: a result"); it is not re-judged by this run. The
WL' inside WJ' still judges the outbound row (stop rule 8).
(b) The stage is merged to staging after the standalone WL' has run it on the run branch. The ticket's "nothing on staging"
(section 4, E-1) is superseded by this ruling.
(c) J05 (a guarded fifth upload for screenshots and per-step JSON) is not made now: it is its own audited change and touches
the owner's upload rule; the coordinator puts it to the owner. Until then the stage's results are the tables in the job log.
(d) A WJ' rehearsal on today's tree is allowed after the repairs (6.4 expected / 9.3 ceiling core-hours), as a separate
later dispatch on the coordinator's word; its result is never cited.

## 9. Predictions amended for the tree of 58347905 (merge train 40), declared before request wlp3-20261130

Request wlp2-20261130 (commit under test 165004f9) stopped in 6 s at the plan job's guard (VAL-420, run 46336212496): no
journey ran, nothing was judged and nothing is charged. The guard is fixed on staging (58347905). The same WL' is declared
again on that tree with the same deadlines (35 / 45) and the same rows as 3.1. What train 40 changed (KIT-277 VAL-417,
KIT-280 VAL-418) and what may therefore legitimately move, by reading only:

| Row or number | Expected on 58347905 | Why |
|---|---|---|
| every WL row (WL-0 to WL-5, WL-D, WL-M, WL-0u) | pass, as in 3.1 | no change touches the launcher, the driver's ids or the message texts the routes read (the changed R files were read by name: protein QC filter helpers, prot and omic design re-save, DA long format, DIA files, reports); the Run button's id and KIT-261 are unchanged |
| label-free S5.2 protein intensity filter (KIT-280 rule B: a value at or below the percentile now counts as present, only an absent value is missing) | step `complete`; the kept-protein count (N1, 394 at 828dd105) and the downstream label-free DA significant count (17 at 828dd105) may differ | the filter keeps proteins it removed before; recorded, not judged; no label-free count from an earlier tree is comparable or may be cited |
| label-free DA tables | one more column, `low_intensity_value` (TRUE when the protein is marked in either group of a comparison) | KIT-280 (c); N2 compares the tab with the saved table by exact contrast match, which does not read the column |
| label wording of the percentile input ("Low-intensity marking percentile (%)", new help texts) | not read by any route (the route uses ids and the tab title "Protein Intensity Filter", unchanged) | KIT-280 drafts |
| design save (KIT-277: a formula-only re-save asks, an organism-only re-save asks) | no question appears: each WL' session saves a design once, in a new project (a first save is not a re-save) | an unexpected dialog would be classified by the driver as a modal and recorded as a finding |
| S10.3 report | `complete`; the report's file names unchanged | the proteomics report templates changed text only (KIT-227/280 sentences) |
| lipidomics, metabolomics, transcriptomics numbers | as at 165004f9 | the changes are proteomics' filter and the shared design re-save, not the omics' filters or normalisation |

The ten input SHA-256 values are all still in `tests/testdata/e2e/manifest.json` (the fixtures are unchanged since
828dd105). The guard text on the merged file is byte-identical to staging's; the simulation of the runner's expression
substitution passes it, and no `run:` script of the plan job holds a `${{ }}` expression.

## 10. Declarations of 2026-11-30 (r1.9), committed before the code they declare

### 10.1 C1: H-1's duration in the S6.1 observation (audit C1)

Declared: the S6.1 observation of lipidomics and metabolomics begins "H-1 idle <reached|not reached: ...> after <s> s;" with
the seconds H-1 waited, then "last look: ... after <s> s; seen disabled for <n> s" as before. Reading rule, stated before
any run: "seen disabled for 0 (never)" together with an H-1 of several seconds means H-1 waited out the entry step and the
disable itself was not observed in the browser (the managed action's 50 ms poll keeps the session busy until the step ends,
inferred from `R/utils_workflow_execution.R:1001`); it does not show that KIT-261's disable is absent. An observation, never
a criterion.

### 10.2 C2: K14's rule (audit C2)

Declared, replacing K14's escape clause with the register's text: a refusal of the first press at S6.1 is a finding against
KIT-261 when the S6.1 observation shows the button never seen disabled; when it shows the button seen disabled and then enabled
before the press, the refusal is the residual race (an instrument fault of H-1/H-2); a button still disabled at 120 s is a
result (a slow step).

### 10.3 The WJ' rehearsal (never cited)

Purpose: run, once, on today's tree the code WJ' will run and that no run has run: user mode beyond S2 on lipidomics,
metabolomics and transcriptomics, label-free S9 and S10 in user mode, WJ-1 to WJ-5, `k237VerdictWJ`, `no_repress`, the 2100 s
hard wait, J01's empty-diff path (the stage is on staging, so the workflow diff is empty), and KIT-284's upload. Its result is
never cited. An instrument fault (mechanics, no judged result) is repaired before WJ'. A product finding (a step the
application refuses or a wrong output) becomes a ticket before the release commit (VAL-223). Request `wjr-20261130`:
`run` WJprime, `mode` user, `e2e` and `gui_entry` false, `deadline_minutes` 40, `wlprime_deadline_minutes` 45,
`timeout_minutes` 90 (40 + 45 + 5), `test_features` false. Budget (ruling 8 (d)): 6.4 expected / 9.3 ceiling core-hours
(96 / 140 job-minutes). Bounds as declared for WJ' (finding bound 10 minutes, hard wait 35 minutes).

Expected, by reading (not measured):
- the four evidence journeys about 22 to 25 minutes in total, WL' about 25, set-up about 30;
- rows as declared in 3.2: WJ-1, WJ-2 (S1 to S8 and S10 complete; S9 and, on lipid and metab, S5.4 excepted), WJ-3 (the
  label-free S9 download opens as a zip), WJ-4 (S6.1 complete at its first press on lipid and metab), WJ-5 (no finding of kind
  2 to 6 beyond the S9 offline refusal and the K12 refusals); the WL' rows as in outcome-r18.md 9;
- verdict.txt: the evidence line, "WL' at this commit: instrument proven", "outbound row: case 1 of the six-case table" (or 2),
  "WL-5 passed on every route", "WJ' may be read ..." (for a rehearsal: read, not cited);
- `workflow_diff_sha256` e3b0c442... (the empty file) and `workflow-diff.txt` listed in `withheld.tsv` by name (KIT-284), 0 bytes;
- label-free kept proteins and DA significant count recorded (400 and 19 at 58347905), not judged and not cited;
- S6.1 observation on lipid and metab: "H-1 idle reached after <s> s", seen disabled for 0 (never) or a few seconds.

What KIT-284's first upload must show (log lines, then the artifact): `KIT284 files by kind: ...` listing .json, .log, .png, .tsv,
.txt counts; `KIT284 check ok: K files, all of the declared kinds` with K = the number of data rows of `index.tsv` plus 1
(`index.tsv` lists every file but itself); no line containing "a link", "not listed in index.tsv" or "changed since index.tsv
listed it"; the uploaded artifact `journey-windows` compared with `index.tsv` (every listed file present with the listed
SHA-256, no other file) by `compare-journey-artifact.sh`.

Added before the dispatch (the audit's rehearsal check, 2026-11-30, later):
(a) The upload-check prediction reads "no `KIT284 problem` line at all" (any such line fails the job and nothing is
uploaded); the three lines above are examples of it.
(b) A file of 0 bytes listed in `index.tsv` but absent from the artifact, with nothing else wrong, is read in advance as how
`upload-artifact` handles empty files: an instrument note for the comparison, not a KIT-284 failure (the WL' index lists 12
empty `*-trial_trial.log` files, so this case will occur if `upload-artifact` drops empty files); the comparison then treats
listed 0-byte files as optional and reports them by name.
(c) Optional, taken: every screenshot named in `review-index.tsv` is in the artifact.

## 11. WJ' declaration addenda (2026-11-30, after the rehearsal 46350747223 and its audit), committed before the WJ' request

### 11.1 The H-1 reading rule

"H-1 'not reached' after 15 s, then 'seen disabled for N > 0 s', then enabled" is the expected pattern when the entry step
outlasts H-1 (the rehearsal showed it on three of five observations, entry step about 15 s on that runner): the disable is
observed; neither an instrument fault nor a finding; "seen disabled" measures only the tail after H-1. H-2 (up to 120 s, on the
button's test id, visible and enabled) is the binding wait; H-1 only has to outlast the dispatch flush. H-1 is not changed.
K14 (C2) is unchanged: a refusal of the first press is judged by it.

### 11.2 What the WJ' verdict rests on, and what it does not

| Part | Role in the WJ' verdict |
|---|---|
| `verdict.txt` | WJ-1 to WJ-5 per route; WL' "instrument proven"; WL-5 on every route; the outbound case 1 or 2; the last line "may be read" |
| The P3 lifecycle step | success (`lifecycle_outcome` in `environment-workflow.tsv`): the installed application's own launch |
| The e2e lanes | pass at the expected counts (`e2e-summary.tsv`); required by section 12 and judged outside `verdict.txt` |
| Record integrity | `KIT284 check ok` with K = index.tsv rows + 1; no `KIT284 problem` line; `compare-journey-artifact.sh` exit 0; `fetch-journey-log.sh` every hashed table matching |
| The independent screenshot review (KIT-233 7.3) | done on the artifact from the review index derived by `derive-review-index.py` (11.4), differences from the driver recorded, before any citation |

Not resting on: the GUI-entry lanes (reported only, KIT-282 A04; their failures are R1's families and the re-record's, not
WJ''s); the label-free counts (recorded, cited from WJ' only); the figure-path steps (not run in this stage).

### 11.3 `wlprime_deadline_minutes` 45 confirmed

By the declared rule max(45, ceil(1.4 x the standalone WL' span)): the rehearsal's WL' part took 30.15 minutes (05:04:29Z to
05:34:38Z) and the standalone WL' 24.98 minutes; ceil(1.4 x 30.15) = 43, so 45 stands. Evidence 105 minutes (the rehearsal's
four journeys took 23.6), timeout 160.

### 11.4 The review index

`journey.R` at 76e4b519, `k233ReviewIndex` (line 544), keeps the `files` entries that match `\.png$`; every entry is
"<file> <sha256>", so the index it writes has never held a row (WL rerun 2, WL', the rehearsal). Not changed here. The index
is derived offline from the fetched tables by `derive-review-index.py <steps.tsv> <sessions.tsv> <artifact folder> [<out>]
[--sessions WJ-]` (columns screenshot, step, name, seconds, label "refused offline" on S9 of a user-mode session; no outcome or
message); it stops on a row it cannot parse, on a session missing from sessions.tsv, and on a listed screenshot that is not in
the artifact or whose SHA-256 differs. Proof on the rehearsal's tables (a test of the script only, never cited,
`wjr-46350747223/derived-review-index-test.tsv`): 167 step rows, 312 screenshots listed (152 in the four WJ sessions: 45
label-free, 39 lipid, 39 metab, 29 trx), all present in the artifact with their SHA-256. The artifact holds 332 PNG files; the 20
not listed are the 6 terminal and 14 chooser screenshots, which no step's `files` lists (the terminal ones are named in the
`terminal_screenshot` column, the chooser ones in the observations). Five planted bad inputs (a short row, a malformed entry, an
unknown session, a wrong SHA-256, a missing file) each stop the script with exit 1.

Note for KIT-233 (information; its file is not edited here): `k233ReviewIndex` should match `\.png ` (with the space, as
`k233Finding` does) or split each entry at its space; its review hand-off has been empty in every run since WL.

### 11.5 Pins before the WJ' request

`journey_commit`: the tag `kit-237-journey-76e4b519` (set). `route_commit`: 228a7af6, now on staging (5528005c). An annotated
tag on `run-k237-journey` at WJ''s dispatch commit, which the supplement cites. The release tag. Recorded automatically and
needing no pin: the runner image, Chrome, the shinytest2 version, the fixtures (taken from the commit under test).

## 12. The DIA journey routes (r1.10, 2026-11-30; VAL-429, KIT-285): declared before any request; the route code is WRITTEN, NEVER RUN

### 12.1 What and when

DIA on Windows is made by KIT-285 (VAL-429: the native precursor rollup and the fast Parquet writer are ported before the tag).
Until it merges, DIA on Windows refuses at the precursor rollup, so these routes cannot run. After it merges, WJ' drives DIA
and DIA with limpa through the installed application's own entry and the plain launcher's worker, in user mode, like the other
four journeys. Nothing in this section changes any route or row already declared.

**DIA with limpa is a workflow the user chooses in the interface**, so it has its own route `prot_dia_limpa`: the import page
carries the radio "DIA-NN workflow (choose before import)" (`R/mod_prot_import_ui.R:63-66`; choices `DIA` and `DIA_LIMPA`,
default `DIA`, `R/utils_omic_gui_config.R:2388-2390`); the server reads `input$dia_route %||% "DIA"`
(`R/mod_prot_import_server_helpers.R:294`), and the choice sets the workflow type (`R/utils_workflow_dia_sessions.R:879-884`,
`R/mod_prot_import_processing_helpers.R:135-140`). The two routes differ in their QC tabs (`R/utils_omic_gui_config.R:2305-2335`),
their normalisation (covariates), their DA and their report template; so one route does not stand for the other (VAL-429:
"DIA and DIA with limpa run the same routes" as on Linux, both lanes verified by KIT-285).

No workflow edit: both routes are in `journey-route-lfq.R`, one of the two route files the plan step's request check admits
(`journey-route-lfq.R`, `journey-route-omics.R`). For KIT-285's step 6b: nothing is needed from the workflow for these
routes; the fixtures are fetched with `tests/testdata/e2e` already, and the GUI-entry and e2e DIA lanes are KIT-285's one
guarded change.

### 12.2 The routes, by step (`journey-route-lfq.R`)

| Step | `prot_dia` (DIA, 8 samples WT/KO, contrast KO_vs_WT) | `prot_dia_limpa` |
|---|---|---|
| S1 | `k237StepHome` (tile `tile-proteomics`): the rendered default base directory kept | same |
| S2 | new `k237StepImportDia` (not journey.R's `k233StepImport`, which ticks the mixed-species box and passes raw fixture paths): the chooser in user mode on copies in the kept base directory, upload boxes in test mode; format left at Auto-detect (DIA-NN expected, else a kind-2 finding and DIA-NN chosen); `dia_route` left at its rendered value (recorded); the mixed-species box and the organism dialog at their rendered values (recorded) | the same step with the radio set to `DIA_LIMPA` before the import |
| S3 | `k233StepDesign`: groups WT, KO, contrast KO_vs_WT | same |
| S4 | `k233StepQc`, peptide QC, the seven actions in rendered order: Q-Value Filter, Protein Evidence, **Precursor Rollup (S4.3)**, Intensity Filter, **Sample Quality (S4.5)**, Replicate Filter, Imputation | four actions: Q-Value Filter, **Precursor Rollup (S4.2)**, Log2 Matrix, Peptide Accession Cleanup (no Sample Quality on this route) |
| S5 | protein QC: IQ Protein Rollup, Accession Cleanup, Protein Intensity Filter, Duplicate Removal, Protein Replicate Filter | DPC Quantification, Between-Sample Normalisation, Peptide Count Filter |
| S6 | `k233StepNormalisation`: S6.1 at the defaults, S6.2 the correlation filter (N1's shown counts) | `k237StepNormLimpa`: S6.1 at the defaults (its completion text is this route's "Normalisation stage ready (DIA with limpa)...", `R/mod_prot_norm_workflow_helpers.R:471-473`), S6.2 the correlation filter, S6.3 "Compute RUV-III Covariates" (the lane's order, `tests/testthat/helper-e2e-browser.R:1390-1404`) |
| S7 | `k233StepExport` (N1) | same |
| S8 | `k233StepDa` (N2 through `k237DaFile`) | same |
| S9 | `k237StepEnrichmentLfq`: the offline refusal, then S9.d's archive | same (recorded; its download is not judged on this route) |
| S10 | `k233StepSummary` (N3; N4 from the report sentence); report `DIANN_report.rmd` | same; report `DIANN_limpa_report.rmd` |

**Limpa QC completion (D1, the r1.10 check).** `k233StepQc` hard-codes the DOM signal "applied successfully", which only the
Q-value filter and the rollup emit. `prot_dia_limpa` therefore uses `k237StepQcLimpa` (the same loop), whose DOM signal for each
action is that action's own done text, a `message` notification: Q-Value Filter "Q-value filter applied successfully"
(`R/mod_prot_qc_peptide_qvalue.R:165`); Precursor Rollup "Precursor rollup applied successfully" (`mod_prot_qc_peptide_rollup.R:143`);
Log2 Matrix "Log2 peptide matrix calculated" (`mod_prot_qc_peptide_log2.R:99`); Peptide Accession Cleanup "Peptide accession cleanup
completed" (`mod_prot_qc_peptide_accession.R:110`); DPC Quantification "Limpa DPC quantification completed"
(`mod_prot_qc_protein_dpc_quant.R:109`); Between-Sample Normalisation "Between-sample normalisation step completed"
(`mod_prot_qc_protein_normalisation.R:102`); Peptide Count Filter "Peptide count filter completed"
(`mod_prot_qc_protein_peptide_count.R:98`) (each text read in its module file). `prot_dia` stays on `k233StepQc`, proven by KIT-233's
four Linux runs. S6.3's DOM signal is the success notification ("RUV-III factors appended as covariates" or "RUV-III correction
applied", `R/mod_prot_norm_workflow_helpers.R:256-257`, type message), not the summary text, which the error path also writes
(`:268-270`) (D2). After setting the radio, S2 reads it back and refuses if it is not `DIA_LIMPA` (D4).

Fixtures and manifest SHA-256 (`tests/testdata/e2e/manifest.json:41-45`, `:84-88`): `prot_dia`: `report.tsv`
dd4b01aad6205600a45632811a86ea0eb6e6e8695c1e0c7a5a1c61c1e80bf0e8, `proteins.fasta`
beb40a412d8850ad734fefee5747a9f54ce5b94097cfc4414e25a358634a0b32, `design.tsv`
2736cc543b29705761f215269e4e92acbad5779528d31ea42042ee4e62ee7b58; `prot_dia_limpa`: `report.tsv`
81f61cc63321d35b5cf6649c4c3537334347b68905281d3287db5467a7027a79, the same `proteins.fasta` and `design.tsv`.

### 12.3 Judged rows for the DIA sessions `WJ-prot_dia` and `WJ-prot_dia_limpa`

WJ-1, WJ-2 (S1 to S8 and S10 complete; S9 excepted; no other exception: there is no internal-standards step), WJ-3
(`prot_dia` only: the S9 download opens as a zip) and WJ-5 (no finding of kind 2 to 6), exactly as for label-free. New, declared
here before any request:

**WJ-6 (DIA routes only).**
(a) The precursor rollup (`Precursor Rollup`) and, on `prot_dia`, the sample filter (`Sample Quality`) each list a worker in
`steps.tsv`'s `workers` column and not "controller": the rollup and the sample filter ran in a worker process of the plain
launcher (closes KIT-285's worker gap, its step 5(f), on the installed application's own path). One row per step.
(b) The routes that ran are the native rollup and the physical sample filter, read from the product's own record. The record is
`analysis_record.json`, written by "Generate Report" (S10.3) with the study report (`exportWorkflowAnalysisRecordBundle`,
`R/utils_workflow_analysis_record.R:1426-1432`, called at `R/utils_workflow_summary.R:796`). Its `steps` list each step's
`operation` and `variant` (`R/utils_workflow_analysis_record.R:468-528`, set by `setWorkflowStepProvenance`,
`R/utils_workflow_dia_state.R:724`, from the registrations at `R/utils_workflow_operations.R:722-736`): the rollup is operation
`precursor_rollup`, the only variant `p14`; the sample filter is `minimum_peptides_per_sample` with variant `physical` as default.
The row passes when the record states variant `p14` for the rollup and, on `prot_dia`, `physical` for the sample filter. Only
these two values are read and written to the run's tables (the record's `software` part names the internal packages and the
KIT-284 check withholds the file). The routes' identity is therefore the record's, not inferred from completion.
**No automatic fallback exists on this tree (READ):** the native rollup refuses with class `dia_rollup_unavailable`
(`R/utils_workflow_dia_relational_rollup.R:8, 13, 57, 61, 72, 401`; reached from `R/utils_workflow_execution.R:2464`) and no
caller catches that class; the physical sample filter's writer refuses with `saved_entity_unsupported`
(`R/utils_workflow_saved_table_codec.R:205`, `workflowFastWriterInfo`) and does not switch to the arrow writer or another mode;
`computeDIAReferenceSampleFilter` takes the registered default variant (`R/utils_workflow_dia_qc_rollup.R:267`). The R reference
rollup of `kit-283` is not merged. **If no readable `analysis_record.json` is found after S10.3, (b) FAILS (D3)** and, because `analysis_record.json` is a named
file of S10.3 on both DIA routes, a missing record is also a kind-3 finding (WJ-5). The record is written on both routes (the
proteomics summary's record class is `DIAStateAdapter`, `R/utils_omic_gui_config.R:2181`, so `workflowSummaryRecords` is TRUE,
`R/utils_workflow_summary.R:340-342`; Generate Report calls `exportWorkflowAnalysisRecordBundle`, `:790-800`; a failed export is only a
warning, so Generate Report can still complete): a missing record after a complete S10.3 means the export failed, which is a
defect. "No automatic fallback exists" is the explanation of why the record's variants are the routes that ran, not a passing
substitute for the record.

K10 ("DIA routes refuse on Windows by design") is retired from KIT-285's merge: from then on a refusal at the rollup ("native DIA
rollup requires Linux x86_64 with 80-bit long double", class `dia_rollup_unavailable`) or at the sample filter's writer
(`saved_entity_unsupported`), or any refusal from the gate or the manifest look-up, is a finding against KIT-285, fails WJ-2,
and VAL-223 applies (a real defect moves the release commit). Stop rule 5 is rewritten: DIA is a declared route.

### 12.4 WL' additions

`WP5-prot_dia` and `WP5-prot_dia_limpa` (test mode to S8, with WL-5 and S8 reached) and `WPu-prot_dia`, `WPu-prot_dia_limpa`
(user mode to S2, WL-0u with 2 of 2 chooser selections), by listing the routes in the request. WL-0u wanted: 2 for every
route that imports a report and a FASTA (`K237_PROT_FILE_ROUTES`).

### 12.5 Deadlines, by the declared rule, and budgets (x 4 / 60 core-hours)

Estimates (by reading and from KIT-233's Linux L1, 372 s to S10): +7 minutes of WL' per DIA route (test mode to S8, user mode
to S2) and +8 of evidence per DIA route.
- WL': 30.15 (rehearsal) + 7 + 7 = 44.15 minutes; rule max(45, ceil(1.4 x 44.15 = 61.8)) = **62**. (DIA without limpa only: 37.15
  gives 52.01, so 53.)
- Evidence: 23.6 + 8 + 8 = 39.6 minutes expected. The journey step's cap is 160 (plan check), so evidence + 62 + 5 <= 160 gives
  at most 93; **90** (2.3 times the expected). (Without limpa: at most 102; 100.)
- WJ' request: `deadline_minutes` 90, `wlprime_deadline_minutes` 62, `timeout_minutes` 160: 90 + 62 + 5 = 157 <= 160.
- WJ' expected: 37.2 set-up + about 16 GUI-entry + about 16 e2e (the lane steps grow by KIT-285's DIA lanes; their figures are
  KIT-285's) + 39.6 + 44.15 + about 3 = about 156 job-minutes = 10.4 core-hours; ceiling 250 job-minutes = 16.67 core-hours (the
  ticket's, 37 + 16 + 16 + 160 + 3 + margin 18). The 300-minute job limit is reached only if both lane steps stall to their own
  timeouts (90 and 120 minutes) with the DIA lanes added; low risk, noted.
- **A DIA rehearsal on KIT-285's merged tree, before the release commit** (never cited): `e2e` and `gui_entry` false, six routes;
  `deadline_minutes` 60 (1.5 x 39.6), `wlprime_deadline_minutes` 62, `timeout_minutes` 130 (60 + 62 + 5 = 127 <= 130). Expected
  37.2 + 39.6 + 44.15 + about 3 = about 124 job-minutes = 8.3 core-hours; ceiling 37 + 130 + 3 + margin 10 = 180 job-minutes = 12.0
  core-hours. It is the cheapest place to find a DIA instrument fault, and the first run of user mode on DIA and of the ported
  pieces under the installed application's worker.

### 12.6 Ticket text revised (r1.10; section 25 of the ticket carries the replacement text)

Section 2.2's DIA row; section 4's "Not in scope: DIA on Windows (D4)"; section 12's "The DIA proteomics routes run on Linux only";
OD-1 (b)'s list of journeys (DIA and DIA with limpa added, VAL-414, VAL-429); `known.tsv` K10 and stop rule 5 (12.3). VAL-413's stated
limit "DIA is verified on Linux only" is lifted only when KIT-285's evidence and the WJ' DIA rows are both recorded.

### 12.7 To be read at KIT-285's merge, and not established

To be read at KIT-285's merge commit (they do not exist on Windows yet):
1. the files the rollup (S4.3 on `prot_dia`, S4.2 on `prot_dia_limpa`) and the physical sample filter (S4.5) leave in the project
   (none are named in the route's file list until then);
2. that the saved `analysis_record.json` from Generate Report carries `precursor_rollup` variant `p14` and
   `minimum_peptides_per_sample` variant `physical` on Windows as on Linux (the field names are READ at this tree; whether KIT-285
   changes them is not);
3. KIT-285's final names of the DIA lanes in the stage-full lane lists (their roles in WJ': e2e judged at expected counts, GUI-entry
   reported only);
4. whether KIT-285 changes the two refusal texts above (their classes are what the findings use).

Not established (no run exists): that the "Generate Report" step writes `analysis_record.json` under the DIA routes in the
journey (KIT-233's L records list no such file); the DOM signals of S6.1 and S6.3 on `prot_dia_limpa` in user mode (the completion
text of S6.1 is READ, the summary-text signal of S6.3 is not); the normalisation figures' names (S6.2) and the DA table's folder
and name on `prot_dia_limpa` (the DIA pattern is kept for S8.2; the S6.2 names are not named); whether the S9 offline refusal and
archive behave on the limpa route as on DIA (the lane omits enrichment); the step times on Windows (estimated from Linux).

## 13. The pre-port instrument run of the DIA routes (K10 in force), declared before its request (the r1.10 check, section 4)

**Purpose.** An instrument run of the DIA routes on today's tree, before KIT-285 exists on it: the first parse of the r1.10 route code
on a runner; the parts of DIA on Windows that KIT-285 does not touch and that have never run there (the native DIA import of a
DIA-NN report through the installed application in user mode with the chooser, the radio and the organism dialog; the design on 8
DIA runs; the QC actions before the rollup on the plain launcher's worker); and the K10 refusal at the rollup, met as declared.
**Never cited, not evidence; K10 is in force** (the commit under test does not contain KIT-285's merge commit). It cannot show
anything after the rollup (D1's repair included): that stays for the post-port rehearsal (12.5).

**Request** `wjdia-pre-20261130` (a new name): `run` WJprime, `mode` user, `e2e` false, `gui_entry` false, `test_features` false;
routes `prot_lfq`, `prot_dia`, `prot_dia_limpa` (`prot_lfq` is needed: `k237WLprime` builds WP1 to WPm on it, and it re-proves
label-free on the current tree); `deadline_minutes` 30, `wlprime_deadline_minutes` 45, `timeout_minutes` 80 (30 + 45 + 5 = 80
<= 160); `commit_under_test` 0081d5f9adabf6f9b1b3d7b718ec4acdec7d6978 (origin/v0.9-staging at the time of writing; the run branch
merges that commit); `route_commit` the commit holding D1 to D4 (named in the request file); `journey_commit` 76e4b519... (tag
`kit-237-journey-76e4b519`). Inputs, each SHA-256 checked against `tests/testdata/e2e/manifest.json` at that commit and against the
files' own bytes: label-free as in wjr-20261130; `prot_dia`: `report.tsv` dd4b01aad6205600a45632811a86ea0eb6e6e8695c1e0c7a5a1c61c1e80bf0e8,
`proteins.fasta` beb40a412d8850ad734fefee5747a9f54ce5b94097cfc4414e25a358634a0b32, `design.tsv`
2736cc543b29705761f215269e4e92acbad5779528d31ea42042ee4e62ee7b58; `prot_dia_limpa`: `report.tsv`
81f61cc63321d35b5cf6649c4c3537334347b68905281d3287db5467a7027a79, the same fasta and design.

**Expected rows. Every fail below is a declared, expected result of K10, not an instrument fault.**

| Session | Expected |
|---|---|
| `WJ-prot_lfq` | WJ-1, WJ-2, WJ-3, WJ-5 pass, as in the rehearsal |
| `WJ-prot_dia` | S1, S2, S3, S4.1, S4.2 complete; S4.3 (Precursor Rollup) `refused` with "native DIA rollup requires Linux x86_64 with 80-bit long double"; S4.4 to S10 `not_reached`; WJ-1 partly fails (last action not reached, no S9 download, N1 to N3 not computed); WJ-2 fails at S4.3; WJ-3 fails; WJ-5 passes (kind 1 only); WJ-6 (a) fails (the rollup refused); WJ-6 (b) fails (no record, D3) |
| `WJ-prot_dia_limpa` | S1, S2 (radio read back as DIA_LIMPA, D4), S3, S4.1 complete; S4.2 (Precursor Rollup) refused with the same message; the rest as for DIA; WJ-6 (a) fails |
| WL' | WL-0, WL-0u (label-free 2 of 2, DIA 2 of 2, limpa 2 of 2), WL-2, WL-3, WL-4, WL-D, WL-M pass ("instrument proven"); WL-5 passes on WP1; WL-5 FAILS on WP5-prot_dia and WP5-prot_dia_limpa ("S8 not reached"), expected, while the agreement strings of their pre-rollup steps must show only agree or dom_only |
| `verdict.txt` | "WL' ... instrument proven", "WL-5 not passed", "not cited": all expected |

**Instrument criteria** (a miss is an instrument fault, repaired before the post-port rehearsal): no `inner-fatal.txt`; no "driver
error while judging" row; the two DIA routes reach the rollup and are refused there with the K10 message; the pre-rollup steps
complete in user mode and agree in test mode (S4.1 of limpa, Q-Value Filter, by its own done text); the limpa radio is read back as
DIA_LIMPA; WL-0u passes on both DIA routes.

**Reading rule.** A refusal BEFORE the rollup, or a different message at the rollup, is a Windows DIA finding for KIT-285 (VAL-223
applies at the release commit; here it is reported at once). A driver or selector fault is an instrument fault.

**Budget.** Expected about 37 set-up + about 13 evidence (label-free 7; DIA and limpa about 3 each, to the refusal and its 60-s
grace) + about 21 WL' (WP1 to WPm about 9; WP5 for DIA and limpa about 3 each; WPu label-free to S8 about 5; DIA and limpa to S2 about
0.5 each) + 3 = about 74 job-minutes = 4.9 core-hours; ceiling 37 + 80 + 3 + 10 = 130 job-minutes = 8.67 core-hours; VAL-54
re-sends for instrument faults only. Hold-back: no merge into staging of commits already on the run branch from the dispatch until
the early-check line; one dispatch at a time.
