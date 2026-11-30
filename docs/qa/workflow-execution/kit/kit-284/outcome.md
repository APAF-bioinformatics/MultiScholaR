# KIT-284: the journey stage's one guarded upload `journey-results` (VAL-421; amends VAL-412's "exactly four" to five)

Branch `kit-284` from origin/kit-237 (d976eec6b). Nothing under R/, tests/ or packaging/ changed. No run was dispatched. The workflow here is kit-237's: the stage and its steps exist on this branch, not yet on staging.

## What changed

`.github/workflows/distributable.yml` (line numbers of this branch):
- First commit (ca31b48c9): the k282 path test (line ~149) is written `"path: $" "{{ runner.temp }}/k282-encrypted"`, the same text as kit-282-fix 59e433a42, because kit-237 branched before that fix. Identical text; it does NOT make the merge clean (see K284-02).
- Plan guard (lines ~120-165): five uploads; new `journey_ok` test (windows job, step name `journey-results`, `needs.plan.outputs.stage == 'journey'`, `steps.journey-check.outcome == 'success'`, `steps.journey-upload-check.outcome == 'success' }}`, `retention-days: 30 `, path suffix `path: journey-out/`); `journey_path` (exactly one line `path: journey-out/`); upload jobs must be `linux: windows: windows: windows:`. No contiguous expression opening appears in the guard's script text.
- `journey-check` (existing step, lines ~1513-1560): `html` is no longer a kept kind (it is withheld like any other type), and `workflow-diff.txt` and any file whose name contains `study_parameters` are withheld by name (moved to `journey-withheld`, listed in `withheld.tsv`).
- New step `journey-upload-check` (line ~1596): fails the job unless every file in `journey-out/` is `.png`, `.json`, `.tsv`, `.txt` or `.log`; at most 5 MB; a `.png` has the PNG header and nothing else does; no file starts like a program, archive or R data file (MZ, PK, gzip, 7z, Rar, ELF, `X\n`, `RDA`); none is `workflow-diff.txt` or a study-parameters copy; none (except png) holds the internal packages' names or a token shape (the journey check's own pattern: `fastduckdb|fastlimpadpc|fast_duckdb|fast_limpa_dpc|gh[pousr]_...|github_pat_...`); `steps.tsv`, `index.tsv`, `withheld.tsv` exist. It prints counts by kind and file names for problems, never a file's content.
- New step `journey-results` (line ~1631): `actions/upload-artifact@v4`, name `journey-windows`, path `journey-out/`, retention-days 30, if-no-files-found error; runs only if the stage is `journey`, `journey-check` and `journey-upload-check` succeeded. A Results row shows the upload check.
- The repository has no scan of its own for the distributable workflow's artifacts: `.github/run-tests/scan.R` is R and belongs to another workflow; the journey check's pattern (above) is the scan reused here.

## What the artifact can hold, and why none of it is built with the read token

Kinds: PNG screenshots (viewport, pane and element screenshots, `*-terminal.png`, `*-chooser-*.png`; the last WL' folder held 76 viewport, 76 pane, 12 element, 7 chooser and 5 terminal ones); JSON records (notification and console records and the `*-outputs.json` step records); TSV tables (`steps.tsv`, `index.tsv`, `withheld.tsv`, `inputs.tsv`, `known.tsv`, `e2e-summary.tsv`, `gui-entry-summary.tsv`, the verdict and criteria tables); text and log files (`verdict.txt`, `stop.txt`, `inner-fatal.txt`, `*-tmp-before-summary.txt`, `*-tmp-after-*.txt`, the application's `app-*.log` and worker logs, `journey-driver.log`). They record what the running application showed and did; none is an installer, library, binary, `.rds`, `.exe`, `.dll`, archive or file of the bundle or the package tree (the upload check refuses each by kind, header and name). The run's internal packages are built with the read token only inside the bundle; no token-derived file is in this folder, and the token's shape and the internal packages' names are refused by content.

Withheld (kept withheld): `workflow-diff.txt`; the study-parameters copies (`*study_parameters*`), which name the internal packages; anything over 5 MB, of another type, or with a forbidden string, listed with its hash in `withheld.tsv` and moved to `journey-withheld` (not uploaded).

## Proof

`simulate-runner-guard.py` (this folder; stdlib) applies GitHub's expression substitution to every plan-job `run:` block (mapping in the script: `runner.temp` -> `/home/runner/work/_temp`, `github.event_name` -> `workflow_dispatch`, `github.event.head_commit.message` -> empty, `github.ref` -> `refs/heads/v0.9-staging`, `inputs.stage` -> `full`, `inputs.platform` -> `windows`, `inputs.parity_request` -> empty, `inputs.journey_request` -> `wl-example`, `inputs.encrypt_windows_installer` -> `false`, `env.X` -> the workflow's env value; anything else stops it), asserts that no expression opening is left in any script after substitution and none is in the guard's own text, then runs the guard on the original file. Output in `simulate-runner-guard.output.txt`: the guard passes on this file and fails on: journey retention removed, 14, 90; the journey path widened to the workspace, `runner.temp`, the app folder, `journey-out` (no slash) and `.`; the stage condition dropped; the `journey-check` clause dropped; the `journey-upload-check` clause dropped; `|| true`; a sixth upload; the journey upload moved to the linux job; the step renamed; and KIT-282's variants (retention removed, 14, 90; path `packaging/electron/dist`; `runner.temp`; pin changed; `|| true`; lifecycle clause dropped). Putting the 2026-11-30 contiguous expression back is reported as an error by the simulation.

## Not checked

- No run on a runner: neither the guard step nor the new PowerShell steps have run there (the sandbox has no PowerShell: the two steps are not parsed by PowerShell here; the workflow YAML parses).
- That the application's logs or the driver's files never contain the forbidden strings: if they do, the check fails the job loudly (a valid unfavourable result, not an instrument defect), and the owner decides.
- That the kinds list covers every file the driver writes (kit-233's `journey.R` is fetched at run time and not in this tree): an unlisted kind fails the check.
- Artifact size limits, and who can download a 30-day artifact on the public repository (anyone who can see the run).
- The guard is a check against honest edits in this file's own style (KIT-282 A05), not a control against someone with write access.

## Audit repairs (AUDIT-KIT-284-impl-20261130)

### K284-01: a zero-byte file
`journey-upload-check` read the first bytes with `$bytes[0..7]`, which yields nothing for an empty file and then reached a method call on `$null`; the last WL' run's `journey-out/` held 12 empty logs, so the first run would have failed the check. The step now takes `$n = [Math]::Min(8, $bytes.Length)` and uses `[Convert]::ToHexString($bytes, 0, $n)` and `[Text.Encoding]::ASCII.GetString($bytes, 0, $n)`, which return '' for an empty file. The whole step was re-read for other places where an empty file, an empty folder listing or `$null` reaches a method call under `$ErrorActionPreference = 'Stop'`: `ReadAllBytes` of an empty file returns an empty array (not null); `Latin1.GetString` of it returns ''; `$bytes[0]` is guarded by a length test; `$kinds[$ext]` is cast through `[int]`; an empty folder listing is an empty array and fails on the three required names. A zero-byte file of an allowed kind is ACCEPTED (an empty log is evidence that the log was empty); it is counted in `KIT284 files by kind` and listed in `index.tsv` with the sha256 of the empty content.

### K284-02: the merge
Merging kit-284 into staging (with kit-237) conflicts in `distributable.yml`, next to the VAL-420 line that both sides changed identically, and in the ledger. Rule at the merge: resolve toward kit-284; the merged `distributable.yml` blob must equal the kit-284 branch head's blob (compare `git rev-parse <merged>:.github/workflows/distributable.yml` with the same for kit-284's head); and `simulate-runner-guard.py` is re-run on the merged file, because a hand-merged guard is the situation of the 2026-11-30 defect. The ledger rows are kept from both sides.

### K284-03: the artifact list
The paragraph above is corrected: the screenshot kinds and the `*-outputs.json` records are named, and `k237-libpaths.txt` is removed from the list because it stays in the run folder (only `*.log` files are copied from there into `journey-out/`).

### K284-05: links
`journey-upload-check` fails on any reparse point (symbolic link, junction) inside `journey-out/`, before the container skip, because upload-artifact follows links and would upload what they point at unchecked. Nothing known creates one.

### K284-04: the upload is bound to index.tsv
The application's R process writes its output straight into `journey-out/app-<label>.log`, and after an abnormal end (a step timeout) a surviving process could write after `journey-check` scanned the file. `journey-upload-check` now reads `index.tsv` (written by `journey-check` after it withheld and scanned) and fails the job for any file that is not listed there or whose sha256 differs. The only exempt file is `index.tsv` itself, because it cannot hold its own hash; `steps.tsv` and `withheld.tsv` are listed in `index.tsv` (as in the recorded WL' folder) and are checked like every other file, so they are not exempt.

### K284-06: the content tests
The forbidden-pattern match now removes NUL bytes first (so UTF-16 text cannot hide a name) and is applied to the png files' bytes too, decoded as Latin-1 (compressed image data will not match by chance; text appended to a png would). R data headers refused: `RDA`, `RDB`, `RDX` (uncompressed `save()`), and `A` or `B` or `X` followed by a line feed (ASCII and binary RDS/xdr), besides the gzip header already refused.

### K284-08: the ledger row draft
Corrected: VAL-412's own words are quoted ("exactly this one upload path besides the snapshot scores and the parity results"; four is the guard's count), the basis for "nothing built with the read token is in it" is stated (the token only in the two library-install steps' environment; nothing copied from the bundle into `journey-out/`), and the residual is stated (logs can quote a call from inside an internal package without naming it; the public job log already carries that class).

## After the repairs
The simulation was re-run on this file (`simulate-runner-guard.output.txt`): the guard passes and all 23 tampered variants fail, plus the 2026-11-30 contiguous-expression case reported as an error. The simulation covers the guard only; the PowerShell steps are still unrun and unparsed (no pwsh here).

### K284-09: `journey-check` has the upload check's content tests
`journey-check` (the step that withholds) now also tests, for every file of 5 MB or less: starts like a program (MZ, ELF); a `.png` without the PNG header (an empty `.png` included); a PNG header under another extension; an R data start (`A`, `B` or `X` and a line feed, or `RDA`, `RDB`, `RDX`, matched case-sensitively); and the forbidden-name match after NUL bytes are removed. The same `-cmatch` is used for `RD[ABX]` in `journey-upload-check`. A file that fails any of these is moved to `journey-withheld` on its own and listed in `withheld.tsv` with its reason (`program`, `png without the PNG header`, `PNG under another name`, `R data`, `forbidden string or token shape`). `withheld.tsv` is still written before `index.tsv`, which therefore still lists `withheld.tsv`; the plan guard block and the upload step list are unchanged.

Predicted effect: before, such a file stayed in `journey-out/` and made `journey-upload-check` fail the job (nothing uploaded); now it is withheld alone and the rest is uploaded. `journey-upload-check` can then fail only for a link, for a file added or changed after `journey-check` (not listed in `index.tsv`, or a different sha256), or for a missing `steps.tsv`/`index.tsv`/`withheld.tsv`; its own content tests remain as a second layer. Not run: the step is still unparsed and unrun. The runner-substitution simulation was re-run on this file: the guard passes and all 23 tampered variants fail, plus the contiguous-expression case reported as an error.

## Merge record (coordinator)

Merged to `v0.9-staging` on 2026-11-30 as its own merge commit, after the KIT-237 journey stage (VAL-425); ledger row VAL-426. Before the merge: a dispatch of stage journey on `kit-284` at bb9225cb (run 46349729408): the plan guard step passed (five uploads) and the plan refused with "stage journey runs only by dispatch on run-k237-journey"; nothing was built. At the merge: the workflow conflict was resolved toward kit-284; the merged `distributable.yml` blob is f7f499c208f7ed8a04a6ed3119f1e24bddd55c76, equal to the branch head's; this folder's simulation passes on the merged file (exit 0); five upload steps; the YAML loads. Not yet run anywhere: the PowerShell of `journey-check`'s new tests and of `journey-upload-check`; the first journey run with the upload is its test.
