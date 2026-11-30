# KIT-284: the journey stage's one guarded upload `journey-results` (VAL-421; amends VAL-412's "exactly four" to five)

Branch `kit-284` from origin/kit-237 (d976eec6b). Nothing under R/, tests/ or packaging/ changed. No run was dispatched. The workflow here is kit-237's: the stage and its steps exist on this branch, not yet on staging.

## What changed

`.github/workflows/distributable.yml` (line numbers of this branch):
- First commit (ca31b48c9): the k282 path test (line ~149) is written `"path: $" "{{ runner.temp }}/k282-encrypted"`, the same text as kit-282-fix 59e433a42, because kit-237 branched before that fix. Identical text, so the merge with staging is clean.
- Plan guard (lines ~120-165): five uploads; new `journey_ok` test (windows job, step name `journey-results`, `needs.plan.outputs.stage == 'journey'`, `steps.journey-check.outcome == 'success'`, `steps.journey-upload-check.outcome == 'success' }}`, `retention-days: 30 `, path suffix `path: journey-out/`); `journey_path` (exactly one line `path: journey-out/`); upload jobs must be `linux: windows: windows: windows:`. No contiguous expression opening appears in the guard's script text.
- `journey-check` (existing step, lines ~1513-1560): `html` is no longer a kept kind (it is withheld like any other type), and `workflow-diff.txt` and any file whose name contains `study_parameters` are withheld by name (moved to `journey-withheld`, listed in `withheld.tsv`).
- New step `journey-upload-check` (line ~1596): fails the job unless every file in `journey-out/` is `.png`, `.json`, `.tsv`, `.txt` or `.log`; at most 5 MB; a `.png` has the PNG header and nothing else does; no file starts like a program, archive or R data file (MZ, PK, gzip, 7z, Rar, ELF, `X\n`, `RDA`); none is `workflow-diff.txt` or a study-parameters copy; none (except png) holds the internal packages' names or a token shape (the journey check's own pattern: `fastduckdb|fastlimpadpc|fast_duckdb|fast_limpa_dpc|gh[pousr]_...|github_pat_...`); `steps.tsv`, `index.tsv`, `withheld.tsv` exist. It prints counts by kind and file names for problems, never a file's content.
- New step `journey-results` (line ~1631): `actions/upload-artifact@v4`, name `journey-windows`, path `journey-out/`, retention-days 30, if-no-files-found error; runs only if the stage is `journey`, `journey-check` and `journey-upload-check` succeeded. A Results row shows the upload check.
- The repository has no scan of its own for the distributable workflow's artifacts: `.github/run-tests/scan.R` is R and belongs to another workflow; the journey check's pattern (above) is the scan reused here.

## What the artifact can hold, and why none of it is built with the read token

Kinds: PNG screenshots (`*-terminal.png`, `*-chooser-*.png`); JSON records (notification and console records); TSV tables (`steps.tsv`, `index.tsv`, `withheld.tsv`, `inputs.tsv`, `known.tsv`, `e2e-summary.tsv`, `gui-entry-summary.tsv`, the verdict and criteria tables); text and log files (`verdict.txt`, `stop.txt`, `inner-fatal.txt`, `k237-libpaths.txt`, `*-tmp-before-summary.txt`, `*-tmp-after-*.txt`, the application's `app-*.log` and worker logs, `journey-driver.log`). They record what the running application showed and did; none is an installer, library, binary, `.rds`, `.exe`, `.dll`, archive or file of the bundle or the package tree (the upload check refuses each by kind, header and name). The run's internal packages are built with the read token only inside the bundle; no token-derived file is in this folder, and the token's shape and the internal packages' names are refused by content.

Withheld (kept withheld): `workflow-diff.txt`; the study-parameters copies (`*study_parameters*`), which name the internal packages; anything over 5 MB, of another type, or with a forbidden string, listed with its hash in `withheld.tsv` and moved to `journey-withheld` (not uploaded).

## Proof

`simulate-runner-guard.py` (this folder; stdlib) applies GitHub's expression substitution to every plan-job `run:` block (mapping in the script: `runner.temp` -> `/home/runner/work/_temp`, `github.event_name` -> `workflow_dispatch`, `github.event.head_commit.message` -> empty, `github.ref` -> `refs/heads/v0.9-staging`, `inputs.stage` -> `full`, `inputs.platform` -> `windows`, `inputs.parity_request` -> empty, `inputs.journey_request` -> `wl-example`, `inputs.encrypt_windows_installer` -> `false`, `env.X` -> the workflow's env value; anything else stops it), asserts that no expression opening is left in any script after substitution and none is in the guard's own text, then runs the guard on the original file. Output in `simulate-runner-guard.output.txt`: the guard passes on this file and fails on: journey retention removed, 14, 90; the journey path widened to the workspace, `runner.temp`, the app folder, `journey-out` (no slash) and `.`; the stage condition dropped; the `journey-check` clause dropped; the `journey-upload-check` clause dropped; `|| true`; a sixth upload; the journey upload moved to the linux job; the step renamed; and KIT-282's variants (retention removed, 14, 90; path `packaging/electron/dist`; `runner.temp`; pin changed; `|| true`; lifecycle clause dropped). Putting the 2026-11-30 contiguous expression back is reported as an error by the simulation.

## Not checked

- No run on a runner: neither the guard step nor the new PowerShell steps have run there (the sandbox has no PowerShell: the two steps are not parsed by PowerShell here; the workflow YAML parses).
- That the application's logs or the driver's files never contain the forbidden strings: if they do, the check fails the job loudly (a valid unfavourable result, not an instrument defect), and the owner decides.
- That the kinds list covers every file the driver writes (kit-233's `journey.R` is fetched at run time and not in this tree): an unlisted kind fails the check.
- Artifact size limits, and who can download a 30-day artifact on the public repository (anyone who can see the run).
- The guard is a check against honest edits in this file's own style (KIT-282 A05), not a control against someone with write access.
