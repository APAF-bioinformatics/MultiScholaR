# KIT-282: the Windows installer leaves the runner only encrypted to the laptop-only key (VAL-410)

Branch `kit-282` (first commit 8d60a3416; audit repairs A01-A08 follow, one commit each) from origin/v0.9-staging f0372ba1e. Nothing under R/, tests/ or packaging/ changed. No run was dispatched.

## What changed

- `.github/k158/install-public.pem`: copied byte for byte from origin/run-k158-install (4096-bit RSA public key). sha256 `4a2d0278ac674c2e7013f5dedfadd6c592b1c3e71111a91ab98591a0e8553401`.
- `.github/workflows/distributable.yml`:
  - lines 52-55: dispatch input `encrypt_windows_installer` (boolean, default false).
  - line 95: plan output `encrypt_windows`.
  - lines 109-137: plan guard. Uploads in the file must be exactly 4: 1 in `snapshot`, `parity-results` in linux and in windows (unchanged conditions), and one `k282-upload` in windows whose `if` must contain the encrypted-run flag, `k282-check`, `lifecycle` and `e2e` success (and, after the audit repairs, retention-days 1 and the key pin; line numbers in this section are those of the first commit, the repairs below supersede them), whose path must be `${{ runner.temp }}/k282-encrypted` (exactly one such path line). An extra upload step, or an edit to the k282-upload's condition, retention or path in this file's own style, fails the plan (see A05 for what it does not cover). The row-reading awk now records the job at the upload step (previously the snapshot upload was attributed to the next job; harmless there because of `grep -v`).
  - lines 146, 172-178, 184: the plan step reads the input; when true it requires a dispatch with stage full and platform windows (else the plan fails), and emits `encrypt_windows`.
  - line 739: Windows job name says nothing is uploaded unless the option is on.
  - lines 992-1052: step `k282-encrypt` (after the path-length check, before the install step that deletes the installer) and step `k282-check`.
  - lines 1171-1182: step `k282-upload` (after the e2e step, the decision step and `k282-check`; `actions/upload-artifact@v4`, name `kit282-windows-installer-encrypted`, retention-days 1, compression-level 0, if-no-files-found error).
- `docs/methods-decision-ledger.md`: draft row `VAL-412` after VAL-410.
- NEWS: no line (NEWS does not record the Linux exception).

## Decrypt on the laptop (private key at its known path, not read here)

Download the artifact `kit282-windows-installer-encrypted` (two files), then:

```
K=~/.config/multischolar-install/k158-private.pem
openssl pkeyutl -decrypt -inkey "$K" -pkeyopt rsa_padding_mode:oaep -pkeyopt rsa_oaep_md:sha256 \
  -pkeyopt rsa_mgf1_md:sha256 -in passphrase.rsa | tr -d '\r\n' > passphrase.txt
openssl enc -d -aes-256-cbc -pbkdf2 -iter 200000 -pass file:passphrase.txt \
  -in MultiScholaR-Setup-<version>.exe.enc -out MultiScholaR-Setup-<version>.exe
shred -u passphrase.txt
sha256sum MultiScholaR-Setup-<version>.exe
```

Compare the hash with the log line `KIT282 SHA256 <hash>` of step "KIT-282: the installer's sha256; ..." in the run (logged before encryption). Then delete the artifact from the run (retention is 1 day).

## Checks made here (no run)

- YAML parses. The plan guard, extracted and run on the file: passes as written; fails with an extra upload step; fails when the `k282-upload` condition is weakened (`|| true`).
- The plan step, extracted and run: `full`/`windows`/true gives `encrypt_windows=true`; false and empty give false; `full`/`both`/true and `library`/`windows`/true fail.
- The scheme (random passphrase, `enc -aes-256-cbc -pbkdf2 -iter 200000`, RSA-OAEP sha256 of the passphrase) round-tripped with OpenSSL 3.6.5 on Linux using a throwaway key pair made for the test, not the owner's key. `passphrase.rsa` is 512 bytes; the encrypted file begins `Salted__`.

## Not checked

- The PowerShell steps have not run on a windows-2025 runner: the openssl locations under Git for Windows (`mingw64\bin`, then `usr\bin`), how that build handles Windows paths, and the `k282-check` size (512 bytes) and header tests are untested there.
- The upload and the decrypt of a real runner-built installer on the laptop.
- That the installer stays under the artifact size limits.

## Audit repairs (AUDIT-KIT-282-impl-20261130)

### A01: the guard checks the retention
The rows awk now reads `retention-days:` and the k282 test requires `retention-days: 1 ` (path stays the last field). Run on the file: it passes as written and fails when the retention is removed, set to 14 or 90, with a second plaintext upload step, with the step path `packaging/electron/dist`, and with the whole `${{ runner.temp }}`.

### A02: the key is pinned
`k282-encrypt` converts the committed public key to DER, logs `KIT282 key SPKI sha256 <hash>` and throws unless it equals `c8b2e9c68efd5b60baa9bb53cbb19e39511add10d484ac46cebcd68e566e4787` (checked here against the committed PEM with local openssl before it was written). The plan guard requires that `if ($fp -ne '...') { throw` line exactly once (anchored pattern); it fails with the pin removed or changed.

The owner confirms the fingerprint once, on the laptop, against the PUBLIC key file and against the private key's public half:
```
openssl pkey -pubin -in .github/k158/install-public.pem -outform DER | sha256sum
openssl pkey -in ~/.config/multischolar-install/k158-private.pem -pubout -outform DER | sha256sum
```
Both must print `c8b2e9c6...4787`. The PEM file's own sha256 (`4a2d0278...`) is for the LF file; a Windows checkout with CRLF line endings has another file hash, but the same SPKI fingerprint, which is why the pin is on the SPKI.

### A03: the passphrase's line ending
A native Windows openssl may write the passphrase with CRLF, so the decrypted passphrase can end in a carriage return, which makes `enc -d` fail with "bad decrypt". The decrypt command above therefore pipes the passphrase through `tr -d '\r\n'` (it works for LF, CRLF and no line end). The step logs `KIT282 passphrase file N bytes` (65 = LF, 66 = CRLF) and nothing else about it.

### A04: what the upload requires (coordinator's ruling)
`k282-upload` runs only if `k282-check`, the lifecycle and the e2e lanes succeeded. The GUI-entry lanes and the figure-path steps are not conditions. A step `k282-decision` before the upload prints, in the log and the step summary, the upload gate (lifecycle and e2e) and the lanes result as `lanes: passed` or `lanes: <outcome>: N` (N = distinct rows of `lane-failures.tsv`, or n/a). The plan guard's required condition text is: encrypt flag, `k282-check`, lifecycle, e2e (the lanes clause is gone). The owner reads the job conclusion, that line and the Results table before passing an installer on.

### A06: the folder check sits directly before the upload
`k282-check` is unchanged and now runs directly before `k282-upload` (after the install, lifecycle and lanes), so the folder is validated at upload time.

### A08: the option is accepted only on the release line
The plan step refuses `encrypt_windows_installer` unless the dispatched ref is `refs/heads/$RELEASE_LINE` (the workflow's existing `RELEASE_LINE` variable, v0.9-staging). The first option-on run therefore happens on v0.9-staging after this branch is merged. Before passing an installer on, the owner checks the run's ref and head SHA (and that the artifact and the `KIT282 SHA256` line come from the same run): the encryption gives confidentiality, not authenticity.

### A07: `openssl rand` inside the `try`
A partly written passphrase file from a failed `rand` is now overwritten and deleted by the `finally` block like any other.

### A05: what the plan guard is, and is not
The guard catches honest edits written in this file's own style: a changed number or placement of `actions/upload-artifact` steps, and a changed name, condition, retention, path or key pin of the k282 upload. It is not a control against someone with write access, who can change the guard and the upload in the same commit. Edits that, on scratch copies, the auditor found to pass it:
- a prefixed `always() || ...` on the k282-upload `if`;
- an extra plaintext upload written `uses: "actions/upload-artifact@v4"` or with a tab after `uses:`;
- a third-party upload action;
- a `run:` step that sends a file over the network;
- `Swatinem/rust-cache`;
- `actions/setup-node@v5`, which caches automatically.
Quoted or aliased `uses:`, local composite actions and reusable workflows are also outside it, and it runs from the file at the dispatched ref. Most of these gaps pre-date KIT-282 (staging's guard uses the same patterns).

### A10: downloading the artifact
A download from the web page is a zip of the two files (stored, not compressed): `unzip kit282-windows-installer-encrypted.zip`. `gh run download <run-id> -n kit282-windows-installer-encrypted` unpacks them directly. Then use the decrypt commands above.

## For the owner
- The read token (`DEPS_READ_TOKEN`) is a repository secret with no environment, so anyone with write access can already read it from any branch's workflow. Moving it to an environment with a deployment-branch policy and a required reviewer is the real hardening. It is the owner's decision and not part of this ticket; none of the guards here is a control against a writer.
- Actions are pinned by major tag (`upload-artifact@v4`), not by SHA. This pre-dates KIT-282.
- The decision of VAL-410 stands: the installer is uploaded only encrypted to the laptop key, for one day; delete the artifact after download.

## Checks after the repairs (local, no run)
- Guard on the file as written: passes. It fails with: retention removed, 14, 90; path `packaging/electron/dist`; path `${{ runner.temp }}`; the key pin changed; the upload condition weakened with `|| true`; a second plaintext upload step.
- Plan step (extracted and run, option on/off): `full`/`windows`/true on `refs/heads/v0.9-staging` gives `encrypt_windows=true`; false and empty give false; true on `refs/heads/kit-282` fails; true with platform both, platform linux or stage library fails; options off on any ref (stage library/full/container, platform both/windows) pass with false.
- The decrypt pipeline with `tr -d '\r\n'` recovers a passphrase written with CRLF (throwaway key).
- Because of A08 the command that produces the installer is, after the merge: `gh workflow run distributable.yml --ref v0.9-staging -f stage=full -f platform=windows -f encrypt_windows_installer=true`.

## Merge record (coordinator)

Merged into `v0.9-staging` on 2026-11-30 by `git merge --no-ff origin/kit-282` (d68db91c) onto 18c9b0e8, after the audit's closure verdict MERGE. The ledger was resolved by keeping staging's rows and inserting this ticket's row after VAL-411 as VAL-412. Staged changes outside `docs/`: `.github/k158/install-public.pem` (new) and `.github/workflows/distributable.yml`; nothing under `R/`, `tests/` or `packaging/`. No test run was made for this merge (workflow and records only). Nothing was dispatched with the option on: that first run is made on the release line when the owner is ready to download within the one-day retention. The workflow cancels a run in progress on the same ref, so no other distributable run may be dispatched on the release line while it runs.

## 2026-11-30 (later): the plan guard failed on a real runner; repair on kit-282-fix

**Defect.** After the merge (082b8abe) every distributable dispatch stopped in the Plan job at "No cache and no upload from a build job" (run 46336212496). GitHub replaces every `${{ ... }}` expression in a `run:` text before the shell runs it. The guard's k282 path test, `substr(...) == "path: ${{ runner.temp }}/k282-encrypted"`, therefore arrived as `"path: /home/runner/work/_temp/k282-encrypted"`, which never matches the file's text (the file holds the literal `${{ runner.temp }}`). `k282_ok` was 0 and the guard failed.

**Why the local checks and the audit missed it.** Both ran the extracted `run:` text unexpanded, in a shell; neither applied GitHub's expression substitution.

**Where a `${{` sits inside the guard's `run:` text (the guard is lines 109-138; the plan step's own env block with `${{ inputs... }}` is outside the script text):** only one place, the k282 path test (line 132 on staging, 082b8abe). The line below it, `k282_path="$(grep -cE '^ +path: \$\{\{ runner.temp \}\}/k282-encrypted$' ...)"`, is NOT substituted: the text `\$\{\{` has backslashes between the characters, so the contiguous `${{` never occurs. The condition strings (`needs.plan.outputs.encrypt_windows == 'true'`, `steps.k282-check.outcome == 'success'`, ...) contain no `${{`, so they reach the shell as written. Staging's pre-existing parity checks were written without the token: the grep pattern `name: parity-results.*needs.plan.outputs.stage == 'parity'.*...path: val-out/parity/$` contains only `needs...`/`steps...` text and no `${{`, so they never had the problem; the one expression-bearing line was new with KIT-282.

**Repair.** The awk test compares against `"path: $" "{{ runner.temp }}/k282-encrypted"` (awk string concatenation), so no contiguous `${{` is written in the `run:` text; the compared string is still `path: ${{ runner.temp }}/k282-encrypted` (same 39 characters, same suffix test). `k282_path` is unchanged.

**Simulation.** `simulate-runner-guard.py` (stdlib Python) extracts the plan job's `run:` blocks, replaces every `${{ ... }}` as the runner does, and runs the guard (`bash --noprofile --norc -eo pipefail`) on the original file. Mapping: `runner.temp` -> `/home/runner/work/_temp`; `github.event_name` -> `workflow_dispatch`; `github.event.head_commit.message` -> empty; `github.ref` -> `refs/heads/v0.9-staging`; `inputs.stage` -> `full`; `inputs.platform` -> `windows`; `inputs.parity_request` -> empty; `inputs.encrypt_windows_installer` -> `false`; `env.X` -> the workflow's top-level env value; any other expression stops the script. Output in `simulate-runner-guard.output.txt`:
- staging's file (082b8abe): the guard FAILS (`0 guarded k282-upload`), reproducing the runner's failure.
- the repaired file: the guard PASSES, and fails for each tampered variant: retention removed, 14, 90; a second plaintext upload; path `packaging/electron/dist`; path `${{ runner.temp }}`; the key pin changed; `|| true` on the condition; the lifecycle clause dropped.
(The variants are run against the given file; against staging's file they fail for the same reason as the unmodified file, so only the repaired file's rows are evidence of strength.)

**Not shown.** The first real proof is the Plan job of the next dispatch.

## Merge record of the guard fix (coordinator)

The merged guard of 082b8abe failed on a runner (run 46336212496, 6 s, the Plan job; nothing built, nothing uploaded): the coordinator had merged KIT-282 without any step of it having run on a runner. The fix (kit-282-fix 59e433a4, one line) was read by the auditor (MERGE THE FIX) and, before merging, shown on a runner as the auditor required: run 46341886454 on `kit-282-fix` with `stage=full`, `platform=windows`, `encrypt_windows_installer=true`: the guard step printed "no cache, no artifact passed between jobs, no upload from a build job except the guarded parity-results and the encrypted Windows installer"; the plan step stopped with "encrypt_windows_installer is only accepted on refs/heads/v0.9-staging, not refs/heads/kit-282-fix"; the build jobs were skipped; the run has 0 artifacts. Merged into `v0.9-staging` on 2026-11-30 as VAL-420; staged changes outside `docs/`: `.github/workflows/distributable.yml` (one line).
