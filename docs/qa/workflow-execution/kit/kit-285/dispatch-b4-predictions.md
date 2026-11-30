# KIT-285 dispatch (b) re-send combined with the Windows memory step (VAL-443): predictions, written before the dispatch

Dispatch: `gh workflow run distributable.yml --ref kit-285 -f stage=library -f platform=both -f k285_memory=true`, pin `d4e7c4e0`; the parse gate (`packaging/verify/parse-gate.py`, output in `parse-gate.expected.txt`, clean) was run before this commit.
- Lifecycle part: the predictions of `dispatch-b3-predictions.md` stand unchanged (every counted line on Windows and on Linux; outcome B's observation notes; D2 identical pages `623ffe202b1a2df3`).
- Memory part (Windows, after the internal check): the predictions of `prepared-requests.md` section 2 stand unchanged: the planted checks a, a', c, c', b, e PASS first; no leftover temporary file (`tmp_left` 0); the in-run sum() check "200 groups ... 0 raw and 0 normalised mismatches"
  (or "unavailable" with a reason: a defect of the check, an instrument fix); input hashes printed (predicted different from M1's); peaks above baseline within a factor of 2 of Linux's M1 figures; no threshold is set, the figures are reported and the owner judges.
- Cost: lifecycle part expected 1.7 core-hours (ceiling 4.0); memory part expected 3.0 (ceiling 4.5); together expected about 4.7, ceilings 4.0 and 4.5 per part as ruled (cap for further sends 16 core-hours).
- Stops: a counted lifecycle check failing for a reason that is not a defect of the check script, D2's rollups not identical, sums not equal to the exact values, the guard refusing: a RESULT, hand back. Memory: a refusal, failure or leftover temporary file from the product at a size that completes on Linux: a RESULT, hand back.

## Amendment before the re-send (run 46400065914 read)
Run 46400065914 (Windows 16.7 job-minutes, Linux read below): the lifecycle part ran to the end on both platforms and every counted line was ok, as predicted (see `dispatch-b4-record.md`). The memory step did not start: `pwsh -File ... -Arguments "work=...", "series=all"` bound the second argument as
a positional parameter of windows-clean-run.ps1 (a mechanics fault of the workflow step: the other steps call the script with `&`). Fixed in the memory step only (`&` instead of `pwsh -NoProfile -File`); the KIT-284 simulation passes and fails every tampered variant; the parse gate is clean.
The memory predictions stand unchanged.
