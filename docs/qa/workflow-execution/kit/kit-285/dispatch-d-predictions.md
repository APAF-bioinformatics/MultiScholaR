# KIT-285 dispatch (d): predictions, written before the dispatch

`gh workflow run distributable.yml --ref kit-285 -f stage=full -f platform=both` at the kit-285 head after `af88852d4` (re-pin to fast_duckdb main `b757f100`, the x87 test entry removed; the parse gate clean; fast_duckdb CI on `b757f100` read before the send).
Cost: expected 264 job-minutes (Windows 147 + Linux 117) = 17.6 core-hours, ceiling 396 = 26.4 per run; one run plus one correction (S-4). Not a lifecycle send: it falls under the ticket's line F, not the VAL-443 cap.
Predictions (from `prepared-requests.md` section 3, unchanged):
- Windows: the library and the internal checks as in dispatch (a) and (b) (every counted check ok; the memory step is off); the installer, lifecycle, then the lanes: GUI-entry `prot_dia` and `prot_dia_limpa` complete every step; the e2e lanes `proteomics-dia`, `proteomics-dia-limpa`, `proteomics-enrichment` pass 42, 86 and 98 expectations; the DPC engine recorded is `fastlimpadpc`;
  the execution record's writer is `fast_r`; `FPRINT ... LEAF` lines are printed for `prot_dia` and `prot_dia_limpa`.
- Linux (ubuntu-22.04, ubuntu-24.04): e2e lanes 42, 86, 98; the GUI-entry DIA lanes' differences from their stored oracles no larger than in run 45608074480 (`prot_dia` 24 discrete differences in 4 steps, `prot_dia_limpa` 6 digest differences, to be re-read); `FPRINT ... LEAF` lines printed.
- Comparison (`packaging/verify/compare-platforms.py` on the two jobs' lines, by the coordinator): leaves agree exactly or inside 1e-6 relative / 1e-9 absolute; discrete leaves identical; the rollup digests identical. The e2e DIA lanes are compared by pass counts only (stated limit).
- Stop (S-4): any discrete difference between Windows and Linux or a bit difference in a rollup digest; a compile or gate fault of the new code is a development matter; a RESULT is never re-run.
