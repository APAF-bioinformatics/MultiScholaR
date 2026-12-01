# FINAL wording, set by the owner on 2026-12-02 ("fine" to the four drafts, with the auditor's two changes to text 2 applied)

1. Guard sentence (FINAL, 2026-12-02)
On Windows, the exact summing code sets the processor to extended precision (a 64-bit significand, the 80-bit arithmetic used on Linux) around each sum, checks that the setting took, stops with an error if it did not, and restores the previous setting afterwards. The guard verifies the setting, not the arithmetic. The eight threads observed in one probe run (seven of them DuckDB workers) and R's main thread in later runs were already at that precision; the guard has not been seen correcting a lowered setting.

2. Local-disk limit wording (FINAL, 2026-12-02)
Windows: keep the project on a local NTFS disk. The writer publishes a table by a hard link, which USB drives, memory cards (FAT32, exFAT) and some network or synchronised folders may not allow. Keep the project folder path short, because the application's own folders add depth below it and a total path of 260 characters can stop a step; if a step stops with a message about the path, move the project to a folder with a shorter path or enable Windows long paths.

3. Claim wording (FINAL, 2026-12-02)
The DIA route runs on Windows with the same exact summing as on Linux. On GitHub's Windows runner, for both DIA workflows on the repository's synthetic test data, the rollup's summed quantities (both columns) are bit-identical (equal sha256 of their bytes) to those on Ubuntu 22.04 and 24.04. The recorded values of the GUI-entry DIA lanes (12,244 per job, mostly text and digests over values rounded to 10 significant digits) agree between Windows and Linux except for the state of the RUV covariates step, whose values agree to a largest relative difference of 6.58e-10; the limpa DPC quantification of the two builds differs by up to 7.83e-11 relative. The browser-driven lanes were compared by pass counts only.

4. Replacement for VAL-413's "DIA is verified on Linux only" (FINAL, 2026-12-02)
DIA is verified on GitHub's Windows Server 2025 runner, from the application installed from the installer built in the same job, on the repository's synthetic test data, and on Linux. Both DIA workflows and the enrichment workflow complete. The rollup's summed values are identical to Linux's. The installed application's own launcher has not yet driven DIA (KIT-237), a desktop Windows 11 machine has not been used, and no real data has been used.

Placed in: NEWS.md (texts 1 and 2, in the DIA-on-Windows entry), docs/methods-decision-ledger.md (text 4 in VAL-413's row in place of "DIA is verified on Linux only (KIT-134 D4)"; text 3 in VAL-478), outcome.md.
