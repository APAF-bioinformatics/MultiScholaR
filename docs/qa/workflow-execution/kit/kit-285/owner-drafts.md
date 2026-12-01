# DRAFTS for the owner (corrected 2026-12-02 per the implementation audit A-01 to A-07; not decided, not final wording)

1. Guard sentence (DRAFT)
On Windows, the exact summing code sets the processor to extended precision (a 64-bit significand, the 80-bit arithmetic used on Linux) around each sum, checks that the setting took, stops with an error if it did not, and restores the previous setting afterwards. The guard verifies the setting, not the arithmetic. The eight threads observed in one probe run (seven of them DuckDB workers) and R's main thread in later runs were already at that precision; the guard has not been seen correcting a lowered setting.

2. Local-disk limit wording (DRAFT)
Windows: keep the project on a local NTFS disk. The writer publishes a table by a hard link, which USB drives, memory cards (FAT32, exFAT) and some network or synchronised folders do not allow. Keep the project folder path short, because the application's own folders add depth below it and a total path of 260 characters stops a step; if a step stops with a message about the path, move the project to a folder with a shorter path or enable Windows long paths.

3. Claim wording (DRAFT)
The DIA route runs on Windows with the same exact summing as on Linux. On GitHub's Windows runner, for both DIA workflows on the repository's synthetic test data, the rollup's summed quantities (both columns) are bit-identical (equal sha256 of their bytes) to those on Ubuntu 22.04 and 24.04. The recorded values of the GUI-entry DIA lanes (12,244 per job, mostly text and digests over values rounded to 10 significant digits) agree between Windows and Linux except for the state of the RUV covariates step, whose values agree to a largest relative difference of 6.58e-10; the limpa DPC quantification of the two builds differs by up to 7.83e-11 relative. The browser-driven lanes were compared by pass counts only.

4. Replacement for VAL-413's "DIA is verified on Linux only" (DRAFT)
DIA is verified on GitHub's Windows Server 2025 runner, from the application installed from the installer built in the same job, on the repository's synthetic test data, and on Linux. Both DIA workflows and the enrichment workflow complete. The rollup's summed values are identical to Linux's. The installed application's own launcher has not yet driven DIA (KIT-237), a desktop Windows 11 machine has not been used, and no real data has been used.
