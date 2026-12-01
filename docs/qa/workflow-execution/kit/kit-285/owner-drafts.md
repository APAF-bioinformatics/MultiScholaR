# DRAFTS for the owner (not decided, not final wording)

1. Guard sentence (DRAFT)
On Windows, the exact summing code checks, each time it runs, that the processor is calculating with full 64-bit precision, and stops with an error if it is not. In every test run, DuckDB's threads and R's main thread were already at 64-bit precision; the check has not been seen correcting a lowered setting.

2. Local-disk limit wording (DRAFT)
Windows: keep the project folder on a local disk. Paths are limited to 259 characters, and network drives and synchronised folders have not been tested.

3. Claim wording (DRAFT)
The DIA route runs on Windows with the same exact summing as on Linux. On the Windows test machine, the rollup's output file was byte-identical (same sha256) to the Linux files for both DIA workflows, and all other compared values agreed to a relative difference of at most 6.58e-10.

4. Replacement for VAL-413's "DIA is verified on Linux only" (DRAFT)
DIA is verified on Windows (GitHub's Windows runner, from a build of the branch) and on Linux: both DIA workflows and the enrichment workflow complete on Windows, and the rollup's output is identical on Windows and Linux. The installed Windows bundle itself was not used for these runs.
