# KIT-285 dispatch (b), diagnostic rerun: record of distributable run 46392734665

`kit-285` at `8548b233`, pin `d4e7c4e0`, `stage=library`, `platform=both`. Conclusion: failure (counted checks; see below). Windows job 09:40:30Z to 09:51:34Z = 11.1 job-minutes, Linux 09:40:30Z to 09:54:29Z = 14.0:
25.1 job-minutes = 1.67 core-hours (predicted 1.9, ceiling 4.0). Instrument-fault line: 2 of 3 runs used.

## The readings (Windows; the main thread's x87 control word through the test entry; DuckDB on one thread)
EARLY (force, open, register, SET threads = 1, view, query): before forcing 0x037f; after forcing 0x027f; **after open_query_fast 0x037f**; after register 0x037f; after SET 0x037f; after the view 0x037f; immediately
before the query 0x037f; after the query 0x037f.
LATE (open, register, SET, view, then force): after open 0x037f; after register 0x037f; after SET 0x037f; after the view 0x037f; before forcing 0x037f; **immediately before the query 0x027f; after the query 0x037f**.
All words are 0x027f or 0x037f. The provider's sums are bit-identical to R's sum() in both variants (the 64-bit values). The plain D1 and its child R lines, the perturbed-hash refusal, and Linux's D1 are as before.

## Against the predictions
- Where the reset is: in EARLY the word is already 0x037f right after `open_query_fast()`, so opening the scope (the DuckDB engine's start-up, through the query library) restores 64-bit precision on the calling thread; not a DLL load (all DLLs were loaded by the preceding plain run).
- LATE: forced to 0x027f immediately before the query, back at 0x037f after it: **outcome (B)**: the query path itself re-establishes 64-bit precision on the calling thread. By reading alone the 53-bit state does not survive a query, so
  the guard cannot be exercised from R. (Not directly observed: the word at callback entry; with one thread, the word after the query is the word the guard restored, 0x037f, so the entry word of the last callback was 0x037f.)
  Claim for the owner's Methods wording, as the coordinator ruled for (B): "DuckDB's threads and R's main thread run at 64-bit precision; the guard verifies this in every callback and refuses otherwise; it has not been observed correcting a lowered thread."
- **A second finding, an invalid instrument assumption:** right after forcing the word to 0x027f (read back), R's own `sum(c(2^53, 1, 1))` still gave 9007199254740994, the 64-bit value, in both variants (predicted 9007199254740992). Nothing ran between the read-back and the
  `sum()`. So R's `sum()` in this build is not changed by the x87 precision control: either it does not accumulate in the x87 unit (a compensated or otherwise exact sum would do this), or R re-establishes the word on entering `sum`. Not established which.
  The counted check "the plant changes R's own sum() at once" therefore failed in both variants and is invalid as written. It also means "the same value as R's sum()" is a statement about R's sum() whatever its algorithm; the D2 rollup-versus-R-reference identity (output pages) remains the evidence on a real store.

## D2 failed this time: an error in my edited measure.R (instrument fault, found by reading)
The rollup children exited 1 (the filters passed). Cause: the new in-run `sum()` check assigned its page to a variable named `out`, which is also the JSON path argument, and the record was written after it. Fixed (the check now runs after the record is written, in its own `tryCatch`, with a differently named variable) and the child's output tail is printed on a failure. Not yet run.
