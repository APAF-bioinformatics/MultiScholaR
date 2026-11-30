# KIT-285 dispatch (b), diagnostic rerun (instrument run 2 of 3): predictions, written before the dispatch

Run 46389888150 showed that R's main thread, forced to 53 bits (0x037f to 0x027f) before the scope was opened, was back at 0x037f when R's own `sum()` ran after open, register and
`SET threads = 1`, and after the query. This rerun (`stage=library`, `platform=both`, same pin `d4e7c4e0`) locates the call that restores 64-bit precision and tests whether a 53-bit
state forced as late as possible reaches the provider's callbacks. Cost: expected 1.9 core-hours (about 28 job-minutes: Windows 14.5, Linux 13.5), ceiling 4.0. The provider and its wrapper are NOT changed.

## What is read (Windows only; Linux runs the plain D1 as before)
Variant EARLY (force, open, register, SET threads = 1, view, query) and variant LATE (open, register, SET threads = 1, view, then force 0x037f to 0x027f, query). With DuckDB on one thread every
callback runs on R's main thread. Words are read through the test entry after each call; R's own `sum(c(2^53,1,1))` is read at once after forcing (53-bit value 9007199254740992) and after the explicit restore (9007199254740994).
The word at callback entry cannot be read without instrumenting the provider (not done): with one thread, the word after the query is the word the guard restored, i.e. the entry word of the last callback.
(Whether R re-establishes the floating-point control word after loading a DLL: the DLLs are loaded before the forced sequence starts in this run, by the plain run that precedes it, so loading is not in the sequence;
the first call that loads anything in the sequence is none.)

## Predictions
| Reading | EARLY | LATE |
|---|---|---|
| before forcing | 0x037f | 0x037f |
| right after forcing | 0x027f; R sum() = 9007199254740992 | 0x027f; R sum() = 9007199254740992 |
| after open_query_fast | 0x037f if open resets it (the reset located here), else 0x027f | 0x037f (not forced yet) |
| after register_query_native_fast | follows the previous reading | same |
| after SET threads = 1 | follows | same |
| after CREATE VIEW | follows | same |
| immediately before the query | as the previous | 0x027f (forced just now) |
| after the query | 0x037f if the reset happened earlier (as in run 46389888150); 0x027f only if nothing reset it | A: 0x027f; B: 0x037f |
| provider sums | bit-identical to sum(), the 64-bit values, in every variant | same |

Expectation (my probability): the first 0x037f in EARLY appears after `open_query_fast` or `SET threads = 1` (the DuckDB engine or its thread setup), about 55 percent that LATE reads A.
Any word that is neither 0x027f nor 0x037f, any sum that differs from sum(), or a guard refusal: STOP and hand back.

## What each outcome means for the claim
- **(A)** LATE reaches the query at 0x027f and reads 0x027f after it, with the sums equal to sum(): the callbacks entered at 53 bits, the guard set 64 and gave the 64-bit sums, and restored 53. Claim: "the guard observed in
  operation: with the calling thread lowered to 53 bits the provider's sums stay exact and the thread's setting is restored". The reset is then in open, register, SET or the view (located by the EARLY readings).
- **(B)** LATE reads 0x037f after the query whatever the forcing: the query path itself re-establishes 64-bit precision on the thread, so the guard cannot be exercised from R. Claim: "DuckDB's threads and R's main thread run at
  64-bit precision; the guard verifies this in every callback and refuses otherwise; it has not been observed correcting a lowered thread." (for the owner's Methods wording).
Either is acceptable. In both, the unmitigated sums are exact on this runner (P1, D1).
