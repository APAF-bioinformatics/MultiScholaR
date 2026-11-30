# KIT-285 step 1 (P1): record of distributable run 46374380392

Run: `distributable.yml`, ref `kit-285` at `8ea26a84`, `stage=library`, `platform=windows`, runner windows-2025.
Conclusion: success. Windows job 07:31:36Z to 07:45:47Z = 14.2 job-minutes = 0.95 core-hours (14.2 x 4 / 60);
the Plan job took 4 seconds. Expected was 19 (1.27 core-hours), ceiling 30: inside the budget, one run, no instrument rerun.
No workflow edit, no upload. The probe's C file compiled under `-std=c11 -O2 -fPIC -fno-fast-math -Wall -Wextra -Werror`
with GCC 14.3.0 (the install log shows its compile line and the build continued): `windows.h` with `WIN32_LEAN_AND_MEAN`
and `NOGDI` before the R headers, the `GetProcAddress` casts and the `__asm__` forms are clean on this runner.

## The lines (`note P1 ...`, read from the log)

- R `sum(c(2^53,1,1))` = 9007199254740994 and `sum(c(2^53, 1 x 6))` = 9007199254740998 (the 64-bit values); `longdouble.digits` 64.
- Build: GCC 14.3.0, long double 16 bytes, `LDBL_MANT_DIG` 64; engine library loaded.
- R main thread: id 7424, control word 0x037f, precision bits 3 (64-bit); the C long double loop gives 9007199254740998 (64-bit).
- Exports: provider names 31 of 31 found, query-library names 54 of 54 found, missing none; planted absent name reported missing.
- Unmitigated callback: 200,000 groups, 200,000 equal to the 64-bit value, 0 to the 53-bit value, 0 other; 128 calls; rows seen 200,000;
  elements seen 2,000,000; order violations 0; restore failures 0; invalid input 0; 8 distinct threads, 7 other than R's main thread
  (main thread made 16 of the 128 calls); precision bits on entry 64-bit on all 128 calls, inside 64-bit on all 128.
- Mitigated callback (64-bit set inside, restored): the same counts; entry 64-bit on 128, inside 64-bit on 128; all groups 64-bit value.
- Planted fault (53-bit forced inside): 200,000 groups all equal to the 53-bit value 2^53; 8 threads, 7 non-main; entry 64-bit on 128 calls,
  inside 53-bit on 128 calls (read back), restore failures 0.

## Validity (each INVALID condition, read by the implementer from the log)

Rows 200,000 = expected; elements 2,000,000 = expected; groups 200,000; order violations 0 in all three; restore failures 0; invalid input 0;
non-main threads 7 (at least 2); mitigated inside word 64-bit on every call; planted inside word 53-bit on every call; planted name missing.
All met: the run is VALID. No `INVALID` reading is printed.

## Verdict per prediction (probe-plan.md section 4)

| Prediction | Result |
|---|---|
| 31 and 54 names found, planted name missing | as predicted |
| R main thread 0x037f, 64-bit values from the loop and `sum()` | as predicted (S-8 does not fire; OQ-1 does not arise) |
| H-W (about 65 percent): workers start at 53-bit, unmitigated sum wrong | **NOT as predicted**: DuckDB worker threads started at 64-bit on this runner; the unmitigated callback gave the correct 64-bit value for all 200,000 groups. H-64 holds here |
| M gives the 64-bit value everywhere with a 64-bit word inside | as predicted |
| P detected: 53-bit value for every group with the 53-bit word read back | as predicted: the instrument can show a wrong sum |

Stop rules: S-1 (missing names) does not fire; S-2 does not apply (no thread at 53-bit to repair); S-8 does not fire.

## What one run on one runner image does and does not establish

- It establishes, for the windows-2025 image of 2026-11-30 with Rtools45 GCC 14.3.0, R 4.6.1 and the `duckdb` package at 1.5.5: the 77 names
  are exported; eight DuckDB threads (seven besides R's main) ran the callbacks at 64-bit precision on entry; the guard (set and restore) works
  on every thread; the instrument shows a 53-bit state when one is forced.
- It does not establish that thread start-up precision is 64-bit in general. It is a property of this compiler runtime, this DuckDB build
  and this machine; another runtime image, security software that injects into threads, or another machine could change the control word
  on a worker. **The precision guard in the provider's two wrappers therefore STAYS in the plan as a guard** (set 64-bit, restore on return,
  refuse through `duckdb_scalar_function_set_error` if the word read back is not 64-bit); the lifecycle (step 5) observes it on every call.
- One run: no repetition of thread placement (which threads took the work varied between the three queries: 14 to 18 calls each).
- `.Platform$r_arch` was not printed. The install log shows package libraries under `libs/x64` for MultiScholaR, nanoarrow and RUVIIIC,
  so R 4.6.1 on the runner uses `libs/x64`; the look-ups still use `.Platform$r_arch`, not a literal.

## Probe removal (closure item)

The probe stayed in the tree until the auditor closed step 1. Its removal is its own commit: `e88da4647` (the C file, its Makevars and init.c lines, the check-internal.R branch); this record was kept.
