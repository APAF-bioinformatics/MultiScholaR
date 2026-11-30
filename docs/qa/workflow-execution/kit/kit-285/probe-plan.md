# KIT-285 step 1: the Windows probe P1, predictions written before the code

Status: predictions, committed before any probe code (AGENTS.md: declared purpose, bindings, ceiling,
decision before execution). Nothing has been run. The probe is test-only and prints notes; it cannot fail
the check.

## 1. Purpose and bindings

Decide, by observation on a GitHub-hosted `windows-2025` runner, from the installed bundle's own R process:

1. Whether the bundle's `duckdb.dll` exports every C-API name the native DIA rollup needs (stop rule S-1).
2. At what x87 precision (53 or 64 bit mantissa) a `long double` sum runs on (a) DuckDB worker threads,
   (b) R's main thread, and whether setting 64 bit inside the callback wrapper and restoring it on return
   gives the 64-bit sum on every thread (A01, stop rules S-2 and S-8).

Binding: public MultiScholaR `src/` only (a test-only Windows C file, built by the existing library install with the
provider's flags `-std=c11 -O2 -fPIC -fno-fast-math -Wall -Wextra -Werror`), DuckDB's public C API as
exported by the bundle's `duckdb.dll`, called through `GetProcAddress` exactly as the provider calls it.
No fast_duckdb source or code. Called from the Windows branch of `packaging/verify/check-internal.R`. One dispatch of
`.github/workflows/distributable.yml`, `stage=library`, `platform=windows`, ref `kit-285`. No workflow edit, no
upload, the plan guard untouched.

## 2. What the probe is

- Exports: all 31 names the provider resolves plus the 54 names the query library resolves (77 distinct; the
  two lists share 8) plus one planted absent name. Each is tested with `GetProcAddress`. The planted name must be
  reported missing, otherwise the check is invalid.
- Precision: a C scalar function `f(LIST(DOUBLE)) -> DOUBLE` registered through the C API on a connection the
  probe opens itself (threads 8), summing each list sequentially in a `long double`, in three builds of the
  same callback:
  - U, unmitigated: reads the control word on entry (`fnstcw`) and changes nothing.
  - M, mitigated: sets precision control to 64 bit (`fldcw`), records the word read back, sums, restores the entry
    word on return.
  - P, planted fault: forces 53 bit, records the word it set and read back, sums, restores.
- Data: 200,000 groups of 10 rows (2,000,000 rows), physically shuffled. Group g holds, in `o` order,
  2^53, then n = 2*(1 + g mod 4) ones (n is 2, 4, 6 or 8), then zeros up to 10 elements. Query:
  `kit285_sum(list(v ORDER BY o)) ... GROUP BY g`, as production does (`list(x ORDER BY .multischolar_order)`).
  Correct value at 64 bit: 2^53 + n, exactly representable as a double. At 53 bit: every `+1` on 2^53 is a tie
  that rounds to even, so the result is 2^53 for every group.
- Per callback call the probe records thread id, the control word on entry, the control word inside, the number
  of rows and list elements, and whether the first element of every list is 2^53. R's main thread id is recorded
  before the query.
- Main thread: a `long double` loop over the same kind of list on R's main thread (C, volatile input so the
  compiler cannot fold it), and R's own `sum()` on the same values.

## 3. Why DuckDB's order of combining cannot confound the result

- A scalar function is not an aggregate. DuckDB never combines partial sums of a scalar function: parallelism splits
  the output rows across threads (disjoint groups), and each callback call sums its lists alone, sequentially, in
  list order, in one thread. There are no partial sums to combine.
- The list's content and order are fixed by `list(v ORDER BY o)`: partial lists made by different threads are merged
  and sorted on `o`, which is unique within a group, so the order is total and independent of thread timing. 2^53 has
  `o = 0`, so it is always first.
- The order matters for the hypothesis: with the ones first (1 + 1 + ... + 1 = n, exact, then + 2^53, exact for even n)
  a 53-bit sum would also give 2^53 + n and the test would falsely pass. So the callback counts lists whose first
  element is not 2^53 ("order violations"). A non-zero count makes the run INVALID (instrument rerun), it is never read
  as a precision result.
- At 64 bit every partial result (at most 2^53 + 8) is exactly representable, so the correct value does not depend on any
  order; only the 53-bit failure depends on 2^53 being first, and that is verified.
- The 2,000,000 rows are physically shuffled (`ORDER BY hash(...)` at creation), so a correct result also proves the
  ORDER BY did its work. Lists differ per group (their length of ones differs and each group's entry has its own
  offset), so they do not arrive as a constant vector; the callback also counts rows and elements seen, which must equal
  200,000 and 2,000,000.
- Validity conditions (any failure is INVALID, not a result): planted name reported missing; rows seen = 200,000 and
  elements seen = 2,000,000 for each of U, M, P; order violations 0; at least two distinct thread ids other than R's main
  thread ran the callback; the callbacks of M and P report the control word they set read back as 64 bit and 53 bit.

## 4. Predictions (what each line will read) and what each outcome means

Lines are printed as `note P1 ...` by `check-internal.R`. Hypotheses:

- H-W (my expectation, about 65 percent): worker threads start at the Windows default control word 0x027F
  (precision control 2 = 53 bit); R's main thread is 0x037F (3 = 64 bit, mingw runtime `_fpreset`).
- H-64: all threads are at 0x037F.
- H-53M: R's main thread is also 53 bit.

| Line | Under H-W | Under H-64 | Under H-53M |
|---|---|---|---|
| P1 exports provider (31) | 31 of 31 | same | same |
| P1 exports query library (54) | 54 of 54 | same | same |
| P1 exports planted | reported missing: yes | yes | yes |
| P1 main thread control word | 0x037F, pc=3 | 0x037F, pc=3 | 0x027F, pc=2 |
| P1 main thread long double loop | 64 value (2^53 + n) | 64 value | 53 value (2^53) |
| P1 R sum() | 9007199254740994 for c(2^53,1,1) | same | 9007199254740992 |
| P1 U (unmitigated) | entry pc=2 on worker threads; n_ok = 0, n_53 = 200,000 | entry pc=3; n_ok = 200,000, n_53 = 0 | main-thread calls pc=2 |
| P1 M (mitigated) | in-callback pc=3 on every call; n_ok = 200,000; restore failures 0 | same | same (callback sets 64 itself) |
| P1 P (planted 53) | in-callback pc=2 every call; n_53 = 200,000 | same | same |

(If only some threads are at 53, U shows a mixture: n_ok then lies between 0 and 200,000 and the per-thread lines
show which thread ids carry which word.)

Decisions:

- Any of the 77 names missing: S-1, stop and report which set (provider or query library) lacks which names.
- U wrong (H-W) and M right and P detected: A01 is real, the mitigation of the ticket (set 64 bit in the wrappers,
  restore on return) is demonstrated; the port continues; the guard is kept in production in any case (K285-02).
- U right (H-64): the guard stays as a guard; the lifecycle (step 5) shows it never changes the result.
- M not right on every worker thread, or fewer than two non-main worker threads observed, or the observation
  invalid: instrument problem first (rerun, data made non-constant if needed); if the run is valid and M still fails
  on a worker thread: S-2.
- R's main thread at 53 bit (H-53M): S-8, stop before step 4 and put OQ-1 to the owner; the probe's M line still
  shows the in-callback guard works, which is the substance for OQ-1.
- Planted P not detected (n_53 not 200,000 or its control word not 53 bit): the instrument cannot show a wrong sum:
  invalid, instrument rerun.

## 5. Cost (job-minutes; core-hours = job-minutes x 4 / 60)

- Expected: 19 job-minutes (W0, the same stage, platform and job: 16.9 min; plus the extra compile and about a minute
  for the probe's three queries of 2,000,000 rows). Core-hours 19 x 4 / 60 = 1.27.
- Ceiling per run: 30 job-minutes = 2.0 core-hours. Allowed: one run, plus up to three instrument reruns under the
  four conditions of the instrument-defect rule (VAL-54): at most 4 runs, 120 job-minutes, 8.0 core-hours. A Windows
  compile failure of the probe's new C file with no result is an instrument defect of this kind.
- Decision after the run: as section 4. The probe may be revised after the audit and before dispatch.

## 6. Linux and package effects (what must be re-verified)

- `src/kit285_probe_win.c` is compiled only on Windows (entire file under `#ifdef _WIN32`; listed in `OBJECTS` only when
  `$(OS)` is `Windows_NT`). On Linux the object list, the registration table (the extra row is under `#ifdef _WIN32`)
  and `NAMESPACE` are unchanged: no new symbol, no new `C_` object.
- On Windows one extra registered routine `kit285_probe` and the namespace object `C_kit285_probe` appear. They are
  test-only, removed with the probe after step 1.
- The installed-names test (`test-workflow-saved-installed.R`) compares the routine set on the host that runs it;
  it is not run on Windows by the workflow (INFERRED, to be checked by the auditor); the probe is removed before the
  merge in any case.
