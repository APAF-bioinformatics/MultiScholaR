# KIT-285 dispatch (b), final instrument run (3 of 3): predictions, written before the dispatch

`kit-285`, pin `d4e7c4e0`, `stage=library`, `platform=both`. Expected 1.7 core-hours (about 25 job-minutes: Windows 11 to 14, Linux 13 to 14), ceiling 4.0. The last instrument run: any counted
check failing that is not explained by a defect of the check script itself, or D2's rollups not identical, ends the instrument runs (hand back).
The exactness oracle: the discriminating groups have an analytically known result, 2^53 + n for n = 2, 4, 6, 8 (9007199254740994, ...96, ...98, 9007199254741000), which a 53-bit accumulation cannot produce
(P1's planted fault gave 2^53 for all 200,000 groups). D1 asserts equality with those exact values AND with R's sum(); D2's identity of the native rollup's output pages with the R reference rollup's on a real store
is the route-level evidence. "Bit-equal to R's sum()" is not the sole oracle (R's sum() did not move with the forced control word, run 46392734665; why is not established).

## Plan job
Succeeds; guard line unchanged; the memory step skipped. (Real-runner plan run of the second guarded change already read in run 46389888150.)

## Windows counted lines (all `ok`)
- The nine of dispatch (a); `D1 the provider's sum equals the exact values 2^53 + n and R's sum() ...`; `D1 the comparison separates ...`; the child R's lines equal the process's; the perturbed query-module hash refused with `dia_rollup_unavailable`.
- `D1 forced run (early)` and `D1 forced run (late)`: ok, true under outcome B: sums exact; every word read 0x027f or 0x037f; the word after `open_query_fast()` (early) 0x037f; the word after the query 0x037f (both).
  Observation notes (not counted): early reads: before forcing 0x037f; after forcing 0x027f; after open 0x037f and 0x037f thereafter. Late: 0x037f until forced; 0x027f immediately before the query; 0x037f after it. R's own sum() right after forcing: 9007199254740994 (recorded, not asserted).
- D2: `store_S1`, `store_F1`, `rollup-native_completed`, `rollup-native_no_tmp`, `rollup-reference_completed`, `rollup-reference_no_tmp`, `rollup_native_writer`, `rollup_identical`, `filter-physical_completed`, `filter-physical_no_tmp`, `filter-legacy_completed`,
  `filter-legacy_no_tmp`, `filter_writer`, `filter_identical`, `comparison_can_fail`: ok. The rollup children now print their sum_check line on the console of the child (not shown in the check's notes).
  Page hashes `623ffe202b1a2df3` for all four outputs as in run 46389888150; input_sha256 317fa4ca... as before.
## Linux counted lines
The plain D1 (exact values and sum(): ok), the comparison, the child R's lines equal: ok; the manifest, rollup, writer, engine checks: ok; the D1 lines equal Windows'.
## Stop
Any of these failing, unexplained by a script defect: the exact-value equality; the word after the query or after open not 0x037f; a word that is neither 0x027f nor 0x037f; D2 rollup_identical; any leftover temporary file; the child lines differ; Linux D1.
