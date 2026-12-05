# KIT-314 Part C: pilot results and the projection against the 350 core-h simulator ceiling (committed before any counted request)

Pilot runs 47435797027 (S1), 47435802029 (S2), 47435806464 (S3), head 6aeccd5c (no KIT-313; the arms run, 1, 2, 7, 17, 51, 52, include no first-pass arm), seeds 9001-9020, 11 cells
(S8 = B1, B0, BP25, BP50, BU, BC, BM, C0-k314, C3-k314, C4-k314, S8-k314) plus BN and BA (refusal-only, aliased 20/20 in every simulator). Not counted evidence. No row crashed.

Findings for the coordinator:
- BM (six batches of two, E = 5, k limit n - rank([groups, batch]) - 1 = 4): arms 7 and 52 are refused on all 20 seeds in S1, on 2 of 20 in S2 (runs 6 and 12), on none in S3. By the ticket's rule these are
  scored as arm 1, counted, not redrawn; in S1 BM therefore says nothing about arms 7 and 52 (it is a refusal cell for them). The cell is as the ticket defines it (a declared generator change);
  whether to keep BM as specified is the coordinator's call.
- B1 arm 51 = arm 17 held in the lifecycle (difference 0); the pilot carries the same rows.

Measured cost (compute, 4 cores): S1 6.3 core-s per cell-seed (0.0018 core-h), S2 and S3 about 14 core-s (0.0039 core-h; cell walls 45-104 s per 20 seeds). The ticket's prior was 0.0062-0.0090.
Projection for counted runs, 7 declaration + 4 control cells x 1,000 = 11,000 cell-seeds per simulator, no reuse: S1 19 core-h, S2 43, S3 43; S4 (not yet written, taken at S3's rate) 43;
fixed set-up per job about 0.7 core-h x about 20 jobs = 14: about 160 core-h, with the 10 % reserve about 180, below 350. Spent on the simulator side: lifecycle 2.38 and pilot 4.54 core-h.
Nothing counted is sent. S4 (package-route lipid/metab arms), the counted-run shard plan and the binding to the head that carries KIT-313 wait for the coordinator.

## Corrections after the audit (F1, F2, F8, F12; see predictions-audit-pass.md)
- **S2 seeds.** The S2 pilot (run 47435802029) ran run numbers 1-20 in every cell, not 9001-9020 (the S2 base reads only K124_FIRST_RUN, which argument 6 did not set). Those counted-range seeds are declared seen
  and are never counted: the S2 counted runs start at run 21. The S1 and S3 pilots ran 9001-9020 (confirmed from their run columns). `k314Run` now sets K124_FIRST_RUN from argument 6.
- **BM and arm 7.** The arm 7 refusals in BM (S1 20 of 20, S2 2 of 20) came from a guard arm 7 does not have in the package (the batch limit applies to arm 52 only); they were an instrument artifact and are void. Arm 52's
  refusals (k = E above n - rank([groups, batch]) - 1) stand. BM stays as specified.
- **Cells.** C0-k314 and S8-k314 are dropped (duplicates of B0 and B1): 9 cells per simulator (7 declaration cells with B1 as S8, C3-k314, C4-k314): 9,000 cell-seeds per simulator before any other change; the projection above
  (11,000 per simulator) is an upper bound.
- The simulator base is pinned to kit-313 commit 4c4a3c10; the hashes of its five files and of the patched copy go into every meta file.

## S4 pilot and the updated projection (run 47456981904, head d375825c, seeds 9001-9020, 9 run cells, BN and BA declared aliased 20/20)
- No row crashed, none refused (BM included: arm 7 has no guard, arm 52 never exceeded its limit on these seeds), every declaration estimable in the run cells. Not counted evidence.
- Measured S4 rate: 5.4 core-s per cell-seed (180 cell-seeds, 975 core-s of run time; cell walls 25-29 s per 20 seeds on 4 cores), replacing the S3 stand-in of 14.
- Projection for counted runs, 9 cells x 1,000 per simulator: S1 16 core-h (0.0018 each), S2 35 (0.0039), S3 35 (0.0039), S4 13.5 (0.0015): about 100 core-h, plus set-up per job about 0.7 core-h x about 20 jobs = 14,
  about 114; with the 10 % reserve about 125, below 350. Nothing counted is sent.

## KIT-316 defect: a one-level batch (added to the correction pass)
At BP50 seed 439113 the 50 % relabelling leaves one batch level: `decl_levels` 1, `k_limit` missing, and `k314GuardK` evaluated `k > NA` and crashed (classic run 47449825947, transcriptomics 47446319582).
Product: the batch options already refuse it in plain words and with a class (`assertProtRuvBatchEstimable`: prot_ruv_batch_not_estimable, "no batch is declared: every sample needs a batch, plate or plex, and at least two different ones"); nothing changes under R/.
Harness: `k314Setup` records `decl_class = not_applicable_one_batch_level` and `k314GuardK` stops with the classed `k314_refusal` "not applicable: one batch level". Such a run is scored as arm 1 for the affected arms, counted, never redrawn,
and reported as "not applicable" with its number (decl_class = not_applicable_one_batch_level in the run table). Test: the last test of test-kit314-batch-audit.R; fails on the base file (run 47454960195, base 28 passed 15 failed 4 errors including this test), head 73 passed 0 failed.

## S4 re-measured with package-route comparators (run 47463676456, head 9214d9be)
4.4 core-s per cell-seed (0.0012 core-h; was 5.4), no crash and no refusal. Projection: S1 16 + S2 35 + S3 35 + S4 11 = 97 core-h, set-up 40 jobs x 0.7 = 28: about 125, with the 10 % reserve about 138, below 350.
