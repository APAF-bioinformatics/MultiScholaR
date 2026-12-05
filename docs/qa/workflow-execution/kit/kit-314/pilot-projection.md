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
