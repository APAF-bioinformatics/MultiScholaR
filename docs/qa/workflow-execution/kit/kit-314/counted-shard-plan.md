# KIT-314 counted shard plan (WRITTEN, NOT SENT; rewritten after audit N-02)

Binds to the package head that carries KIT-313 once it has landed on v0.9-staging (F9 resolution); the simulator base is then re-pinned to the landed KIT-313 commit with its five file hashes, replacing 4c4a3c10.
Nothing is sent before the coordinator's go, the owner's answer on the F1 reading and the merged-head pass.

- Simulators S1 (classic), S2 (limpa), S3 (transcriptomics), S4 (lipid/metab). Each: 9 run cells (B1 = base S8, B0, BP25, BP50, BU, BC, BM, C3-k314, C4-k314) plus BN and BA declared aliased for every seed (no arm run).
- Arms (ticket 5.2): 1, 2 (informational), 7, 17 where a true batch exists, 51, 52. No KIT-313 first-pass arm is run: the ticket's arm list has none, so none is priced. In S4 arms 1, 7 and 17 are package-route arms (audit N-01).
- **Run numbers, within the frozen seed table** (runs 1 to 1,000 per cell; seed = 100000 + 10000 x cell index + run, so a run number above 1,000 or below 1 is never used and no cell reaches another cell's seeds):
  - S1, S3, S4: runs 1 to 1,000 in every cell. None has been run: their pilots and lifecycles used runs 9001 to 9020 and 9001 to 9005 (the 10,000 stride keeps them out of 1 to 1,000).
  - S2: runs 21 to 1,020 in every cell (1,000 runs per cell). The S2 pilot ran run numbers 1 to 20 in every cell (instrument defect, fixed by K124_FIRST_RUN in k314Run); those runs are declared seen and never counted. The ticket's frozen table says runs 1 to 1,000: this is a stated deviation of 20 run numbers, 1,020 stays below the 10,000 stride. In seeds this is B0 400021 to 401020 and B1 (index 18) 280021 to 281020; the run number, not the seed, is what the plan states.
  - Before any S2 result is read, the first S2 shard's meta file (`K124_FIRST_RUN`) and run column are checked to start at 21.
- Shards: 10 jobs per simulator, 100 run numbers per cell per job (S1, S3, S4: 1-100, 101-200, ... 901-1000; S2: 21-120, 121-220, ... 921-1020); 40 jobs.
- Script env: OMP_NUM_THREADS=1 in the script's own `env` field; K124_FIRST_RUN is set by k314Run from the run argument.
- Scoring rules: a refused arm is scored as arm 1, counted, never redrawn; a run with fewer than two declared batch levels is "not applicable: one batch level" (decl_class), counted and reported with its number. The reading of BM and of cells refused on most seeds is the owner's (F1); the scoring is not changed until that answer is recorded.
- Budget: run time at the measured rates (S1 0.0018, S2 and S3 0.0039, S4 0.0015 core-h per cell-seed, 9,000 cell-seeds each): 16 + 35 + 35 + 13.5 = about 100 core-h; set-up of 0.7 core-h for each of the 40 jobs = 28; total about 128, with the 10 % reserve about 141, below the 350 ceiling. S4's rate is re-measured after N-01 (package-route comparators) before this plan is sent.
