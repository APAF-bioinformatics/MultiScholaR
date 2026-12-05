# KIT-314 counted shard plan (WRITTEN, NOT SENT)

Binds to the package head that carries KIT-313 (the F9 resolution, once KIT-313's corrected head is read as good); the pinned simulator base stays kit-313 commit 4c4a3c10 and every meta file records the five base-file hashes.
Nothing is sent before the coordinator's go and the merged-head pass.

- Simulators S1 (classic), S2 (limpa), S3 (transcriptomics), S4 (lipid/metab), each: 9 run cells (B1 = base S8, B0, BP25, BP50, BU, BC, BM, C3-k314, C4-k314) x 1,000 runs, plus BN and BA declared aliased for every seed (no arm run).
- Seeds = 100000 + 10000 x cell index + run. Counted runs start after the pilot seeds: S1, S3, S4 from 9021 of the cell range (pilot 9001-9020 seen); S2 from 400021 (S2 pilot ran run numbers 1-20, declared seen, never counted).
- Shards: 10 jobs per simulator of 100 runs per cell (about 0.75 core-h of run time per job at the measured rates S1 0.0018, S2 and S3 0.0039, S4 0.0015 core-h per cell-seed, plus about 0.7 core-h set-up); 40 jobs.
- Arms: 1, 2, 7, 17 (where a true batch exists), 51, 52, plus the KIT-313 first-pass arms once the head carries them; OMP_NUM_THREADS=1 in the script env; K124_FIRST_RUN is set by k314Run from the run argument.
- Scoring rules unchanged: a refused arm is scored as arm 1, counted, never redrawn; a run with fewer than two declared batch levels is "not applicable: one batch level" (decl_class), counted and reported with its number.
- Budget: projection about 114 core-h (125 with reserve) of the 350 simulator ceiling (pilot-projection.md).
