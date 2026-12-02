# KIT-286 combined request: predictions, committed before the request

Build: kit-286 with the owner's limits (VAL-456): N = 40,000, M = 240,000, and the V4L repair (the Q-value value carries no counts element). The
runner's CPU model is stated in the record (cpu.txt of the run) and read with every time below. Scripts, in order: the parse gate; driver.R
series jcomb (the V4L chain in process, default RUV, DA not published; the V1 chain in process, skip RUV); counts-check.R (criterion 2). Declared:
ceiling 60 job-minutes (the audit's about 49 expected); script timeouts 50 minutes (driver) and 25 minutes (counts), each at least 1.4 times the expected
figure on an unknown CPU (V4L about 22 to 24 minutes on a J1-speed CPU, up to about 32 on an EPYC 7763; V1 about 5; counts about 7); running ceiling:
569.7 spent + 60 = 629.7 of 700, with J4's declared 55 ahead = 684.7.
Predictions (the audit's list, section 15.8 item 4, as the coordinator relayed it):
1. V4L (DIA, default RUV, DA not published) completes 15 steps through `da_stage`, DIA-typed; the states equal the GUI table.
2. The Q-value step's whole worker value is about 4.2 to 4.6 MiB (one copy of the per-protein table with 40-character entries; INFERRED) and below 8,388,608
   bytes, so the step that failed in J2 completes; its counts hash is read from the saved product (the repair's instrument change).
3. Every step at most 900 s in process (the V4L Q-value step about 160 s and `normalization-ruv` about 510 s on a J1-speed CPU), the CPU stated.
4. V1: the page hashes at steps 1 to 12 equal J0's (j0/V1), and the counts hashes where present (steps 1 to 5 and 7: step 1 from the saved product, comparable
   with J0's 6c3fd79b...); steps 13 to 15 compared on completion and state only (no table hash; NA is never counted as equal).
5. Criterion 2 (counts-check.tsv): every check at V2, V3 and V4 is PASS (the counts equal the uniform recipe arithmetic: groups, rows, 12 runs, entries =
   groups, n_peptides 4 per entry, n_proteins = groups per run, n_peptides = groups x 4 per run, total_peptides = groups x 4). V7 (varyids): the counted column
   is Protein.Group, so `counted$proteins` = 12,000 groups, NOT about 24,000 entries; `summary$proteins` = 24,000 entries; rows 1,152,000; the entry-keyed
   fields at least the group arithmetic; peptides per run = 48,000 per run, equal.
A failing check is a result (never re-run); an instrument fault of counts-check.R (its first run) is handed back with the diagnosis.
