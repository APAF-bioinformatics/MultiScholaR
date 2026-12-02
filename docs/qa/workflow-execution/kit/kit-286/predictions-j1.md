# KIT-286 J1: predictions, committed before the request

Binding: kit-286 head a44e02cbef36d88a0187bc0ff947de6a0b147c3e plus this file and nothing else after it (records and predictions only,
after 7e41acf2: staging 12f6b865 + kit-285 58780472 merged, kit-286's code). Series j1 (driver.R): direct rollups V0, V1, V2, V3, V7 on both
routes and V6 on the native route; the chains from the Q-value step in process (skip RUV, DA not published) at V0, V1, V2, V3, V6, V7; the V4
chains on DIA and DIA_LIMPA with the default RUV and the published DA (the re-cost gate's anchor). Declared: script timeout 210 minutes,
ceiling 210 job-minutes (14.0 core-hours), inside the series ceiling of 700 job-minutes (J0 used 19.9). Expected 141 (ticket section 10).
A result is a result (never re-run); an instrument fault = hand back with the diagnosis.

Criterion 1 (identity at or below the old limit), against J0's before-values (j0/results.tsv):
- V0 rollups, both routes: page 4a156b8ffca8ffcc1345655f080421ba3e130fa5790e82ae5a20c9419db017b1, summary 7f48b72c85446a8268eb8368e10024b26e4e0e702ce04a4a58918711e14daff6,
  counts e354326e53beebaba2f8aed98b3cc41d21d10147a4bbd3df20ec27d223db6ecb, `rows_out` 480000: EQUAL to J0's.
- V1 rollups, both routes: page abb74feb6b083afcb7fc4070a72f91cb83b2f49d88b42415558bbd8d3d1ddfe5, summary dd2f61b3de3187739a95d7dc2764810658ef0e38be8e511624f9eb66a98d0a9d,
  counts 2ad9980edd1967e1d32d84c3ccad4528f957c02c55489cf44db8b493b8f806bf: EQUAL to J0's.
- The V0 and V1 chains: every step's `page_hash_sha256` and `counts_sha256` equal J0's at the same step (j0/V0, j0/V1; the whole chain, K286-35), and
  every step completed through `da_stage`.

Above the old limit (criterion 3): V2, V3 and V7 rollups complete on both routes (reference and native), the two routes' page, summary and counts
hashes equal each other; V6 (12,000 groups, 100 runs, 9,600,000 precursor rows) completes on the native route; the chains at V2, V3, V6, V7 complete
through `da_stage` with no refusal (V2 12,000 and V3 20,000 `Protein.Ids` entries, V7 about 24,000 entries, all below 40,000); no step refused by a
size sentence. A failure at V6 (a bound, time, memory) is a result, attributed before anything moves (`attribution` column).
V7's `protein_ids_entries` in the store receipt is about 24,000 against 12,000 groups.
The V4 chains (40,000 groups, 12 runs, 4 peptides, 3,840,000 precursor rows): DIA (default RUV, DA published): 15 steps through `da_stage`
(the Q-value step passes at exactly the ceiling of 40,000 entries; a refusal there is a result); DIA_LIMPA (default RUV covariates, published DA):
10 steps through `da_stage`; every worker value element below 8,388,608 bytes. Seconds, peaks, entity sizes recorded, not predicted.

Re-cost gate (ticket section 10, declared before the run; the recorded series ceiling of 700 job-minutes): after J1, the V4 DIA chain's measured
seconds per step (in process, default RUV, published DA) give the V5 chain by the row ratio 3 (V5: 11,520,000 rows against V4's 3,840,000); J2
and J3 are recomputed from it with the step counts of their series; if the recomputed total without V5c (J0 and J1 actuals, J2, J3, J4 recomputed)
exceeds 700 job-minutes, nothing further starts. V5c starts only if V5 passed and the total with it (J2c recomputed at 1.5 x V5) stays within 700.
