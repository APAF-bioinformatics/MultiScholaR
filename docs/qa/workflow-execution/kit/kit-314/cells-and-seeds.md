# KIT-314 Part C: cell and seed tables (frozen before any request; ticket r2.2 section 5.2)

Seed rule (all four scripts, as the base scripts): `seed = 100000 + 10000 * cell index + run`; data under `set.seed(seed)`; arm a under `set.seed(seed * 100 + a)`. Runs 1 to 1,000 per cell; pilot runs 9,001 to 9,020 (the 10,000 stride keeps them out of every run range and out of KIT-124 indexes 0-21 (0-24 for S2) and KIT-313's 22-29). Arms 51 and 52 are free in every stream table. B0 = C0's generator with the balanced layout and no batch effect (the C0 decoy is B0 and is not run twice). Index 31 is unused (R3-03). S8's own index: 15 in S1, S3 and S4 (cell tables read above); S2 uses its own table (`index = 10 + number` for stress cells, read in the lifecycle test) and B1 uses that.

| Cell | Index | Definition | Arms | Seeds of runs 1-1,000 | Pilot seeds (runs 9,001-9,020) |
|---|---|---|---|---|---|
| B0 decoy | 30 | balanced crossing: 2 batches, each 3 of A and 3 of B; batch effect 0; declared | 1, 7, 51, 52 | 400001 to 401000 | 409001 to 409020 |
| B1 | 15 | S8 generator, declared = true (S8's own seeds; index 42 if S8 is re-run) | 1, 7, 17, 51, 52 | 250001 to 251000 | 259001 to 259020 |
| BP25 | 32 | S8 layout; ceil(0.25 n) = 3 declared labels changed to a different level | 1, 7, 17, 51, 52 | 420001 to 421000 | 429001 to 429020 |
| BP50 | 33 | as BP25 with ceil(0.5 n) = 6 | 1, 7, 17, 51, 52 | 430001 to 431000 | 439001 to 439020 |
| BU | 34 | S8 batch layout, true batch declared, plus an undeclared factor correlated with the groups (rho 0.3, as C5) | 1, 7, 17, 51, 52 | 440001 to 441000 | 449001 to 449020 |
| BC strong | 35 | true batch declared, layout 5 : 1 per group pair (6 per group) | 1, 7, 17, 51, 52 | 450001 to 451000 | 459001 to 459020 |
| BM many | 36 | 6 batches of 2 crossing the groups (one A and one B per batch), per-batch effect from the generator's step distribution | 1, 7, 17, 51, 52 | 460001 to 461000 | 469001 to 469020 |
| BN nested | 37 | every batch inside one group (2 per group): refusal only | none; rule asserts aliased per seed | 470001 to 471000 | 479001 to 479020 |
| BA aliased | 38 | batch equals group: refusal only | none; rule asserts aliased per seed | 480001 to 481000 | 489001 to 489020 |
| C0 re-run | 39 | centre; arms 51, 52 on the B0 layout, as controls where the fingerprint differs | 1, 7, 51, 52 | 490001 to 491000 | 499001 to 499020 |
| C3 re-run | 40 | no unwanted factor; B0 layout declared | 1, 7, 51, 52 | 500001 to 501000 | 509001 to 509020 |
| C4 re-run | 41 | global null; B0 layout declared | 1, 7, 51, 52 | 510001 to 511000 | 519001 to 519020 |
| S8 re-run | 42 | S8 where fingerprints differ (then B1 uses it) | 1, 7, 17, 51, 52 | 520001 to 521000 | 529001 to 529020 |

Seeds are listed for the indexes as given; B1 shares S8's seeds (S1, S3, S4: 250001 to 251000 and pilot 259001 to 259020).

Arm definitions, the declaration cells' questions, the lifecycle test, the decision table and the margins (FDP 0.02, power 0.05, point estimate decides) are those of ticket r2.2 section 5.2 and are not repeated or changed here.

Refused seeds: a seed whose realised declaration the rule refuses, or for which the extended k limit refuses k, is scored as the fallback arm 1, counted and reported, not redrawn (ticket 5.2).


Seed accounting (VAL-591): the S2 pilot ran run numbers 1-20, so S2 counted runs are 21 to 1,020 per cell (a 20-run deviation from the 1 to 1,000 above); S1, S3 and S4 are 1 to 1,000. BM and refused seeds: VAL-590. See counted-shard-plan.md.
