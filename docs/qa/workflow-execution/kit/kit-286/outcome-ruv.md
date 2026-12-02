# KIT-286 M-02 (b): the RUV-step observable on the head merged with KIT-301 (run 46775609596, request kit286-ruv-88e2b1b3, kit-286 88e2b1b3)

Result by the rule declared in predictions-ruv.md: all 13 steps completed; every `counts_sha256`, `page_hash_sha256` and `state_name` of steps 1 to 13 equals J1's V4 DIA
record, including step 13 (`normalization-ruv`). So the compiled routine ran as before on the simulated store (KIT-301's fill branch was not taken). No product finding.

RUV step: 514.0 s (J1: 509.4 s, +0.9 percent), peak 0.358 GiB (J1 0.354). Runner CPU AMD EPYC 9V74, the CPU of J1's record, so the steps compare directly: every step is
within -2.9 and +1.4 percent of J1's (step 1 137.1 against 141.1 s). Steps to the rollup at most 137 s, 1.28 GiB.
Cost: plan 0.65 + scripts 32.08 + results 0.47 = 33.2 job-minutes = 2.21 core-hours; expected about 40, ceiling 60 job-minutes (4 core-hours): within.
Records: `mcr/` (chain-steps, stores, env, cpu). M-02 closes under ruling (b). Not covered (M-07): tables with scattered missing values at 40,000 proteins.
