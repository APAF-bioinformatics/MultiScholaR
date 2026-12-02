# KIT-286 follow-up M-07: the RUV step at the VAL-456 sizes with scattered missing values (staging 8e36ce91; instrument head kit-286-m07 008ad852)

Runs (in parallel jobs, in process, each to and including the RUV step; all four completed, every step `completed`): m07a 46785760590, m07b 46785764347, m07c 46785767702, m07d 46785771062.
Store: the V5a recipe (12 runs, 40,000 protein groups, 240,000 distinct peptides), 10 percent of the protein-run cells removed (MCAR half, value-dependent half; seeded); realised: 5,186,736 of
5,760,000 precursor rows kept = 9.95 percent of the rows removed (all rows of a removed cell; the cells are 12 per protein-run); 39,998 proteins reach the protein steps; peptide imputation skipped.
Records: `m07/` (chain-steps, stores, env, cpu per arm). Cost: plan, scripts and results jobs: m07a 46.2, m07b 46.2, m07c 37.2, m07d 60.9 job-minutes = 190.5 job-minutes = 12.7 core-hours
(expected about 200; ceiling 20 core-hours = 300 job-minutes): within.

| Arm | CPU | RUV step | peak above baseline | Largest other step | Complete-table record of the same step (CPU) |
|---|---|---|---|---|---|
| m07a DIA, groups_all_features (shipped default) | EPYC 7763 | normalization-ruv 809.5 s (13.5 min) | 0.607 GiB | iq/rollup steps at most 207 s | DIA RUV 733 s in process, 736-747 s managed (7763): +8 to +10 percent; peak 0.356 GiB |
| m07b DIA with limpa, all_features covariates | EPYC 7763 | protein_ruv_covariates 211.4 s (3.5 min) | 0.918 GiB | peptide_accession_cleanup 699 s | covariates 1,092 to 1,180 s (7763): 0.19 times; complete-table peak 0.5 GiB |
| m07c DIA, legacy automatic RUV | EPYC 9V74 | normalization-ruv 522.5 s (8.7 min) | 0.365 GiB | steps to the rollup at most 180 s | 509 s on the 9V74: +2.6 percent; peak 0.354 |
| m07d DIA with limpa, legacy sweep covariates | EPYC 7763 | protein_ruv_covariates 1,153.7 s (19.2 min) | 0.586 GiB | peptide_accession_cleanup 659 s | 1,092 to 1,180 s (7763): equal; peak 0.5 GiB |

Judgement. Every step of every arm is below 6 GiB (largest peak 1.68 GiB, the precursor rollup). The steps up to the protein rollup are at most 699 s (limpa accession cleanup) in process: inside the 900 s
rule (VAL-456: steps from the Q-value filter to the rollup). The RUV and covariates steps are outside that rule (the NEWS sentence states them separately) and are judged by the 1,800 s per-step
deadline: 809.5 s (45 percent) for the shipped default on DIA, 1,153.7 s (64 percent) for the legacy limpa covariates. NO LIMIT IS EXCEEDED. Nothing to stop on.

For the owner (NEWS timing, VAL-509's sentence "DIA's RUV about 8.5 minutes on the faster processor, 12-13 on the slower"): with the shipped default design and 10 percent scattered missing cells the DIA RUV step
took 13.5 minutes on the slower processor (809.5 s): about one minute above "12-13" (the complete-table figure was 12.2 to 12.9 minutes). The 9V74 value with this design was NOT measured (m07c, the legacy
sweep, is on the 9V74: 8.7 minutes). The limpa covariates step with the new default (control rule all_features) takes 3.5 minutes on the slower processor against 19.2 for the legacy sweep, the NEWS figure.

Caveats, stated. (1) Whether KIT-301's fill branch ran is NOT observed: the step records carry no indicator. The missing cells were in the protein table that reached the step (the correction is applied
before the kernel's own row filter, `R/utils_workflow_dia_products.R:492,503`); the arm with the declared design shows +0.25 GiB peak and +8 to +10 percent time against the complete table, which fits extra
work, the legacy arm shows none (its time is dominated by the control sweep), and the limpa arms see a complete table after the DPC quantification and use RUV covariates, not RUV-III-C. (2) The arms
ran on separate runners: m07c ran on the 9V74, the others on the 7763; a and c are NOT a like-for-like pair. (3) One store, one share (10 percent), one seed, one run per arm; the pattern
(whole protein-run cells) is the instrument's own; fewer cells per protein or a different share was not measured. (4) In process only; the managed launch adds about 4 s per small step (outcome-mc.md).
