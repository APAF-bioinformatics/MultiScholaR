# KIT-281 Part C: predictions, plan and ceiling (committed before the run)

**Base** = `573360438` (the tests first: `test-kit281-default-groups.R` and KIT-280's T7 expecting 1, on code identical to
staging `2ec492a1`: `git diff origin/v0.9-staging 573360438 -- R src inst man DESCRIPTION NAMESPACE` is empty).
**Head** = the commit that adds the code, the Rd sentence, NEWS and the ledger row. The base is the tests-first commit and
not staging itself so that the new tests and T7 run against the old code and fail by value there (criterion: failing first).

## Predictions (per file; counts are passed/failed/errors/skipped)

| File | Base | Head | Verdict |
|---|---|---|---|
| test-kit281-default-groups.R | 5/5/0/0 (K281-1: min_groups value fails, min_reps passes; K281-2: all four fail; K281-3: four guards pass) | 10/0/0/0 | fixed |
| test-kit280-prot-threshold-values.R | 148/1/0/0 (T7 min_groups value 1 fails on the old default 2) | 149/0/0/0 | fixed |
| test-prot-02c-qc-protein-module-contracts.R | 407/0/0/23 | same | same |
| test-prot-02d-qc-protein-intensity-shared.R | 0/0/0/5 | same | same |
| test-prot-02p-qc-protein-orchestrator-shared.R | 19/0/0/0 | same | same |
| test-module-ci-prot-protein-qc.R | 0/0/0/6 | same | same |
| test-perf107-audit.R | 191/0/0/1 | same | same |
| test-omic-qc-module.R | 153/7/0/0 (KIT-280's merge figure) | 153/7/0/0 | message-changed: the three W5 digest expectations (DIA, TMT, LFQ) and the two identity expectations (`tabs`, `subtabs`) fail on both sides with a different actual digest; no new failure; the other two failures unchanged |
| test-gui-entry-proteomics.R | 79/114/0/0 (KIT-280's merge figure) | 79/114/0/0 | message-changed: the `dynamic_qc_tabs` UI digest of the 93 steps already red since KIT-280 (prot_dia, prot_lfq, prot_lfq_fragpipe, prot_tmt, one step of prot_dia_limpa `import_refusal`: the rendered tabset is in every step) takes a new actual value; no step turns red that was green; no step turns green |
| R CMD check, both sides | identical findings (head adds a changed Rd text only) | | identical |

Anything else (a new failure, a count change in a `same` file, a fixed file other than the two above) is unpredicted: stop and hand back.
The 93 steps and the two files' base counts are the KIT-280 merge figures (run-tests of train 40); the base run measures them again.
The dependents grep (`mod_prot_qc_protein_ui`, `mod_prot_qc_protein_intensity`, `mod_omic_qc_ui`, `dynamic_qc_tabs`,
`min_groups`) finds in addition only files that read the module's server with set inputs, mock the UI or concern the peptide, lipid
and metabolite tabs: not affected by the default and not run.

## Plan and ceiling (core-hours = job-minutes x 4 / 60)

2 shards per side (gui-entry alone with the longer file; `file_timeouts` 120 for gui-entry, 60 for kit280), `check` true, blas
reference. Job minutes expected: gui-entry shard 10 + 21 = 31 and the other shard 10 + 8 = 18 per side, two checks of about 15:
2 x 49 + 30 = 128 job-minutes = **8.5 core-hours expected**. Ticket section 12's Part C: 7.75 expected, **ceiling 16.00**;
running ceiling 22.61 used + 16.00 = 38.61 of 74.67. Above 16.00: stop and hand back.
