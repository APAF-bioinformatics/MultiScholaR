# KIT-279 step 0 (2026-11-30): the cited lines restated at origin/v0.9-staging 2ec492a1

KIT-216 and KIT-276 are both on staging (KIT-276 = merge 2ec492a1, VAL-427). Read by `git grep` and `sed` in the worktree
`MultiScholaR-kit279`; no R was run. `data/benchmark/` neither opened nor searched.

## What moved against the ticket's cited lines

| Ticket cite | Now | Note |
|---|---|---|
| `commitWorkflowReferenceState` `:852-900` (`(k216) :893-894`) | `R/utils_workflow_dia_state.R:877-935`; history call `:922` | KIT-276's `workflowHistoryAfterCommit` is at `:863-875`; with it, the DIA_LIMPA row only; the classic row is added here |
| `truncateDIAStepProvenance` `:846-850` | `:846-851`, keeps the enrichment product's entry (KIT-216) | called by the commit function when the history changed (KIT-276), so the classic cuts need no further call |
| replay normalisation branches `:954-974` | `R/utils_workflow_analysis_record.R:1042-1062` | KIT-276's limpa RUV branches (read `correlation_filtered`) are at `:1085-1100`, below; separate hunks |
| `assertProtQcHeadNotNormalised` `:910`, `abortDIANormalisedInput` `:849-856`, `protQcManagedApplyAllowed` | `R/utils_workflow_dia_products.R:899`, `:960`, `:1005` (after this change; before it `:~892`, `:~951`, `:~970`) | shifted by about 40 lines; the texts as the ticket quotes them |
| protein QC sub-tab lines (`_cleanup.R:104-107` etc.) | unchanged | the intensity sub-tab's managed call moved from `:301` to `:305` (KIT-280) |
| `utils_workflow_prot_declarations.R:1144-1145`, `:1158-1159`, `:1176-1177` | `:1161-1162`, `:1175-1176`, `:1193-1194` | +17 (KIT-216) |
| Q-value step `R/utils_workflow_dia_state.R:2557-2561` | `:2661-2672` (`runDIAReferenceQvalue`) | +104 (KIT-216, KIT-276) |
| peptide runners `R/utils_workflow_dia_qc_rollup.R:240-241`, `:260-261`, `:328-329` | unchanged | |
| the nine managed peptide sites and the two managed protein sites | unchanged lines (`_accession.R:166` ... `_sample.R:286`; `_rollup.R:263`, `_dpc_quant.R:161`) | |

## Differences between the ticket and the code that matter

1. **The protein between-sample normalisation and peptide count filter** call `assertProtQcHeadNotNormalised` in the tab
   file but their resume check is inside `runDIAReferenceProteinNormalisation` and `runDIAReferenceProteinPeptideCountFilter`
   (`R/utils_workflow_prot_declarations.R:1347`, `:1361`). The guard is therefore placed there, after that resume
   check (the ticket's "after each step's own resume check").
2. **Peptide runners: six functions, not seven** (`runDIAReferencePeptideGroups` serves four tabs; precursor rollup, sample
   filter, Log2 Matrix, accession cleanup, Q-value): all nine peptide states are covered.
3. **`k182ManagedServer`'s mocked managed step has no `pending`**: existing tests (KIT-182 T9 (c)) that are not declared
   edits would break on `managed_step$pending()`. The managed check therefore reads it only when it is a function.
4. **Scope grew**: the ticket's 21 + 18 names give 123 files at staging 2ec492a1 (the ticket's 111 at ec27f69e; the added
   ones are the test files that tickets merged since touched), 124 with the new file.
5. **`test-prot-norm-core.R` base** is 1543 passed / 319 failed (newest committed record, train 41, `merge-train-20261130c-tests-head.tsv`),
   not the ticket's 1547 / 307. The ticket's relative clause (6.2) applies: head predicted 1483 passed / 379 failed (60 new failures).
6. **Timing basis**: the newest committed timings give 626.9 test minutes for the 123 files (the ticket: 351.6 for 111), mostly
   `test-kit247-design-resave.R` (66.9), `test-kit266-limpa-combined-qc-figure.R` (43.0), `test-kit277-resave-carried-through.R` (38.7),
   `test-prot-norm-core.R` (36.2). The six-shard 80-minute shard assumption of the ticket's section 10 does not hold (one file
   is 67 minutes). See runs.tsv for the restated plan.
7. `diaPreNormalisationStepName` has no caller left after text 2 (kept: the ticket says it stays; only a comment in
   `R/mod_prot_norm_session_helpers.R` names it).
