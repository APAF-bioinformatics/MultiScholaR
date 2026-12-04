# KIT-312 outcome (implementer's draft; the coordinator writes the ledger)

Branch kit-312, head 0507706c2 (merges kit-312-protfilt and kit-312-gui; base staging 2d31cd496, whose R/ and tests/ equal 1043dd58 = tag v0.9.1 code).
Not done here: the SEQC probe (branch kit-312-probe, folder probe/, another implementer).

## What the head does
- Section A/B (earlier commits): protected variants of the lipid/metab intensity filter, the transcriptomics expression filter, the DIA peptide intensity and replicate filters and the protein missingness and replicate filters (all of DIA, TMT, LFQ); the RUV-step consistency rule (protected list = supplied list, classed refusal otherwise); removal of the supplied controls at the end of the RUV step in every omic; limpa: RUV-step removal and consistency only (no in-scope filter).
- Section C (earlier commits): the list is typed once, in the design tab of both design UIs, saved on the bus (`ruv_control_list`), compared by KIT-247's re-save rule, shown read only in the normalisation tab.
- Item 2 (15aab13b5): the QC modules pass the bus list as `protected_features`. The four proteomics modules (peptide intensity, peptide replicate, protein intensity, protein replicate), managed route and in-process route, through `qcWithBusControls`. The shared lipid/metab intensity tab and the transcriptomics expression-filter tab did NOT pass it either (only the step builders accepted it); they now do (`qcBusControls`). With no list the request is the request it was (E1 of KIT-251 still expects the identical parameter list).
- Item 3 (8b788ca51): every in-scope filter records the controls it kept although they failed its own rule, in the state's args (`qc_protected_kept`, by operation). The record carries per filter step `protected_kept` (count), `protected_kept_sha256`, `kept_complete`, `kept_incomplete`; the RUV step carries `ruv_control_count_kept_by_exemption` (one count over every filter) in its product value (so the GUI result line, which already read that name, now has it: lipid/metab and classic proteomics) and in its record outcomes; the RUV summary has one row and, when the count is above 0, one methods sentence ("n supplied controls were kept through the quality filters, which would otherwise have removed them."; draft for the owner's wording). Nothing is written for a run without a list.

## Definitions and deviations to decide or read (plain)
1. "Kept" means: failed the filter's own rule, was rescued by the exemption, and was not removed by a later rule (a gene still goes at zero variance). A control with no value anywhere is not counted (it is not exempt).
2. `kept_complete` / `kept_incomplete`: complete = a value in every design sample at that filter. The peptide-level filters (DIA peptide intensity, peptide replicate) cannot tell a protein's completeness (the replicate filter reads no quantities): there `protected_kept` counts the controls with at least one rescued peptide and the two complete fields are NA. This differs from the ticket's reading of the fields for those two steps.
3. The transcriptomics result panel (`trxRuvDesignResult`) shows no supplied-list line today, so the trx RUV count reaches the record only, not the panel. limpa: not wired (no in-scope filter, no list line in its panel).
4. The note is held in `object@args[[qc_protected_kept]]`; the filter helpers carry it as an attribute `kept_by_exemption` on their return value. Existing KIT-312 helper tests that compared a protected result with the plain one now strip that attribute (`k312NoKept`).
5. Counterfactual is computed where the filter already holds the pre-exemption decision (no second kernel run): the mask before `|` in omicsIntensityFilterKeep and trxExpressionFilter, `proteins_to_remove` and the bind in the two protein helpers, `feature_passes` / `feature_retained` before the exemption in the two peptide kernels.

## Tests (how they fail on base)
- test-kit312-supplied-controls-qc-exempt.R (R1 to R4 added, assertions added to the saved-state tests): the note, its helpers and the record fields are absent on base (errors by name).
- test-kit312-qc-modules-control-list.R: the helpers are absent on base and the modules' requests carry no `protected_features` (by value). Mechanism per module: managed apply recorded, in-process step parameters captured, lipid/metab step captured, trx runner argument captured.
- None of these has run on the final code yet (see runs).

## Runs (run id and what was read: runs.tsv has the earlier ones)
- 47301450631 k312-merged-dependents-1: base staging 2d31cd496 against head 0507706c2, 136 files, predictions committed first (predictions.md, "k312-merged-dependents-1"). Result: pending, to be read per expectation by the coordinator or on resume.
- k312-check-1 (R CMD check, base against head, one small test file): request pushed to run-tests after the code; run id pending.
Earlier runs are in runs.tsv (tidied: one row per run, the two GUI dispatcher ids corrected to 47287142433 and 47296016146).

## Open
- Read 47301450631 and the check run; one bounded correction pass if a KIT-312 departure appears.
- The implementation audit (N-01..N-04, plus the points above); the session-restore gap for lipid/metab/trx (bus list not persisted) recorded earlier.
- NEWS lines (draft exists from earlier commits); owner's wording of the new record texts.
- T6b (stored 0.9.1 record replay by the runner) and the SEQC probe are not in this implementer's scope.

## Spend
spend.tsv: job minutes x 4 / 60 per job, from `gh run view --json jobs`, for the 13 runs listed in runs.tsv (243.8 core-h at the time of writing); the two runs above are added when they complete.

## Draft ledger rows (the coordinator writes the real ones)
- VAL-___ (engineering) The QC modules of every omic read the design tab's list from the bus; the shared lipid/metab tab and the transcriptomics tab did not pass it before and now do. | coordinator | implemented; KIT-312.
- VAL-___ (engineering) "Kept by exemption" = failed the filter's own rule and was kept; counted per filter step, with complete / incomplete controls apart; peptide-level filters report NA for completeness. | coordinator | implemented; KIT-312.
- REC-___ new outcome fields `protected_kept`, `protected_kept_sha256`, `kept_complete`, `kept_incomplete` (filter steps) and `ruv_control_count_kept_by_exemption` (RUV step); one row and one methods sentence in the RUV summary; extends REC-046. | coordinator.
- VAL-___ (engineering) Stored gui-entry fixture drift accepted until the VAL-410 re-record. | already decided.
