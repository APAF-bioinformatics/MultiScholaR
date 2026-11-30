# KIT-219 follow-up (VAL-391, AUDIT-KIT-219-impl-20261126 I08): predictions and result

**Change.** The proteomics report printed "No enrichment analysis was run for this project." also when an enrichment had stopped
being current and its files were left out of the copy (VAL-187). The four proteomics templates (`inst/reports/proteomics/`
`LFQ_report.rmd`, `TMT_report.rmd`, `DIANN_report.rmd`, `DIANN_limpa_report.rmd`; one line each, in the `enrichment_presence`
chunk's `else cat(...)`) now print one sentence for both cases, a draft for the owner's wording pass (VAL-41): "No enrichment
result of the current differential analysis is included." The lipidomics and metabolomics templates keep their sentence (not
in VAL-391). The ticket counted one test assertion; two assert the sentence on the proteomics templates and both changed to the
new sentence, same method: `test-kit219-enrichment-files-current.R` E8 (the chunk run on a folder without files, 4 templates) and
`test-prot-summary-report-templates.R` ("the enrichment section is conditional...", 4 templates). Nothing else.

**Base** = tests-first commit `a1e04ef08` (the two assertions on the new sentence, templates as on staging `2ec492a1`). **Head** = the commit with the four template lines.

| File | Base | Head | Verdict |
|---|---|---|---|
| test-kit219-enrichment-files-current.R | 153/4/0/0 (E8, one failure per template, by value) | 157/0/0/0 | fixed |
| test-prot-summary-report-templates.R | 119/4/0/0 (one failure per template, by value) | 123/0/0/0 | fixed |
| test-kit236-report-sentences.R | 321/0/0/0 | same | same |
| test-kit227-report-ruv-sentences.R | 189/0/0/0 | same | same |
| R CMD check, both sides | identical | | identical |

Dependents grep (the old sentence, over `tests/`, `R/`, `inst/`, benchmark paths excluded): only the two files above and
`test-kit219-enrichment-files-current.R` E7a and E7b, which assert the lipidomics and metabolomics templates (unchanged). The
kit236 and kit227 files run the proteomics templates' other sentences and are run as dependents. Any other verdict: stop.

**Plan and ceiling.** One shard per side, check on both sides: about 2 x (10 + 5) + 2 x 15 = 60 job-minutes = 4 core-hours
expected; ceiling 12 core-hours (decided with the item).

## Result: run 46360627787 (head `04fa76fc`, base `a1e04ef0`)

Every verdict and count as predicted: `test-kit219-enrichment-files-current.R` 153/4 to 157/0 (fixed), `test-prot-summary-report-templates.R`
119/4 to 123/0 (fixed), `test-kit236-report-sentences.R` 321/0 and `test-kit227-report-ruv-sentences.R` 189/0 (same). R CMD check: 0 ERROR,
3 WARNING, 3 NOTE on both sides, identical (6 findings, none only on one side). The base failures are the old templates not
containing the new sentence (grepl TRUE expected, FALSE actual). Cost 50.4 job-minutes = 3.36 core-hours (expected 4, ceiling 12).
No stored reference is touched and nothing waits for the re-record.
