# KIT-307 predictions (committed before any run; VAL-523)

Change: the typed RUV control list is read one identifier per line (`omicNormParseControlList`, R/mod_omic_norm_panels.R, used by
`omicNormRuvDesignChoice`); the box label is a draft. Scripted `ruv_control_ids` vectors, recorded requests and replay are untouched
(only the ids, never the typed text, are recorded).

## New file tests/testthat/test-kit307-ruv-control-list-lines.R (5 tests, 12 expectations), base tree plus the file versus head

Head: 12 passed, 0 failed.

Base: 3 passed, 9 failed, all by value (every row reads the list through `omicNormRuvDesignChoice`, which the base has):

| Test | Fails on base | Passes on base |
|---|---|---|
| T1 a space survives | both (2): split at the space | none |
| T2 mixed list | 1 | none |
| T3 empty and white-space lines | the first (spaces inside "A b") (1) | duplicates dropped, an all-blank list refused (2) |
| T4 old separators | "P1, P2, P3", "P1;P2", "P1 P2" (3) | "P1\nP2" (1) |
| T5 label | exact text, no "commas" (2) | none |

## Dependents (base 99be4823 versus head), files: test-omic-norm-ruv-design, test-kit129-run-path, test-kit174-ruv-grouping,
test-kit304-prot-ruv-default, test-kit306-limpa-ruv-failed-stops, test-omic-gui-config

Verdict `same` for every file. The seven expectations in test-omic-norm-ruv-design.R that typed a list with commas, semicolons or
spaces now type it one per line (same expected ids), so that file stays 1153 passed on both builds (base reads a newline as white
space, head as the separator). Any other difference is unpredicted and fires the stop rule.

## R CMD check

No new finding against base.
