# KIT-310 predictions (committed before the run)

Item: test-omics-module-globals.R, KIT-030 super-assignment allowlist, fails on 5319416e because KIT-308 added
`uncorrected_by_assay[[assay_name]] <<- ...` (R/func_lipid_s4_ruv_methods.R:743, R/func_metab_s4_ruv_methods.R:743).
Review: `uncorrected_by_assay <- list()` is defined at line 478 in the body of the ruvIII_C_Varying method definition
(setMethod at line 341), and the `<<-` sits in the lapply callback function(i) at line 479: a local closure accumulator.
Fix: the two files join `allowed_files` in the test; nothing changes in R/.

Predictions: base 5319416e: test-omics-module-globals.R fails (the one KIT-030 super-assignment test). Head: all tests in the file pass.
No other file is run. Ceiling 2 core-h.
