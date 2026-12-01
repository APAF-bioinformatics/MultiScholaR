# KIT-295 pure tests (no session, no fixture): the guard's evidence rule for "RUV not applied" (lifecycle read 5, point 2),
# the limpa correction read from the analysis record (point 3a) and the analysis record's check (point 3c). Run at the
# start of the next lifecycle send (`lifecycle.R`), which stops if one fails. FT is spent: no fixture item.
root <- Sys.getenv("K295_ROOT")
stopifnot(nzchar(root))
source(file.path(root, "docs/qa/workflow-execution/kit/kit-295/k295-cell.R"))

msg <- "Error: RUV-III cannot estimate <n> factors from <n> control observed in every sample of assay \"tl<n>\". choose a smaller k"
hist_ok <- c("initial", "metab_raw_data_s4", "metab_qc_complete", "metab_normalized", "metab_correlation_filtered")

test_that("not applied is accepted only on the app's message AND a head history without a corrected state", {
    ev <- k295NotAppliedEvidence(c(NA, msg), hist_ok, "metab_lc")
    expect_true(ev$ok)
    expect_identical(ev$class, "omics_ruv_insufficient_controls")
    # no message: the instrument supplies no reason
    expect_false(k295NotAppliedEvidence(c(NA, NA), hist_ok, "metab_lc")$ok)
    expect_false(k295NotAppliedEvidence(character(), hist_ok, "metab_lc")$ok)
    # another message
    expect_false(k295NotAppliedEvidence("Error: something else", hist_ok, "metab_lc")$ok)
    # a corrected state after the normalised one: RUV did apply
    expect_false(k295NotAppliedEvidence(msg, c(hist_ok, "metab_ruv_corrected"), "metab_lc")$ok)
    # no normalised state in the history (a renamed or skipped step)
    expect_false(k295NotAppliedEvidence(msg, c("initial", "metab_qc_complete"), "metab_lc")$ok)
    # the lipid prefix
    expect_true(k295NotAppliedEvidence(msg, sub("metab_", "lipid_", hist_ok), "lipid_canonical")$ok)
    expect_false(k295NotAppliedEvidence(msg, hist_ok, "lipid_canonical")$ok)
})

test_that("a missing corrected state alone never passes the guard; the app's notice does", {
    expect_false(k295KFound(list(k_omics = list(note = "no metab_ruv_corrected state", no_corrected_state = TRUE)), "metab_lc"))
    ok <- list(k_omics = list(source = "app notice and head history", k = "NA", applied = "FALSE",
                              reason = "omics_ruv_insufficient_controls"))
    expect_true(k295KFound(ok, "metab_lc"))
})

test_that("the limpa correction read takes the analysis record's step outcomes", {
    rec <- list(steps = list(list(operation = "protein_dpc", outcomes = list(rows = 5)),
                             list(operation = "protein_ruv_covariates",
                                  outcomes = list(k = 2, ruv_k_rule = "num_sv_be", ruv_applied = TRUE,
                                                  ruv_not_applied_reason = NULL, ruv_mode = "correction"))))
    r <- k295LimpaFromRecord(rec)
    expect_null(r$note)
    expect_identical(r$best_k, "2")
    expect_identical(r$ruv_k_rule, "num_sv_be")
    expect_true(k295KFound(list(k_proteomics = r), "prot_dia_limpa"))
    expect_false(k295KFound(list(k_proteomics = k295LimpaFromRecord(list(steps = list(list(operation = "x"))))), "prot_dia_limpa"))
    expect_false(k295KFound(list(k_proteomics = k295LimpaFromRecord(NULL)), "prot_dia_limpa"))
    na <- k295LimpaFromRecord(list(steps = list(list(operation = "protein_ruv_covariates",
                                                      outcomes = list(ruv_applied = FALSE, ruv_not_applied_reason = "k = 0")))))
    expect_true(k295KFound(list(k_proteomics = na), "prot_dia_limpa"))
})

test_that("the analysis record check withholds feature-level values and replaces control id lists by their count", {
    small <- list(schema = "multischolar.analysis_record.v1", steps = list(list(operation = "a", outcomes = list(rows = 10))),
                  design = list(samples = sprintf("S%03d", 1:180)))
    expect_true(k295RecordCheck(small)$ok)
    big <- c(small, list(features = sprintf("F%05d", 1:5000)))
    expect_false(k295RecordCheck(big)$ok)
    many <- c(small, list(tables = lapply(1:30, function(i) as.list(seq_len(900)))))
    expect_false(k295RecordCheck(many)$ok)
    withids <- list(parameters = list(ruv_control_ids = sprintf("LBL_%02d", 1:21), ruv_k = 1))
    clean <- k295RecordSanitise(withids)
    expect_identical(clean$parameters$ruv_control_ids$count, 21L)
    expect_identical(clean$parameters$ruv_k, 1)
    expect_true(k295RecordCheck(clean)$ok)
})

test_that("the record sanitiser keeps NULL elements and the order of a record (the preview hook error)", {
    rec <- list(a = NULL, b = list(ruv_control_ids = sprintf("X%02d", 1:5), c = NULL, d = 1), e = list(NULL, 2), f = "x")
    clean <- k295RecordSanitise(rec)
    expect_identical(names(clean), c("a", "b", "e", "f"))
    expect_identical(clean$b$ruv_control_ids$count, 5L)
    expect_identical(clean$f, "x")
    expect_length(clean$e, 2L)
    expect_true(k295RecordCheck(clean)$ok)
    expect_identical(k295RecordSanitise(NULL), NULL)
})
