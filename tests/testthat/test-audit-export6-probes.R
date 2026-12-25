# Third audit's third probe file (audit branches only; never merged). Lines starting AU6 are the evidence.
for (e in parse(testthat::test_path("test-audit-export5-probes.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("for")) && !grepl("test_that(", paste(deparse(e), collapse = ""), fixed = TRUE)) eval(e, environment())
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
}
au6 <- function(...) cat("AU6", ..., "\n")
# The project bound by the import's own function to its route; the technical pairs share an effect that `age` explains.
owner6 <- function(type, env) {
    real <- protNormCoreOwner
    environment(real) <- list2env(list(
        initializeDIANativeImport = function(w, p, s, format, method) initializeDIANativeImport(w, p, s,
            c(DIA = "diann", LFQ = "maxquant", TMT = "pd_tmt")[[type]], "iq"),
        makeWorkflowCheckpointProtein = function(recipe) {
            object <- makeWorkflowCheckpointProtein(recipe)
            design <- object@design_matrix
            unit <- match(design$tech_rep_group, unique(design$tech_rep_group))
            object@design_matrix$age <- c(31, 52, 40, 47, 35, 58)[unit]
            table <- object@protein_quant_table
            withr::with_seed(1, slope <- stats::rnorm(nrow(table), 0, 0.15))
            for (i in seq_len(nrow(design))) {
                run <- as.character(design$Run[i])
                table[[run]] <- table[[run]] + slope * (object@design_matrix$age[i] - 44)
            }
            object@protein_quant_table <- table
            object
        }), parent = environment(protNormCoreOwner))
    helper <- k$k212Prot
    environment(helper) <- list2env(list(protNormCoreOwner = real), parent = k)
    helper(env)
}
short6 <- function(m) paste(sprintf("%s=%s", c("formula", "block_reason", "uses_dupcor", "consensus", "averaged"), vapply(list(m$model$formula_used,
    m$model$block_reason, m$model$uses_duplicate_correlation, m$model$consensus_correlation, m$model$replicate_averaging$replicates_averaged),
    function(x) as.character(x %||% NA)[1L], "")), collapse = ", ")
for (type in c("DIA", "LFQ", "TMT")) local({
    type <- type
    test_that(paste("AU6-1", type), {
        testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL), .package = "shiny")
        fx <- owner6(type, environment())
        au6(type, "owner type:", fx$manager$workflow_type, "| label:", fx$manager$.context$store$identity$project_id)
        first <- da4(fx)
        au6(type, "A       :", short6(first))
        source <- file.path(fx$root, "saved")
        record4(fx, source)
        k$k212Export(fx, fx$norm)
        archive <- newest(fx$paths$source_dir)
        status <- function(f, s = source) workflowSummarySaveStatus(f$manager, s)
        again <- k$k212Reopen(archive, environment())
        m <- da4(again)
        au6(type, "reopened type:", again$manager$workflow_type, "| repeat, model differs in:", diff5(first$model, m$model), "| Save:", status(again))
        for (name in c("q", "lfc", "storey")) {
            again <- k$k212Reopen(archive, environment())
            da4(again, list(q = list(da_q_val_thresh = 0.01), lfc = list(treat_lfc_cutoff = 0.3), storey = list(da_significance_method = "storey"))[[name]])
            s <- status(again)
            m <- da4(again)
            au6(type, name, "changed, Save:", s, "| and back, model differs in:", diff5(first$model, m$model), "| Save:", status(again))
        }
        au6(type, "B       :", short6(da4(fx, list(formula_string = "~ 0 + group + age"))))
        m <- da4(fx)
        au6(type, "A again :", short6(m), "| tables of A:", identical(tables4(m), tables4(first)))
        new <- file.path(fx$root, "new")
        record4(fx, new)
        params <- tryCatch(workflowRecordReportParameters(file.path(new, "analysis_record.json"), list(da_block_reason = "", da_replicate_averaging = "")), error = function(e) list(da_block_reason = words(conditionMessage(e))))
        au6(type, "after a new Save | Save:", status(fx, new), "| the report is given: block reason", paste(unlist(params$da_block_reason), collapse = ","))
        # opened again later
        fx$manager$.context$da_base_fit_reference <- NULL
        m <- da4(fx)
        au6(type, "A, later:", short6(m), "| Save:", status(fx, new))
        succeed()
    })
})
