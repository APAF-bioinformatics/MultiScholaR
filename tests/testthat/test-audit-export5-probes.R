# Third audit's second probe file (audit branches only; never merged). Lines starting AU5 are the evidence.
for (e in parse(testthat::test_path("test-audit-export4-probes.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("for")) && grepl("test-audit-export2|test-kit243", paste(deparse(e), collapse = ""))) eval(e, environment())
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
}
for (e in parse(testthat::test_path("test-kit243-summary-current-outputs.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, k)
}
au5 <- function(...) cat("AU5", ..., "\n")
flat5 <- function(x) { v <- unlist(x); v <- v[!grepl("not_tested", names(v))]; stats::setNames(as.character(v), names(v)) }
diff5 <- function(a, b) {
    a <- flat5(a); b <- flat5(b)
    keys <- union(names(a), names(b))
    keys <- keys[vapply(keys, function(n) !identical(unname(a[n]), unname(b[n])), TRUE)]
    if (!length(keys)) "none" else paste(sprintf("%s: %s -> %s", keys, unname(a[keys]), unname(b[keys])), collapse = "; ")
}
owner5 <- function(type, env) {
    # protNormCoreOwner's project, bound to the route by the import's own function.
    real <- get("protNormCoreOwner")
    fixture <- if (identical(type, "DIA")) k$k212Prot(env) else {
        body <- real
        text <- deparse(body)
        text <- sub("\"diann\", \"iq\"", if (type == "LFQ") "\"maxquant\"" else "\"pd_tmt\"", text, fixed = TRUE)
        made <- eval(parse(text = text), environment(real))
        helper <- k$k212Prot
        environment(helper) <- list2env(list(protNormCoreOwner = made), parent = k)
        helper(env)
    }
    fixture
}
for (type in c("DIA", "LFQ", "TMT")) local({
    type <- type
    test_that(paste("AU5-1", type), {
        testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL), .package = "shiny")
        fx <- owner5(type, environment())
        au5(type, "owner type:", fx$manager$workflow_type)
        first <- da4(fx)
        source <- file.path(fx$root, "saved")
        record4(fx, source)
        status <- function(f, s = source) workflowSummarySaveStatus(f$manager, s)
        k$k212Export(fx, fx$norm)
        archive <- newest(fx$paths$source_dir)
        again <- k$k212Reopen(archive, environment())
        au5(type, "reopened type:", again$manager$workflow_type, "| Save:", status(again))
        m <- da4(again)
        au5(type, "reopened, repeat | model differs in:", diff5(first$model, m$model), "| Save:", status(again))
        for (name in c("q", "lfc", "batch")) {
            again <- k$k212Reopen(archive, environment())
            use <- list(q = list(da_q_val_thresh = 0.01), lfc = list(treat_lfc_cutoff = 0.3), batch = list(formula_string = "~ 0 + group + batch"))[[name]]
            m <- da4(again, use)
            au5(type, name, "changed | formula:", m$model$formula_used, "| Save:", status(again))
            m <- da4(again)
            au5(type, name, "and back | tables same:", identical(tables4(first), tables4(m)), "| model differs in:", diff5(first$model, m$model), "| Save:", status(again))
            new <- file.path(again$root, "new")
            record4(again, new)
            m <- da4(again)
            au5(type, name, "and back, repeated | model differs in:", diff5(first$model, m$model), "| Save:", status(again, new))
            again$manager$.context$da_base_fit_reference <- NULL
            m <- da4(again)
            au5(type, name, "and back, repeated without a fit in memory | model differs in:", diff5(first$model, m$model), "| Save:", status(again, new))
        }
        m <- da4(fx, list(formula_string = "~ 0 + group + batch"))
        au5(type, "same session, batch | model:", paste(names(flat5(m$model)), flat5(m$model), collapse = "; "))
        m <- da4(fx)
        au5(type, "same session, batch and back | model differs in:", diff5(first$model, m$model))
        succeed()
    })
})
test_that("AU5-2 DIA with limpa: repeated after the store is opened again", {
    skip_if_not_installed("limpa")
    testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL), .package = "shiny")
    fx <- k$savedDaW1Owner
    fx <- protNormW1LimpaOwner()
    fx$paths$da_output_dir <- file.path(fx$root, "da")
    dir.create(fx$paths$da_output_dir)
    fx$workflow <- list2env(as.list(fx$workflow))
    outcome <- tryCatch({
        first <- da4(fx)
        source <- file.path(fx$root, "saved")
        record4(fx, source)
        au5("limpa first | model:", paste(names(flat5(first$model)), flat5(first$model), collapse = "; "))
        m <- da4(fx)
        au5("limpa repeat | model differs in:", diff5(first$model, m$model), "| Save:", workflowSummarySaveStatus(fx$manager, source))
        m <- da4(fx, list(da_q_val_thresh = 0.01))
        au5("limpa q | Save:", workflowSummarySaveStatus(fx$manager, source))
        m <- da4(fx)
        au5("limpa q and back | model differs in:", diff5(first$model, m$model), "| Save:", workflowSummarySaveStatus(fx$manager, source))
        "done"
    }, error = function(e) words(conditionMessage(e)))
    au5("limpa outcome:", outcome)
    succeed()
})
test_that("AU5-3 the page after a push for an analysis changed since the Save", {
    skip_if_not(exists("omicSummaryArgsSaved", envir = asNamespace("MultiScholaR")))
    fx <- owner5("DIA", environment())
    da4(fx)
    source <- file.path(fx$root, "saved")
    record4(fx, source)
    da4(fx, list(da_q_val_thresh = 0.01))
    testthat::local_mocked_bindings(renderText = function(expr, ...) expr, withProgress = function(message, expr, ...) expr,
        showNotification = function(...) invisible(NULL), .package = "shiny")
    testthat::local_mocked_bindings(pushProjectToGithubFromDirs = function(...) invisible(NULL), .package = "MultiScholaR")
    withr::local_options(github_org = NULL, github_user_email = NULL, github_user_name = NULL)
    output <- new.env(parent = emptyenv())
    dirs <- list(proteomics = list(source_dir = source))
    saved <- omicSummaryArgsSaved(list(workflow_args_saved = TRUE), fx$workflow, dirs$proteomics)
    omicSummaryGithub(output, "au5", "d", "o", "e", "u", "p", dirs, "proteomics", saved = saved)
    au5("push after a changed analysis | Save:", workflowSummarySaveStatus(fx$manager, source), "| page:", words(output$session_summary))
    succeed()
})
