# Test tooling only: print the values the frozen tests compare with, on this commit.
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE))
out <- normalizePath("ux-out", mustWork = FALSE)
dir.create(out, showWarnings = FALSE)
out <- normalizePath(out)
setwd("tests/testthat")
Sys.setenv(MULTISCHOLAR_KIT105_W1_DUMP = file.path(out, "norm-frozen.R"), NOT_CRAN = "true")
invisible(testthat::test_file("test-omic-norm-module.R", reporter = "summary", stop_on_failure = FALSE))
env <- new.env(parent = globalenv())
env$test_that <- function(...) invisible(NULL)
sys.source("test-omics-qc-core.R", envir = env)
evalq({
    say <- function(...) cat(..., "\n", sep = "", file = file.path(out, "qc-core.txt"), append = TRUE)
    for (omic in c("lipid", "metab")) {
        binding <- if (omic == "lipid") lipidomicsDeclarationBinding else metabolomicsDeclarationBinding
        itsd <- omicGuiConfig(if (omic == "lipid") "lipidomics" else "metabolomics")$qc$itsd
        fixture <- function() if (omic == "lipid") module_ci_lipid_qc_workflow(module_ci_lipid_qc_object(layout = "combined")) else module_ci_metab_qc_workflow(module_ci_metab_qc_object(layout = "combined"))
        for (pattern in c("", "^IS_", "^IS_By_Name$", "^NO_MATCH$")) {
            say("== ", omic, " pattern '", pattern, "'")
            tryCatch({
                core <- analyzeWorkflowOmicsItsd(binding, fixture()$state_manager, pattern, itsd)
                say("metrics ", qcCoreDigest(core$metrics))
                say("long ", qcCoreDigest(core$long_data))
                say("by_assay ", qcCoreDigest(core$metrics_by_assay))
                say("total ", core$total, " pattern ", core$pattern)
                say("text ", paste(deparse(core$result_text), collapse = ""))
                say("cv_plot ", qcCoreDigest(qcCorePlotParts(omicsItsdCvPlot(core$metrics))))
                say("intensity_plot ", qcCoreDigest(qcCorePlotParts(omicsItsdIntensityPlot(core$long_data))))
                say("cv_data ", qcCoreDigest(omicsItsdCvPlot(core$metrics)$data))
            }, error = function(e) say("refused: ", paste(deparse(conditionMessage(e)), collapse = "")))
        }
    }
}, list2env(list(out = out), envir = env))
