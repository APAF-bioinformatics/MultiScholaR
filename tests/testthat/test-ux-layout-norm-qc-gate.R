# Proteomics: Run is on when the table of Quality control is a protein table, whatever steps were left out; the page and
# the notice on opening it name those steps. Fixtures are those of test-kit244-limpa-pass-through.R. Synthetic data only.
library(testthat)

for (part in parse(testthat::test_path("test-kit244-limpa-pass-through.R")))
    if (is.call(part) && identical(part[[1L]], as.name("<-"))) eval(part)

gateRead <- function(manager) {
    rec <- normLayoutRecord()
    bus <- shiny::reactiveValues(tab_status = list(quality_control = "pending"), state_manager = manager,
        state_update_trigger = 0)
    data <- shiny::reactiveValues(normalization_complete = FALSE, correlation_filtering_complete = FALSE)
    out <- NULL
    shiny::testServer(normLayoutServer("proteomics", data, bus, rec), {
        session$flushReact()
        out <<- list(run = isTRUE(rec$on$run_normalization), bar = as.character(session$getOutput("bar_status")$html),
            card = as.character(session$getOutput("norm_card")$html))
    })
    out
}

# The protein table an import of label-free or TMT data saves with the design.
gateImported <- function(type = "LFQ", envir = parent.frame()) {
    fixture <- kit244Owner(type, envir = envir)
    kit244Commit(fixture, "protein_s4_initial", fixture$original)
    fixture
}

gateOff <- function(shown) {
    expect_false(shown$run)
    expect_match(shown$bar, "Not ready", fixed = TRUE)
    expect_no_match(shown$bar, "Not applied", fixed = TRUE)
}

gateOn <- function(shown, missing) {
    expect_true(shown$run)
    for (part in shown[c("bar", "card")]) {
        expect_match(part, paste0("Not applied: ", missing, ". Go back to Quality control, or run the normalisation without"),
            fixed = TRUE)
    }
}

for (type in c("LFQ", "TMT")) {
    test_that(paste(type, "- an imported protein table can be normalised, the steps left out are named"), {
        fixture <- gateImported(type)
        gateOn(gateRead(fixture$manager),
            "Accession Cleanup, Protein Intensity Filter, Duplicate Removal, Protein Replicate Filter")
    })
}

test_that("no Run before any table is saved", {
    gateOff(gateRead(kit244Owner("LFQ")$manager))
})

test_that("steps that cannot be listed leave Run on, and the failure is logged", {
    fixture <- gateImported()
    said <- character()
    testthat::local_mocked_bindings(qcStepsNotApplied = function(...) stop("no list"))
    testthat::local_mocked_bindings(log_warn = function(...) said <<- c(said, paste(...)), .package = "logger")
    expect_identical(protNormQcTable(fixture$manager), list(ready = TRUE, missing = character()))
    expect_match(said, "could not read the steps not applied: no list", fixed = TRUE)
})

test_that("DIA with limpa: no Run on a peptide table", {
    skip_if_not_installed("limpa")
    fixture <- kit244LimpaOwner(peptide = TRUE, upto = "log2_matrix")
    gateOff(gateRead(fixture$manager))
})

test_that("DIA with limpa: Run from the protein table of DPC Quantification on, the later steps named", {
    skip_if_not_installed("limpa")
    fixture <- kit244LimpaOwner(upto = "protein_dpc_quant")
    shown <- gateRead(fixture$manager)
    expect_true(shown$run)
    expect_match(shown$bar, "Between-Sample Normalisation, Peptide Count Filter. Go back to Quality control", fixed = TRUE)
})

test_that("the step list and the next line do not say Normalisation waits while Run is on", {
    fixture <- gateImported()
    status <- list(setup_import = "complete", design_matrix = "complete", quality_control = "pending",
        normalization = "pending")
    facts <- shiny::isolate(omicSavedFacts(list(tab_status = status, state_manager = fixture$manager)))
    # without a comparison Design is the step to do (approved 29 Dec); Run stays on
    states <- omicFactStates("proteomics", facts)
    expect_identical(states$word[states$key %in% c("design_matrix", "normalization")], c("Do this now", "Can run now"))
    facts$comparisons <- 1L
    states <- omicFactStates("proteomics", facts)
    expect_identical(states$word[states$key == "quality_control"], "Do this now")
    expect_identical(states$word[states$key == "normalization"], "Can run now")
    out <- omicNextStep("proteomics", "LFQ", c(facts, list(page = "normalization", state = "ready",
        button = "Run normalisation")))
    expect_match(out$text, "check the method, then press Run normalisation.", fixed = TRUE)
    closed <- omicSavedFacts(list(tab_status = status, state_manager = NULL))
    states <- omicFactStates("proteomics", closed)
    expect_identical(states$word[states$key == "normalization"], "Not ready yet")
})

test_that("a table that cannot be read leaves the tab's own rule", {
    expect_identical(protNormQcTable(structure(list(), class = "DIAStateAdapter"))$ready, NA)
    expect_identical(protNormQcTable(NULL)$ready, NA)
})

test_that("the notice on opening the page names the steps, and does not ask to finish Quality control", {
    fixture <- gateImported()
    said <- character()
    testthat::local_mocked_bindings(notifyProtNormNotApplied = function(text) said <<- c(said, text))
    kit244Quiet(shiny::isolate(runProtNormTabEntryWorkflow("normalization",
        list(state_manager = fixture$manager, tab_status = list(quality_control = "pending")),
        list(pre_norm_qc_generated = FALSE, normalization_complete = FALSE), function() NULL,
        notifyInvalidStateFn = function(currentState) stop("asked to finish Quality control"), messageFn = kit244Noop)))
    expect_identical(said, paste0("Not applied: Accession Cleanup, Protein Intensity Filter, Duplicate Removal, ",
        "Protein Replicate Filter. Go back to Quality control, or run the normalisation without them."))
})

test_that("a run on a table without the Quality control steps finishes, filters and computes as before", {
    skip_if_not_installed("limpa")
    fixture <- kit244LimpaOwner(upto = "protein_dpc_quant")
    norm <- new.env(parent = emptyenv())
    expect_true(is.na(kit244Press(fixture, norm)$error))
    expect_true(is.na(kit244Correlate(fixture, norm, "in process", 0.5, "C1")$error))
    expect_true(is.na(kit244RuvCovariates(fixture, norm, "in process", "covariates")))
    expect_match(qcNotAppliedSentence(diaStateHistory(fixture$manager), "proteomics", "DIA_LIMPA"),
        "Between-Sample Normalisation, Peptide Count Filter.", fixed = TRUE)
})
