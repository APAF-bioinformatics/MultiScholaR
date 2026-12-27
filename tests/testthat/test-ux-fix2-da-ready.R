# Audit M4: the status never says "Ready" when Run would refuse, and it names what the model adjusts for.
readyStatus <- function(da, input = list(), test_refusal = NULL, contrasts = c("B-A", "C-A", "C-B"), env = parent.frame()) {
  testthat::local_mocked_bindings(
    omicDaRunData = function(...) list(current = list(reference = "state", assay_names = c("pos", "neg", "gc"))),
    readWorkflowOmicsState = function(...) "object", workflowDaBusyText = function(...) NULL,
    workflowSessionRunningStep = function(...) NULL, .env = env)
  workflowData <- list(state_manager = list(), contrasts_tbl = data.frame(contrasts = contrasts, friendly_names = contrasts))
  da <- utils::modifyList(list(texts = c(status_ready = "Ready to test {tested}.", status_waiting = "Waiting.",
    contrasts_none = "None."), model = list(editable = TRUE), assays = "several"), da)
  binding <- list(da_test_refusal = test_refusal)
  if (!"input" %in% names(formals(omicDaReadinessText))) return(omicDaReadinessText(list(), workflowData, da, binding))
  omicDaReadinessText(list(), workflowData, da, binding, input)
}

test_that("an invalid preflight is said before the press, not 'Ready'", {
  da <- list(preflight = function(currentS4, contrastsTbl, formulaString) list(valid = FALSE, errors = "A term is missing."))
  expect_identical(readyStatus(da, list(formula_string = "~ 0 + group")), "Not ready: A term is missing.")
})

test_that("a rank test that Run would refuse is said before the press", {
  refuse <- function(manager, source, settings, contrasts) {
    if (identical(settings$da_test, "wilcoxon")) rlang::abort("Too few samples.", class = "da_rank_test_refused")
  }
  da <- list(test_choice = TRUE, model = list(editable = FALSE, formula = function(manager, source) "~ 0 + group"))
  expect_match(readyStatus(da, list(da_test = "wilcoxon"), refuse), "^Not ready: Too few samples[.]")
  expect_match(readyStatus(da, list(da_test = "edgeR_QL"), refuse), "^Ready")
})

test_that("the ready text names the unwanted factors in the model, and joins three items as 'A, B and C'", {
  da <- list(test_choice = TRUE, model = list(editable = FALSE, formula = function(manager, source) "~ 0 + group + W_1 + W_2"))
  text <- readyStatus(da, list(da_test = "edgeR_QL"))
  expect_match(text, "It also adjusts for 2 unwanted factors from the normalisation[.]$")
  expect_match(text, "B-A, C-A and C-B in pos, neg and gc", fixed = TRUE)
})
