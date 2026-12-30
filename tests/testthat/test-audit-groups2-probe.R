# Audit probe (never merge): the DIA sample quality filter (minimum peptides) leaves a group with one sample.
.ag2 <- function(...) cat("AG2", ..., "\n")
for (route in c("one group", "every group")) local({
  case <- route
  test_that(paste("AG2 DIA sample quality filter:", case), {
    precursor <- makeWorkflowCheckpointPeptide(readWorkflowCheckpointRecipe("small"))
    object <- rollUpPrecursorToPeptide(precursor, core_utilisation = NA)
    design <- as.data.frame(object@design_matrix)
    sample <- object@sample_id
    ids <- as.character(design[[sample]])
    half <- ceiling(length(ids) / 2)
    design$group <- rep(c("A", "B"), c(half, length(ids) - half))
    design$replicates <- ave(seq_along(ids), design$group, FUN = seq_along)
    design$tech_rep_group <- paste(design$group, design$replicates, sep = "_")
    object@design_matrix <- design
    .ag2(case, "design", paste(ids, design$group, collapse = " "))
    a <- ids[design$group == "A"]; b <- ids[design$group == "B"]
    low <- if (case == "one group") b[-1L] else c(a[-1L], b[-1L])
    data <- as.data.frame(object@peptide_data)
    first <- as.character(data[[sample]]) %in% low & duplicated(as.character(data[[sample]]))
    object@peptide_data <- data[!first, , drop = FALSE]
    manager <- newDIAStateAdapter(newWorkflowEntityStore(withr::local_tempdir(), "audit-groups2", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager))
    manager$.context$reference_states <- TRUE
    manager$saveState("precursor_rollup", object, list(), "fixture")
    workflow <- list2env(list(state_manager = manager, qc_params = list(peptide_qc = list()), filtering_progress = NULL))
    said <- new.env(parent = emptyenv()); said$text <- character()
    session <- shiny::MockShinySession$new()
    session$sendNotification <- function(type, message) if (identical(type, "show")) said$text <- c(said$text, paste(as.character(message$html), collapse = ""))
    out <- tryCatch(shiny::withReactiveDomain(session, withDIAStateScope(manager, function()
      runDIAReferenceSampleFilter(workflow, list(peptides_per_sample_cutoff = 2)))), error = conditionMessage)
    .ag2(case, "result", encodeString(paste(format(if (is.list(out)) out$resultText else out), collapse = " ")))
    .ag2(case, "said", encodeString(paste(said$text, collapse = " || ")))
    expect_identical(manager$current_state, "sample_filtered")
    expect_length(grep("now has one biological sample", said$text), 1L)
    if (case == "one group") expect_match(paste(said$text, collapse = " "), "Group B now has one biological sample: comparisons that use it", fixed = TRUE) else
      expect_match(paste(said$text, collapse = " "), "No group has two, so no comparison can be tested.", fixed = TRUE)
  })
})
