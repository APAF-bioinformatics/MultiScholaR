# Independent audit of f75dae08. Synthetic data. Not to be merged.
library(testthat)

auditDia <- function(numbers, column = "group") kit247Lane("prot_dia", "design_refusal", function(api, probe) {
  if (!numbers) {
    save_payload <- get("buildProtDesignSaveResultsPayload", asNamespace("MultiScholaR"))
    validate <- get("validateOmicsDesignAlignment", asNamespace("MultiScholaR"))
    testthat::local_mocked_bindings(buildProtDesignSaveResultsPayload = function(designMatrix, ...) {
      designMatrix$replicates <- NA
      save_payload(designMatrix, ...)
    }, validateOmicsDesignAlignment = function(...) {
      args <- list(...); args$requireReplicates <- FALSE
      do.call(validate, args)
    }, omicsDesignSaveRefusal = function(...) NULL, .package = "MultiScholaR")
  }
  go <- function(id) {
    probe$clear_notes(); step <- probe$steps[[id]]
    api$set(stats::setNames(list(step$tab), probe$tabs)); step$run(api); probe$flush()
    list(head = probe$head(), notes = probe$notes())
  }
  out <- list(design = go("design"))
  ids <- names(probe$steps); peptide <- grep("^qc_peptide_", ids, value = TRUE)
  cat("AUDIT peptide steps:", peptide, "\n", file = stderr())
  for (id in peptide[seq_len(match("qc_peptide_replicate_filter", peptide) - 1L)]) out$before <- go(id)
  if (identical(column, "group")) out$filter <- go("qc_peptide_replicate_filter") else {
    probe$clear_notes()
    box <- "quality_control-peptide_qc-replicate_filter-replicate_group_column"
    api$defaults(mod_prot_qc_peptide_replicate_ui, "quality_control-peptide_qc-replicate_filter") # the box is on the page first, as in a browser
    api$set(stats::setNames(list(column), box))
    cat("AUDIT box at the press:", api$input(box), "\n", file = stderr())
    kit247Click(api, "quality_control-peptide_qc-replicate_filter-apply_replicate_filter"); probe$flush()
    out$filter <- list(head = probe$head(), notes = probe$notes())
  }
  object <- probe$manager()$getState(probe$manager()$current_state)
  out$numbers <- object@design_matrix$replicates
  out$table <- as.data.frame(object@peptide_data)
  if (identical(column, "group")) out$impute <- go("qc_peptide_imputation")
  out
})

test_that("DIA without replicate numbers: the filter on 'group' runs and gives the numbered project's table; the next step still asks", {
  with <- auditDia(TRUE); without <- auditDia(FALSE)
  say <- function(...) cat("AUDIT", ..., "\n", file = stderr())
  say("numbers in the design, without:", paste(without$numbers, collapse = ","), "| with:", paste(with$numbers, collapse = ","))
  say("filter without numbers: before", without$before$head, "after", without$filter$head, "| said:", paste(without$filter$notes, collapse = " / "))
  say("imputation without numbers: after", without$impute$head, "| said:", paste(without$impute$notes, collapse = " / "))
  say("rows", nrow(with$table), nrow(without$table))
  expect_true(all(is.na(without$numbers)))
  expect_identical(with$filter$head, "replicate_filtered")
  expect_identical(without$filter$head, "replicate_filtered")
  keep <- setdiff(intersect(names(with$table), names(without$table)), c("replicates", "tech_rep_group"))
  say("columns compared:", paste(keep, collapse = ","))
  sorted <- function(x) { x <- x[keep]; x <- x[do.call(order, unname(lapply(x, as.character))), ]; rownames(x) <- NULL; x }
  expect_equal(sorted(without$table), sorted(with$table))
  expect_identical(without$impute$head, "replicate_filtered")
  expect_match(without$impute$notes, "have no replicate number", all = FALSE)
  expect_identical(with$impute$head, "imputed")
})

test_that("DIA without replicate numbers: the filter on 'replicates' is refused", {
  without <- auditDia(FALSE, "replicates")
  expect_false(identical(without$filter$head, "replicate_filtered"))
  expect_match(without$filter$notes, "have no replicate number", all = FALSE)
})

test_that("in a browser the '0 removed' sentence follows the column box", {
  skip_if_no_e2e_browser()
  app <- function() shiny::shinyApp(shiny::fluidPage(MultiScholaR::mod_prot_qc_peptide_replicate_ui("a-b-c"), shiny::actionButton("fill", "fill")),
    function(input, output, session) shiny::observeEvent(input$fill, shiny::updateSelectInput(session, "a-b-c-replicate_group_column",
      choices = c("group", "replicates", "batch", "Run"), selected = "group")))
  driver <- shinytest2::AppDriver$new(app_dir = app, name = "audit-qc-small", timeout = 30000L, load_timeout = 90000L)
  on.exit(driver$stop(), add = TRUE)
  shown <- function() isTRUE(unlist(driver$get_js("Array.from(document.querySelectorAll('p')).some(function(e){return e.offsetParent!==null && e.innerText.indexOf(\"'0 removed' is expected\")>-1;})")))
  driver$run_js("document.getElementById('fill').click()"); Sys.sleep(2)
  seen <- c(start = shown())
  for (column in c("replicates", "group", "batch", "Run", "replicates")) {
    do.call(driver$set_inputs, c(stats::setNames(list(column), "a-b-c-replicate_group_column"), wait_ = FALSE)); Sys.sleep(1.5)
    seen <- c(seen, stats::setNames(shown(), column))
  }
  cat("AUDIT sentence shown:", paste(names(seen), seen, collapse = ", "), "\n", file = stderr())
  expect_identical(unname(seen[c(1, 2, 3, 6)]), c(TRUE, FALSE, TRUE, FALSE))
})
