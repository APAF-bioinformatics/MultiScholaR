# Probe (never merged): does a proteomics design whose KO replicate numbers were left empty on the page (no mock: the
# page's own inputs) give another RUV-III result than the numbered design? Prints; the only expectation is that it ran.
lane_source <- readLines(testthat::test_path("helper-kit247-lane.R"))
lane_source <- sub("MultiScholaR.ruv_design_panel = FALSE", "MultiScholaR.ruv_design_panel = getOption('probe.panel', FALSE)",
  lane_source, fixed = TRUE)
eval(parse(text = lane_source))

ruv_probe <- function(lane_id, variant, empty) {
  withr::local_options(probe.panel = variant$panel)
  if (empty) {
    # the page refuses the emptied numbers on staging (proteomics), so the same numbers go into the save itself
    prot_save <- get("buildProtDesignSaveResultsPayload", asNamespace("MultiScholaR"))
    testthat::local_mocked_bindings(
      buildProtDesignSaveResultsPayload = function(designMatrix, ...) {
        designMatrix$replicates[designMatrix$group %in% "KO"] <- NA
        prot_save(designMatrix, ...)
      },
      omicsDesignSaveRefusal = function(...) NULL, .package = "MultiScholaR")
  }
  out <- new.env(parent = emptyenv())
  res <- tryCatch(kit247Lane(lane_id, "design_refusal", function(api, probe) {
    steps <- probe$steps
    ids <- names(steps)
    api$set(stats::setNames(list("design"), probe$tabs))
    design <- guiEntryReadDesign(api)
    design$sample <- e2e_match_available_values(design$sample, api$choices("design_matrix-builder-selected_runs"))
    b <- function(name) paste0("design_matrix-builder-", name)
    groups <- unique(design$group)
    for (i in seq_along(groups)) {
      api$set(stats::setNames(list(groups[[i]]), b("new_factor")))
      api$set(stats::setNames(list(i), b("add_factor")))
    }
    for (i in seq_along(groups)) {
      api$set(stats::setNames(list(design$sample[design$group == groups[[i]]], groups[[i]], "", "",
        1L),
        b(c("selected_runs", "factor1_select", "factor2_select", "factor3_select", "replicate_start"))))
      api$set(stats::setNames(list(i), b("assign_metadata")))
    }
    api$set(stats::setNames(list("KO", "WT", "~ 0 + group"), b(c("contrast_group1", "contrast_group2", "formula_string"))))
    api$set(stats::setNames(list(1L), b("add_contrast")))
    api$set(stats::setNames(list(1L), b("save_results")))
    probe$flush()
    rest <- ids[seq(match("design", ids) + 1L, match("session_export", ids) - 1L)]
    for (id in rest) {
      step <- steps[[id]]
      if (id %in% c("norm_refusal", "da_refusal") || step$kind != "action") next
      if (!is.null(step$tab)) api$set(stats::setNames(list(step$tab), probe$tabs))
      if (id == "norm") {
        api$defaults(mod_prot_norm_ui, "normalization")
        api$set(variant$inputs)
        api$set(list(`normalization-run_normalization` = 1L))
      } else step$run(api)
      probe$flush()
    }
    manager <- probe$manager()
    withDIAStateScope(manager, function() {
      object <- manager$getState(manager$current_state)
      design_now <- object@design_matrix
      out$state <- manager$current_state
      out$replicates <- paste(design_now$tech_rep_group, collapse = " ")
      out$table <- as.data.frame(object@protein_quant_table)
      out$design <- as.data.frame(design_now)
      args <- object@args
      flat <- unlist(args[grep("ruv", names(args), ignore.case = TRUE)])
      out$ruv <- flat[grep("(^|[._])(k|best_k|ruvK|ruv_k|k_max|k_estimate|percentage|replicate_structure|block_reason)$", names(flat))]
    })
    out$notes <- probe$notes()
    invisible()
  }), error = function(e) out$error <- conditionMessage(e))
  as.list(out)
}

variants <- list(
  panel_estimated = list(panel = TRUE, inputs = list(`normalization-ruv_design` = "groups_all_features")),
  panel_k1 = list(panel = TRUE, inputs = list(`normalization-ruv_design` = "groups_all_features",
    `normalization-ruv_k_rule` = "user", `normalization-ruv_k_user` = 1L)),
  radio_manual = list(panel = FALSE, inputs = list(`normalization-ruv_mode` = "manual", `normalization-ruv_k` = 1L,
    `normalization-ruv_percentage` = 20L)),
  radio_auto = list(panel = FALSE, inputs = list(`normalization-ruv_mode` = "automatic")))

test_that("probe: empty KO replicate numbers and RUV-III", {
  say <- function(...) cat("NARUV ", ..., "\n", sep = "")
  for (lane_id in c("prot_tmt", "prot_lfq", "prot_dia")) for (name in names(variants)) {
    a <- ruv_probe(lane_id, variants[[name]], FALSE)
    b <- ruv_probe(lane_id, variants[[name]], TRUE)
    head <- paste(lane_id, name)
    say(head, " error numbered=", a$error %||% "none", " | empty=", b$error %||% "none")
    say(head, " state ", a$state %||% "-", " / ", b$state %||% "-")
    say(head, " names numbered: ", a$replicates %||% "-")
    say(head, " names empty:    ", b$replicates %||% "-")
    say(head, " ruv numbered: ", paste(names(a$ruv), a$ruv, sep = "=", collapse = " "))
    say(head, " ruv empty:    ", paste(names(b$ruv), b$ruv, sep = "=", collapse = " "))
    if (!is.null(a$table) && !is.null(b$table)) {
      numeric <- names(a$table)[vapply(a$table, is.numeric, logical(1))]
      same_shape <- identical(dim(a$table), dim(b$table)) && all(numeric %in% names(b$table))
      largest <- if (same_shape) max(abs(as.matrix(a$table[numeric]) - as.matrix(b$table[numeric])), na.rm = TRUE) else NA
      say(head, " table ", paste(dim(a$table), collapse = "x"), " / ", paste(dim(b$table), collapse = "x"),
        " identical=", identical(a$table, b$table), " largest difference=", largest)
      w <- grep("^W_?[0-9]+$", names(a$design), value = TRUE)
      say(head, " factors ", paste(w, collapse = ",") , " identical=", identical(a$design[w], b$design[w]))
    }
    said <- grep("replicat|did not|could not|Error|factor", b$notes %||% character(), value = TRUE, ignore.case = TRUE)
    say(head, " notes (empty): ", paste(utils::head(said, 3), collapse = " || "))
  }
  expect_true(TRUE)
})
