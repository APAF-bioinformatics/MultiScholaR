# The whole way out of a session whose replicate numbers are missing: Normalisation and the differential analysis are
# refused (no run of any group has a number); the numbers are given on the Design page and saved; the old normalised table cannot be analysed on; Quality
# Control, Normalisation and the analysis are run again and give the values of a project that had the numbers from the
# start. A session with missing numbers cannot be made by the page any more, so the save is patched to empty every
# number while the first analysis is made.

# Presses of the second pass: the same inputs, each button raised by one.
missingRouteAgain <- function(api) {
  set <- api$set
  api$set <- function(values) {
    for (id in names(values)) {
      if (is.integer(values[[id]]) && length(values[[id]]) == 1L &&
          grepl("-apply_|detect_|resolve_|finalize_qc|analyze_is|run_normalization|export_|load_filtered|run_da", id)) {
        current <- suppressWarnings(as.integer(api$input(id)))
        values[[id]] <- if (length(current) == 1L && !is.na(current)) current + 1L else values[[id]]
      }
    }
    set(values)
  }
  api
}

missingRouteInputs <- function(lane) {
  if (identical(lane$omic_type, "proteomics")) {
    if (isTRUE(lane$use_limpa)) list() else list(`normalization-ruv_mode` = "manual", `normalization-ruv_k` = 1L,
      `normalization-ruv_percentage` = 20L)
  } else {
    list(`norm-apply_itsd` = TRUE, `norm-norm_method` = "cyclicloess", `norm-ruv_mode` = "manual", `norm-ruv_k` = 1L)
  }
}

# The steps after the design up to and including the differential analysis.
missingRoutePipeline <- function(api, probe, inputs) {
  steps <- probe$steps
  ids <- names(steps)
  for (id in ids[seq(match("design", ids) + 1L, match("da", ids))]) {
    step <- steps[[id]]
    if (step$kind != "action") next
    if (!is.null(step$tab)) api$set(stats::setNames(list(step$tab), probe$tabs))
    if (identical(id, "norm")) {
      prot <- identical(probe$lane$omic_type, "proteomics")
      api$defaults(if (prot) mod_prot_norm_ui else get(paste0("mod_", if (identical(probe$lane$omic_type, "lipidomics"))
        "lipid" else "metab", "_norm_ui")), if (prot) "normalization" else "norm")
      if (length(inputs)) api$set(inputs)
      api$set(stats::setNames(list(1L), if (prot) "normalization-run_normalization" else "norm-run_normalization"))
    } else step$run(api)
    probe$flush()
  }
}

missingRouteResults <- function(probe) {
  dirs <- unlist(probe$paths[grep("^da_", names(probe$paths))])
  files <- list.files(dirs, pattern = "[.](tsv|tab|csv)$", recursive = TRUE, full.names = TRUE)
  stats::setNames(lapply(files, function(file) utils::read.delim(file, check.names = FALSE)), basename(files))
}

missingRoutePatched <- function(api, probe, inputs) {
  prot_save <- get("buildProtDesignSaveResultsPayload", asNamespace("MultiScholaR"))
  save_design <- get("buildOmicsDesignSaveDesignMatrix", asNamespace("MultiScholaR"))
  validate <- get("validateOmicsDesignAlignment", asNamespace("MultiScholaR"))
  testthat::local_mocked_bindings(
    buildProtDesignSaveResultsPayload = function(designMatrix, ...) {
      designMatrix$replicates <- NA
      prot_save(designMatrix, ...)
    },
    buildOmicsDesignSaveDesignMatrix = function(...) {
      design <- save_design(...)
      design$replicates <- NA
      design$tech_reps <- NULL
      design$tech_rep_group <- paste(design$group, design$replicates, sep = "_")
      design
    },
    validateOmicsDesignAlignment = function(...) {
      args <- list(...)
      args$requireReplicates <- FALSE
      do.call(validate, args)
    },
    omicsDesignSaveRefusal = function(...) NULL, omicsMissingNumberRefusal = function(...) NULL,
    .package = "MultiScholaR")
  api$set(stats::setNames(list("design"), probe$tabs))
  probe$steps$design$run(api)
  probe$flush()
  missingRoutePipeline(api, probe, inputs)
}

for (lane_id in c("prot_dia", "prot_dia_limpa", "prot_lfq", "prot_tmt", "lipid_canonical")) local({
  lane_id <- lane_id
  test_that(sprintf("%s: numbers given after a refused analysis give the values of a numbered project", lane_id), {
    lane <- guiEntryLane(lane_id)
    prot <- identical(lane$omic_type, "proteomics")
    inputs <- missingRouteInputs(lane)
    fresh <- kit247Lane(lane_id, "design_refusal", function(api, probe) {
      api$set(stats::setNames(list("design"), probe$tabs))
      probe$steps$design$run(api)
      probe$flush()
      missingRoutePipeline(api, probe, inputs)
      list(da = missingRouteResults(probe), notes = probe$notes())
    })
    expect_gt(length(fresh$da), 0L)

    route <- kit247Lane(lane_id, "design_refusal", function(api, probe) {
      out <- list()
      missingRoutePatched(api, probe, inputs)
      out$patched <- missingRouteResults(probe)
      press <- function(tab, id) {
        probe$clear_notes()
        api$set(stats::setNames(list(tab), probe$tabs))
        kit247Click(api, id)
        probe$flush()
        probe$notes()
      }
      norm_tab <- if (prot) "normalization" else "norm"
      da_tab <- if (prot) "da" else "de"
      run_norm <- if (prot) "normalization-run_normalization" else "norm-run_normalization"
      run_da <- if (prot) "differential_expression-run_da_analysis" else "de-run_da_analysis"
      head <- probe$head()
      # DIA: the two Quality Control steps that group runs by the number
      if (identical(lane_id, "prot_dia")) {
        # the filter reads the numbers only on the column 'replicates'
        box <- "quality_control-peptide_qc-replicate_filter-replicate_group_column"
        api$set(stats::setNames(list("replicates"), box))
        out$filter_refused <- press("qc", "quality_control-peptide_qc-replicate_filter-apply_replicate_filter")
        api$set(stats::setNames(list("group"), box))
        out$impute_refused <- press("qc", "quality_control-peptide_qc-imputation-apply_imputation")
      }
      out$norm_refused <- press(norm_tab, run_norm)
      out$da_refused <- press(da_tab, run_da)
      out$head_kept <- identical(probe$head(), head)

      # the numbers, on the Design page, as the sentence says
      builder <- function(name) paste0(if (prot) "design_matrix-" else "design-", "builder-", name)
      api$set(stats::setNames(list("design"), probe$tabs))
      design <- guiEntryReadDesign(api)
      if (prot) design$sample <- e2e_match_available_values(design$sample, api$choices(builder("selected_runs")))
      for (group in unique(design$group)) {
        api$set(stats::setNames(list(design$sample[design$group == group], group, "", "", 1L),
          builder(c("selected_runs", "factor1_select", "factor2_select", "factor3_select", "replicate_start"))))
        kit247Click(api, builder("assign_metadata"))
      }
      probe$clear_notes()
      kit247Click(api, builder("save_results"))
      kit247Confirm(api, probe$lane)
      probe$flush()
      out$saved_notes <- probe$notes()
      out$after_save <- probe$head()

      # the old normalised table: a press of the analysis does nothing but say why
      history <- probe$history()
      out$old_refused <- press(da_tab, run_da)
      out$old_kept <- identical(probe$history(), history)

      probe$clear_notes()
      missingRoutePipeline(missingRouteAgain(api), probe, inputs)
      out$again_notes <- probe$notes()
      out$da <- missingRouteResults(probe)
      out
    })

    if (identical(lane_id, "prot_dia")) {
      expect_match(route$filter_refused, "have no replicate number", all = FALSE)
      expect_match(route$impute_refused, "have no replicate number", all = FALSE)
    }
    expect_match(route$norm_refused, "have no replicate number", all = FALSE)
    expect_match(route$da_refused, "have no replicate number", all = FALSE)
    expect_true(route$head_kept)
    expect_identical(route$after_save, kit247DesignState(lane), info = paste(route$saved_notes, collapse = " | "))
    expect_true(route$old_kept, info = paste(route$old_refused, collapse = " | "))
    expect_identical(names(route$da), names(fresh$da), info = paste(route$again_notes, collapse = " | "))
    for (file in names(fresh$da)) expect_equal(route$da[[file]], fresh$da[[file]], info = file, tolerance = 1e-8)
    # the first analysis, with the numbers missing, was another one
    cat("MNROUTE", lane_id, "patched analysis equals numbered:", isTRUE(all.equal(route$patched, fresh$da)), "\n")
    cat("MNROUTE", lane_id, "old press said:", paste(route$old_refused, collapse = " | "), "\n")
  })
})
