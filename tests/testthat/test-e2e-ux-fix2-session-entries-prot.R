library(testthat)

test_that("proteomics: entries typed on the Design page are not lost to a session load or the same table again", {
  .uxe_journey("proteomics")
})

# A proteomics `.rds` of the kind written before the session archives, made from a session file, with another list.
.uxe_older_rds <- function(tar, out, contrasts) {
  target <- tempfile("older")
  dir.create(target)
  opened <- openDIANativeSession(tar, target)
  manager <- opened$manager
  on.exit(closeDIAStateAdapter(manager), add = TRUE)
  withDIAStateScope(manager, function() {
    metadata <- resolveDIAStateValue(manager$.context, manager$.context$native_metadata_reference)
    current <- manager$current_state
    states <- manager$states
    history <- unlist(manager$getHistory())
    history <- history[history %in% names(states)]
    keep <- Filter(function(n) isS4(states[[n]]$data), history)
    states <- lapply(stats::setNames(keep, keep), function(n) {
      record <- states[[n]]
      record[!vapply(record, isSavedWorkflowReference, NA)]
    })
    value <- metadata[!vapply(metadata, isSavedWorkflowReference, NA)]
    value[c("project_inputs", "project_identity")] <- NULL
    if (is.null(value$workflow_type)) value$workflow_type <- manager$workflow_type
    value$r6_complete_states <- states
    value$r6_state_history <- as.list(keep)
    value$r6_current_state_name <- current
    value$current_s4_object <- states[[current]]$data
    value$correlation_filtered_s4 <- states[["correlation_filtered"]]$data %||% states[[current]]$data
    value$contrasts_tbl <- contrasts
    value$export_timestamp <- value$export_timestamp - 60
    saveRDS(value, out)
  })
  out
}

test_that("proteomics: an older .rds straight after an export opens, and the Design page lists its comparisons", {
  skip_if_no_e2e_browser()
  family <- .uxe_family("proteomics")
  app <- .uxe_window("proteomics", "OLDER-prot")
  driver <- app$driver
  e2e_with_failure_artifacts(driver, "older-prot", {
    family$analyse(app)
    .uxe_wait_for_file(file.path(app$source_dir, "filtered_session_latest.json"))
    Sys.sleep(8)
    e2e_wait_for_idle(driver, timeout = 600000L)
    before <- app$listed()
    groups <- paste0("group", rev(family$pair))
    contrasts <- data.frame(contrasts = paste(groups, collapse = "-"),
      friendly_names = paste(rev(family$pair), collapse = "_vs_"))
    contrasts$full_format <- paste0(contrasts$friendly_names, "=", contrasts$contrasts)
    older <- .uxe_older_rds(list.files(app$source_dir, "[.]msdia[.]tar$", full.names = TRUE)[[1L]],
      file.path(app$source_dir, "older.rds"), contrasts)
    said <- app$load(older)
    for (i in 1:2) {
      app$press(app$input("da", "confirm_load_session"))
      app$press(app$input("da", "confirm_replace_session"))
      Sys.sleep(8)
      e2e_wait_for_idle(driver, timeout = 600000L)
    }
    said <- paste(said, app$said())
    cat("\n---- older .rds said: ", said, "\n")
    expect_false(grepl("invalid 'path' argument", said, fixed = TRUE), info = said)
    page <- app$listed()
    expect_false(identical(page, before), info = page)
    expect_match(page, paste(rev(family$pair), collapse = "_vs_"), fixed = TRUE)
    said <- app$save()
    cat("\n---- save after it said: ", said, "\n")
    log <- as.character(as.data.frame(driver$get_logs())$message)
    expect_false(any(grepl("invalid hydration reference", log, fixed = TRUE)))
    expect_identical(app$saved(), contrasts$contrasts)
  })
})
