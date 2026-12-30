library(testthat)

# The layout's "design files were not updated" notice and an import that only takes over comparisons: the notice is
# shown when the project's design files could not be written, and goes once they are.

for (file in c("test-ux-fix2-design-folder.R", "test-kit368-builder-adopts-import.R", "test-ux-fix3-design-stale.R")) {
  for (expr in parse(test_path(file))) if (is.call(expr) && identical(expr[[1L]], as.name("<-"))) eval(expr)
}

# What the Design page is told to keep in its notice (`omicsDesignKeepBehind()`).
.uxj_notice <- function(project) {
  seen <- new.env(parent = emptyenv())
  project$session$userData$omics_design_behind <- list("page:" = function(text) seen$text <- text)
  seen
}

.uxj_save <- function(project) {
  workflow <- project$workflow
  results <- shiny::isolate(buildOmicsDesignSavePayload(workflow$design_matrix, character(0),
    getWorkflowOmicsBusTables(workflow, "data_cln"), workflow$column_mapping, NULL, workflow$config_list, "~ 0 + group",
    idKey = project$config$design$id_mapping_key, unmarkedWithoutColumn = FALSE))
  results$contrasts_tbl <- shiny::isolate(workflow$contrasts_tbl)
  if (identical(project$config$shell$omic_type, "transcriptomics")) {
    results$group_levels <- project$config$design$group_levels(results$design_matrix, character())
  }
  .uxs3_in(project, runOmicsDesignCommit(results, workflow, project$paths, NULL, project$config, project$session))
}

for (omic in c("lipidomics", "metabolomics", "transcriptomics")) local({
  omic <- omic
  for (only in c(FALSE, TRUE)) local({
    only <- only
    kind <- if (only) "design-file-only" else "full"
    test_that(sprintf("a failed write puts up the files notice and Save takes it away (%s, %s)", omic, kind), {
      skip_if_not(workflowOwnerCapable())
      .uxds_events()
      project <- .uxs3_ready(omic)
      notice <- .uxj_notice(project)
      folder <- .uxs3_folder(project, project$reversed, only = only)
      held <- function(...) stop("the file is open in another program")
      told <- local({
        testthat::local_mocked_bindings(replaceOmicsDesignSet = held, writeOmicsDesignArtifacts = held,
          updateOmicsOwnDesignFolder = held)
        .uxs3_import(project, folder)
      })
      expect_identical(told$contrasts_tbl$contrasts, project$reversed)
      expect_identical(notice$text, paste("The design is loaded, but this project's design files were not updated:",
        "the file is open in another program. Press Save on the Design page to try again."))
      .uxj_save(project)
      expect_identical(.uxs3_file(project), project$reversed)
      expect_null(notice$text)
    })
  })

  test_that(sprintf("an old name=expression folder imported after a later step is taken over and written (%s)", omic), {
    skip_if_not(workflowOwnerCapable())
    seen <- .uxds_events()
    project <- .uxs3_ready(omic)
    notice <- .uxj_notice(project)
    notice$text <- "left from before"
    bare <- function(lines) sub("^.*=", "", lines[lines != "contrasts"])
    folder <- .uxs3_folder(project, c("contrasts", paste0("Changed=", project$reversed)))
    told <- .uxs3_import(project, folder)
    expect_identical(bare(told$contrasts_tbl$contrasts), project$reversed, info = paste(seen$events, collapse = " | "))
    expect_true(told$kept$comparisons)
    expect_identical(.uxs3_file(project), project$reversed)
    expect_null(notice$text)
  })
})
