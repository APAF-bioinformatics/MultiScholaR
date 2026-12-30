library(testthat)
# Audit only (G1-42, lane H). Prints what each Save leaves and says; made-up data. The helpers are those of KIT-228.
for (expr in as.list(parse(test_path("test-kit228-integration-input-refused-save.R"), keep.source = FALSE)))
  if (is.call(expr) && identical(expr[[1L]], as.name("<-"))) eval(expr)

zzFiles <- function(dir) {
  files <- list.files(dir, recursive = TRUE)
  stats::setNames(unname(tools::md5sum(file.path(dir, files))), files)
}
zzSay <- function(case, ...) cat(sprintf("ZZ| %s | %s\n", case, paste0(..., collapse = "")))
zzMounted <- function(workflow, omic, dirs, code) {
  shown <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(workflowOmicsManagedActions = function(omic_type) NULL, .package = "MultiScholaR")
  kit172Quiet(utils::capture.output(shiny::testServer(mod_omic_summary_server, args = list(project_dirs = dirs,
    omic_type = omic, experiment_label = NULL, workflow_data = workflow, config = omicGuiConfig(omic)$summary), {
    session$setInputs(experiment_label = "zz", description = "d")
    code(function() { shown$n <- (shown$n %||% 0L) + 1L; session$setInputs(save_workflow_args = shown$n); output$session_summary })
  })))
}

for (class in c("lipid", "metab")) local({
  class <- class
  omic <- k194Omic(class)
  test_that(paste("A1: a good Save, an Undo to quality control, a refused Save: file and page text:", class), {
    root <- withr::local_tempdir(); seen <- k194Notes()
    q <- k207Normalised(file.path(root, "a"), class, da = TRUE)
    dirs <- k207Dirs(file.path(root, "p"), omic)
    folder <- k228Folder(dirs, omic)
    text <- list()
    zzMounted(q$fx$workflow, omic, dirs, function(save) {
      text$good <<- save()
      text$written <<- file.exists(k228Manifest(folder))
      k194Revert(q$fx, paste0(kit172Binding(class)$prefix, "_qc_complete"))
      text$refused <<- save()
    })
    zzSay(paste("A1", class), "good Save wrote the file: ", text$written, " || page after it: ", gsub("\n", " / ", text$good))
    zzSay(paste("A1", class), "file after the refused Save: ", file.exists(k228Manifest(folder)), " || page after it: ",
      gsub("\n", " / ", text$refused), " || notes: ", paste(utils::tail(seen$notes, 3), collapse = " ~ "))
    expect_true(text$written)
    expect_false(grepl("Parameters saved [OK]", text$refused, fixed = TRUE))
  })
  test_that(paste("A2: other data at quality control in a project with an earlier file; Save pressed twice; the import page:", class), {
    root <- withr::local_tempdir(); seen <- k194Notes()
    q <- k207Normalised(file.path(root, "a"), class, da = TRUE)
    dirs <- k207Dirs(file.path(root, "p"), omic)
    k228Save(q$fx$workflow, omic, dirs)
    integration <- k207IntegrationDir(dirs[[omic]])
    before <- zzFiles(integration)
    other <- k194Fixture(file.path(root, "b"), class); k194Defer(other)
    text <- character()
    zzMounted(other$workflow, omic, dirs, function(save) { text[[1L]] <<- save(); text[[2L]] <<- save() })
    scan <- integrationScanProject(integration)
    zzSay(paste("A2", class), "files before: ", paste(names(before), collapse = ", "), " || unchanged: ", identical(before, zzFiles(integration)))
    zzSay(paste("A2", class), "page: ", text[[1L]], " || second the same: ", identical(text[[1L]], text[[2L]]))
    zzSay(paste("A2", class), "import page: ", paste(scan$omics$omic, scan$omics$status, scan$omics$saved, scan$omics$reason))
    expect_identical(zzFiles(integration), before)
  })
  test_that(paste("A3: a good Save, an Undo, then a new quality-control step, then Save:", class), {
    root <- withr::local_tempdir(); seen <- k194Notes()
    q <- k207Normalised(file.path(root, "a"), class, da = TRUE)
    dirs <- k207Dirs(file.path(root, "p"), omic)
    k228Save(q$fx$workflow, omic, dirs)
    folder <- k228Folder(dirs, omic)
    prefix <- kit172Binding(class)$prefix
    k194Revert(q$fx, paste0(prefix, "_qc_complete"))
    kit172Quiet(commitWorkflowOmicsStoreStep(q$fx$owner, paste0(prefix, "_qc_finalize"), paste0(prefix, "_qc_complete"),
      q$fx$workflow$config_list, "QC complete"))
    rec <- k228Save(q$fx$workflow, omic, dirs)
    zzSay(paste("A3", class), "head ", k194Head(q$fx), " || file left: ", file.exists(k228Manifest(folder)), " || notes: ",
      paste(rec$notes, collapse = " ~ "))
    expect_false(file.exists(k228Manifest(folder)))
  })
})

for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) local({
  omic <- omic
  test_that(paste("A4: a project opened again whose earlier file is only the one beside the folder:", omic), {
    root <- withr::local_tempdir()
    seen <- k194Notes()
    dirs <- list(base_dir = root, source_dir = file.path(root, "scripts", omic), integration_dir = file.path(root, "integration"),
      results_dir = file.path(root, "results", omic), results_summary_dir = file.path(root, "results_summary", omic))
    for (d in unlist(dirs)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
    file <- file.path(dirs$integration_dir, if (omic == "transcriptomics") "transcriptomics_normalized_data.tsv" else
      paste0(omic, "_study_final_s4.RDS"))
    writeLines("earlier", file)
    workflow <- shiny::reactiveValues(tab_status = list(session_summary = "pending"))
    utils::capture.output(suppressMessages(suppressWarnings(shiny::testServer(mod_omic_summary_server,
      args = list(project_dirs = stats::setNames(list(dirs), omic), omic_type = omic, experiment_label = "zz",
        workflow_data = workflow, config = omicGuiConfig(omic)$summary), {
        workflow_data$state_manager <- createWorkflowSessionOwner(workflow_data, dirs, session, omic_type = omic)
        session$setInputs(experiment_label = "zz", description = "")
        session$setInputs(save_workflow_args = 1L)
      }))))
    zzSay(paste("A4", omic), "file left: ", file.exists(file), " || notes: ", paste(seen$notes, collapse = " ~ "))
    expect_true(file.exists(file))
  })
})
