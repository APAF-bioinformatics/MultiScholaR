library(testthat)
# Audit only (G1-42, lane H). Prints what each Save leaves and says; made-up data. The helpers are those of KIT-228.
for (expr in as.list(parse(test_path("test-kit228-integration-input-refused-save.R"), keep.source = FALSE)))
  if (is.call(expr) && identical(expr[[1L]], as.name("<-"))) eval(expr)

zzFiles <- function(dir) {
  files <- list.files(dir, recursive = TRUE)
  stats::setNames(unname(tools::md5sum(file.path(dir, files))), files)
}
zzSay <- function(case, ...) cat(sprintf("ZZ| %s | %s\n", case, paste0(..., collapse = "")))
zzMounted <- function(workflow, omic, dirs, code, runner = NULL, config = omicGuiConfig(omic)$summary) {
  shown <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(workflowOmicsManagedActions = function(omic_type) runner, .package = "MultiScholaR")
  kit172Quiet(utils::capture.output(shiny::testServer(mod_omic_summary_server, args = list(project_dirs = dirs,
    omic_type = omic, experiment_label = NULL, workflow_data = workflow, config = config), {
    session$setInputs(experiment_label = "zz", description = "d")
    code(function() { shown$n <- (shown$n %||% 0L) + 1L; session$setInputs(save_workflow_args = shown$n); output$session_summary })
  })))
}

for (class in c("lipid", "metab")) local({
  class <- class; omic <- k194Omic(class)
  setup <- function(env = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = env)
    q <- k207Normalised(file.path(root, "a"), class, da = TRUE, env = env)
    dirs <- k207Dirs(file.path(root, "p"), omic)
    list(q = q, dirs = dirs, folder = k228Folder(dirs, omic), top = k207IntegrationDir(dirs[[omic]]))
  }
  test_that(paste("B1: an analysis that cannot have files for the integration; an earlier file is on disk:", class), {
    seen <- k194Notes(); s <- setup(); text <- list()
    zzMounted(s$q$fx$workflow, omic, s$dirs, function(save) text$good <<- save())
    before <- zzFiles(s$top)
    testthat::local_mocked_bindings(omicsSummaryInputRefusal = function(...) "made-up reason.", .package = "MultiScholaR")
    seen$notes <- character()
    zzMounted(s$q$fx$workflow, omic, s$dirs, function(save) text$refused <<- save())
    zzSay(paste("B1", class), "files unchanged: ", identical(before, zzFiles(s$top)), " || page: ", gsub("\n", " / ", text$refused),
      " || notes: ", paste(seen$notes, collapse = " ~ "))
    expect_identical(zzFiles(s$top), before)
    expect_false(grepl("Integration file: [a-z]+_zz_final_s4", text$refused))
  })
  test_that(paste("B2: a managed Save that never ends or is dropped, after a good Save:", class), {
    seen <- k194Notes(); s <- setup(); text <- list()
    zzMounted(s$q$fx$workflow, omic, s$dirs, function(save) text$good <<- save())
    zzMounted(s$q$fx$workflow, omic, s$dirs, function(save) text$fail <<- save(), runner = k228FailingRunner())
    zzSay(paste("B2", class), "the worker fails, file: ", file.exists(k228Manifest(s$folder)), " || page: ", gsub("\n", " / ", text$fail))
    expect_match(text$fail, "This Save did not finish", fixed = TRUE)
  })
  test_that(paste("B3: a write that stops after the file beside the folder, then a good Save:", class), {
    seen <- k194Notes(); s <- setup(); text <- list()
    config <- omicGuiConfig(omic)$summary
    config$integration$operation <- NULL
    config$integration$write <- function(workflowData, path, ...) { writeLines("half", path); stop("disk full") }
    zzMounted(s$q$fx$workflow, omic, s$dirs, function(save) text$fail <<- save(), config = config)
    zzSay(paste("B3", class), "after the stop: ", paste(names(zzFiles(s$top)), collapse = ", "), " || page: ", gsub("\n", " / ", text$fail))
    zzMounted(s$q$fx$workflow, omic, s$dirs, function(save) text$good <<- save())
    zzSay(paste("B3", class), "after the good Save: ", paste(names(zzFiles(s$top)), collapse = ", "), " || page: ", gsub("\n", " / ", text$good))
    expect_true(file.exists(k228Manifest(s$folder)))
  })
})
for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) local({
  omic <- omic
  test_that(paste("B4: a project opened again with nothing imported: the kept text does not speak of other data:", omic), {
    root <- withr::local_tempdir(); seen <- k194Notes()
    dirs <- list(base_dir = root, source_dir = file.path(root, "scripts", omic), integration_dir = file.path(root, "integration"),
      results_dir = file.path(root, "results", omic), results_summary_dir = file.path(root, "results_summary", omic))
    for (d in unlist(dirs)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(dirs$integration_dir, omic))
    writeLines("{\"earlier\": true}", file.path(dirs$integration_dir, omic, INTEGRATION_INPUT_MANIFEST))
    before <- zzFiles(dirs$integration_dir)
    shown <- ""
    utils::capture.output(suppressMessages(suppressWarnings(shiny::testServer(mod_omic_summary_server,
      args = list(project_dirs = stats::setNames(list(dirs), omic), omic_type = omic, experiment_label = "zz",
        workflow_data = shiny::reactiveValues(tab_status = list(session_summary = "pending")), config = omicGuiConfig(omic)$summary), {
        workflow_data$state_manager <- createWorkflowSessionOwner(workflow_data, dirs, session, omic_type = omic)
        session$setInputs(experiment_label = "zz", description = "")
        session$setInputs(save_workflow_args = 1L)
        shown <<- output$session_summary
      }))))
    zzSay(paste("B4", omic), "page: ", gsub("\n", " / ", shown))
    expect_identical(zzFiles(dirs$integration_dir), before)
    expect_match(shown, "This Save wrote none.", fixed = TRUE)
    expect_false(grepl("belongs to the earlier data", shown, fixed = TRUE))
  })
})
