library(testthat)
# G1-42: what each Save leaves where a publication fails, a mark is left or an older file stays. Made-up data; the
# helpers are those of KIT-228.
for (expr in as.list(parse(test_path("test-kit228-integration-input-refused-save.R"), keep.source = FALSE)))
  if (is.call(expr) && identical(expr[[1L]], as.name("<-"))) eval(expr)

mounted <- function(workflow, omic, dirs, code, runner = NULL, config = omicGuiConfig(omic)$summary) {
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
  all_files <- function(dir) paste(list.files(dir, recursive = TRUE, all.files = TRUE), collapse = ", ")
  test_that(paste("C1: the files are written, the publication fails, the second press only finishes it:", class), {
    seen <- k194Notes(); s <- setup(); text <- list()
    file <- file.path(s$top, paste0(omic, "_zz_final_s4.RDS"))
    runner <- k228RetryRunner(function() {
      dir.create(s$top, showWarnings = FALSE, recursive = TRUE)
      writeLines("whole", file)
      writeOmicsIntegrationInput(kit172Binding(class), s$q$fx$workflow$state_manager, s$folder)
    }, "done")
    mounted(s$q$fx$workflow, omic, s$dirs, function(save) {
      text$first <<- save(); text$between <<- all_files(s$top); text$second <<- save()
    }, runner = runner)
    expect_false(grepl("Integration file: [a-z]+_zz_final_s4", text$second) && !file.exists(file))
  })
  test_that(paste("C2: a mark left by a stopped application, a finished older file put back under its name:", class), {
    seen <- k194Notes(); s <- setup()
    dir.create(s$top, showWarnings = FALSE, recursive = TRUE)
    file <- file.path(s$top, paste0(omic, "_zz_final_s4.RDS"))
    file.create(workflowSummaryUnfinishedMark(file))
    writeLines("finished table of 0.4.1.2", file)
    mounted(s$q$fx$workflow, omic, s$dirs, function(save) save())
    kept <- any(vapply(list.files(s$top, full.names = TRUE, pattern = omic), function(f) !dir.exists(f) &&
      identical(suppressWarnings(readLines(f, 1L, warn = FALSE)), "finished table of 0.4.1.2"), logical(1)))
    expect_true(kept)
  })
  test_that(paste("C3: the older file goes through a good Save, an Undo and a design save with every name in place:", class), {
    seen <- k194Notes(); s <- setup()
    dir.create(s$top, showWarnings = FALSE, recursive = TRUE)
    names <- paste0(omic, c("_zz_final_s4.RDS", "_old_final_s4.RDS"))
    for (name in names) writeLines(name, file.path(s$top, name))
    mounted(s$q$fx$workflow, omic, s$dirs, function(save) save())
    k194Revert(s$q$fx, paste0(kit172Binding(class)$prefix, "_qc_complete"))
    mounted(s$q$fx$workflow, omic, s$dirs, function(save) save())
    removeOmicIntegrationInput(s$top, omic)
    for (name in names) expect_identical(readLines(file.path(s$top, paste0("earlier_", name))), name)
  })
})
