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
  all_files <- function(dir) paste(list.files(dir, recursive = TRUE, all.files = TRUE), collapse = ", ")
  flat <- function(x) gsub("\n", " / ", x)
  test_that(paste("D1: the finished table is written but this line has no input to write, three presses:", class), {
    seen <- k194Notes(); s <- setup(); text <- list()
    testthat::local_mocked_bindings(omicsIntegrationInputSource = function(...) NULL, .package = "MultiScholaR")
    zzMounted(s$q$fx$workflow, omic, s$dirs, function(save) for (i in 1:3) {
      text[[i]] <<- save()
      zzSay(paste("D1", class, i), flat(text[[i]]), " || files: ", all_files(s$top))
    })
    zzSay(paste("D1", class), "notes: ", paste(seen$notes, collapse = " ~ "))
    expect_false(grepl("once more", text[[3L]]))
    expect_length(list.files(s$top, "^earlier_"), 0L)
  })
  test_that(paste("D2: the worker finishes the top file and dies before the input, then a good Save:", class), {
    seen <- k194Notes(); s <- setup(); text <- list()
    file <- file.path(s$top, paste0(omic, "_zz_final_s4.RDS"))
    runner <- list(progress = function(...) list(inc = function(...) NULL, close = function() NULL), retrying = function() FALSE,
      run = function(actions, done = NULL, failed = NULL, dropped = NULL) {
        dir.create(s$top, showWarnings = FALSE, recursive = TRUE); writeLines("whole", file)
        failed(simpleError("managed action ended: worker_failed"))
      })
    zzMounted(s$q$fx$workflow, omic, s$dirs, function(save) text$first <<- save(), runner = runner)
    zzSay(paste("D2", class), "first: ", flat(text$first), " || files: ", all_files(s$top))
    zzMounted(s$q$fx$workflow, omic, s$dirs, function(save) text$second <<- save())
    zzSay(paste("D2", class), "second: ", flat(text$second), " || files: ", all_files(s$top))
    expect_match(text$second, paste0("Integration file: ", omic, "_zz_final_s4.RDS"), fixed = TRUE)
    expect_true(file.exists(file.path(s$folder, "integration_input.json")))
  })
  test_that(paste("D4: a table without an input, then Undo's removal, then another file under its name, then a Save:", class), {
    seen <- k194Notes(); s <- setup()
    file <- file.path(s$top, paste0(omic, "_zz_final_s4.RDS"))
    testthat::local_mocked_bindings(omicsIntegrationInputSource = function(...) NULL, .package = "MultiScholaR")
    zzMounted(s$q$fx$workflow, omic, s$dirs, function(save) save())
    before <- tools::md5sum(file)
    removeOmicIntegrationInput(s$top, omic)
    expect_identical(tools::md5sum(file), before)
    writeLines("somebody else's finished table", file)
    zzMounted(s$q$fx$workflow, omic, s$dirs, function(save) save())
    zzSay(paste("D4", class), "files: ", all_files(s$top))
    expect_identical(readLines(file.path(s$top, paste0("earlier_", basename(file)))), "somebody else's finished table")
  })
  test_that(paste("D5: first press writes a table without an input and its publication fails, the second finishes it:", class), {
    seen <- k194Notes(); s <- setup(); text <- list()
    runner <- k228RetryRunner(function() {
      dir.create(s$top, showWarnings = FALSE, recursive = TRUE)
      writeLines("whole", file.path(s$top, paste0(omic, "_zz_final_s4.RDS")))
    }, "done")
    zzMounted(s$q$fx$workflow, omic, s$dirs, function(save) for (i in 1:2) {
      text[[i]] <<- save(); zzSay(paste("D5", class, i), flat(text[[i]]), " || files: ", all_files(s$top))
    }, runner = runner)
    named <- grepl(paste0("Integration file: ", omic, "_zz_final_s4.RDS"), text[[2L]], fixed = TRUE)
    expect_identical(named, file.exists(file.path(s$top, paste0(omic, "_zz_final_s4.RDS"))))
  })
})
