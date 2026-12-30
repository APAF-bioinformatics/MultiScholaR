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

for (class in c("lipid", "metab")) for (case in c("undone", "filter again", "write fails")) local({
  class <- class; case <- case
  omic <- k194Omic(class)
  test_that(paste("A1: a good Save, then a Save that is refused or fails: file and page text:", class, case), {
    root <- withr::local_tempdir(); seen <- k194Notes()
    q <- k207Normalised(file.path(root, "a"), class, da = TRUE)
    dirs <- k207Dirs(file.path(root, "p"), omic)
    folder <- k228Folder(dirs, omic)
    fail <- new.env(parent = emptyenv()); fail$now <- FALSE
    original <- createWorkflowArgsFromConfig
    testthat::local_mocked_bindings(createWorkflowArgsFromConfig = function(...) if (fail$now) stop("disk full") else original(...),
      .package = "MultiScholaR")
    text <- list()
    zzMounted(q$fx$workflow, omic, dirs, function(save) {
      text$good <<- save()
      text$written <<- file.exists(k228Manifest(folder))
      if (case == "undone") {
        selectWorkflowStateReference(k194Owner(q$fx), paste0(kit172Binding(class)$prefix, "_qc_complete"))
      } else if (case == "filter again") k194Apply(q$fx, q$nd, threshold = 0.1) else fail$now <- TRUE
      text$refused <<- save()
    })
    zzSay(paste("A1", class, case), "good Save wrote the file: ", text$written, " || page: ", gsub("\n", " / ", text$good))
    zzSay(paste("A1", class, case), "after the second Save, file: ", file.exists(k228Manifest(folder)), " || page: ",
      gsub("\n", " / ", text$refused), " || notes: ", paste(utils::tail(seen$notes, 3), collapse = " ~ "))
    expect_true(text$written)
    expect_false(!file.exists(k228Manifest(folder)) && grepl("Parameters saved [OK]", text$refused, fixed = TRUE))
  })
})
