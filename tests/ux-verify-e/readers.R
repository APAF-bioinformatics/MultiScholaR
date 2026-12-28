# audit tooling: the head is put back after an error or an interrupt inside a reader. Rscript readers.R
out <- Sys.getenv("MULTISCHOLAR_UX_CAPTURE_DIR", "ux-out"); dir.create(out, recursive = TRUE, showWarnings = FALSE); out <- normalizePath(out); sink(file.path(out, "readers.txt"), split = TRUE)
suppressMessages(pkgload::load_all(".", helpers = FALSE, quiet = TRUE)); library(testthat); local_edition(3, .env = globalenv())
setwd("tests/testthat"); Sys.setenv(TESTTHAT = "true", NOT_CRAN = "true"); for (f in list.files(".", "^helper.*[.]R$")) try(sys.source(f, globalenv()))
for (f in c("test-ux-fix2-record-line.R", "test-ux-fix2-record-undo.R")) for (e in parse(f)) if (is.call(e) && identical(e[[1L]], as.name("<-"))) try(eval(e, globalenv()))
say <- function(...) cat(paste(...), "\n")
for (omic in c("lipidomics", "metabolomics")) tryCatch(local({
  p <- lineProject(omic); o <- p$owner; b <- omicsDeclarationBindings()[[omic]]; lineRun(p, lineSettings(declared = TRUE)); lineReset(p); lineRun(p, lineSettings(k = 2L, declared = TRUE, correlation = FALSE)); lineCompute(p)
  while (!identical(o$current_state, paste0(p$prefix, "_correlation_filtered")) && !is.null(lineUndo(o, omic))) NULL
  head <- o$.context$snapshot; revision <- length(unlist(o$getHistory())); inside <- NULL
  look <- function() inside <<- !identical(o$.context$snapshot, head)
  back <- function(what, x) say(omic, "|", what, "|", x, "| view differed inside", inside, "| head back", identical(o$.context$snapshot, head), "| history", length(unlist(o$getHistory())) == revision)
  back("normal", withWorkflowLineTables(o, function() { look(); "value" }))
  back("error", tryCatch(withWorkflowLineTables(o, function() { look(); stop("x") }), error = function(e) "caught error"))
  back("interrupt signalled", tryCatch(withWorkflowLineTables(o, function() { look(); rlang::interrupt() }), interrupt = function(e) "caught interrupt"))
  back("real SIGINT", tryCatch(withWorkflowLineTables(o, function() { look(); tools::pskill(Sys.getpid(), tools::SIGINT); for (i in 1:50) Sys.sleep(0.1); "not interrupted" }), interrupt = function(e) "caught interrupt"))
  back("nested, inner error", tryCatch(withWorkflowLineTables(o, function() withWorkflowLineTables(o, function() { look(); stop("x") })), error = function(e) "caught error"))
  back("restart jump", withRestarts(withWorkflowLineTables(o, function() { look(); invokeRestart("out") }), out = function() "jumped"))
  local({ local_mocked_bindings(readWorkflowOmicsState = function(...) stop("cannot read"), .package = "MultiScholaR")
    back("integration reader fails", tryCatch({ withWorkflowStateScope(o, function() omicsIntegrationInputSource(b, o)); "no error" }, error = conditionMessage)) })
  # a table of the line that is no longer open
  records <- o$.context$store$records; line <- workflowStoredLine(head)
  gone <- Find(function(s) !identical(head$states[[s$state]]$entity_id, s$result_entity_id), line); kept <- get(gone$result_entity_id, records); rm(list = gone$result_entity_id, envir = records)
  dir <- file.path(tempdir(), omic); dir.create(dir, showWarnings = FALSE)
  back(paste("not open:", gone$state, "integration"), tryCatch(format(writeOmicsIntegrationInput(b, o, dir)), error = conditionMessage))
  d <- runWorkflowOmicsPublicationInProcess(b, o, paste0(p$prefix, "_ruv_diagnostics"), list(stage = "after", part = "cheap", control_ids = NULL, offset = 0), list()); back("not open: diagnostics", d$message %||% "NO MESSAGE")
  assign(gone$result_entity_id, kept, envir = records)
}), error = function(e) say(omic, "CASE ERROR", conditionMessage(e)))
say("END")
