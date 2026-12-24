import re
p='tests/testthat/helper-gui-entry.R'; t=open(p).read()
t=t.replace('guiEntryLane <- function(lane_id) {\n','guiEntryLane <- function(lane_id) {\n  if (exists("auditLanes") && !is.null(auditLanes[[lane_id]])) return(auditLanes[[lane_id]])\n',1)
t=t.replace('guiEntryFixtureDir <- function(lane) ','guiEntryFixtureDir <- function(lane) if (!is.null(lane$audit_dir)) lane$audit_dir else ',1)
t=t.replace('guiEntrySteps <- function(lane) {\n','guiEntrySteps <- function(lane) {\n  if (is.function(lane$steps)) return(lane$steps(lane))\n',1)
t=t.replace('showModal = function(ui, session = shiny::getDefaultReactiveDomain()) { log$modals <- c(log$modals, 1L); invisible(NULL) }',
 'showModal = function(ui, session = shiny::getDefaultReactiveDomain()) { log$modals <- c(log$modals, 1L); log$notes[[length(log$notes) + 1L]] <- list(type = "MODAL", message = gsub("<[^>]*>|\\\\s+", " ", paste(as.character(ui), collapse = " "))); invisible(NULL) }',1)
t=t.replace('fault$fn() else step$run(api)','fault$fn() else tryCatch(step$run(api), error = function(e) log$notes[[length(log$notes) + 1L]] <- list(type = "STEP-ERROR", message = conditionMessage(e)))',1)
t=t.replace('  settings <- guiEntryProtQcSettings()\n','  settings <- c(guiEntryProtQcSettings(), getOption("audit.qc"))\n',1)
t=t.replace('      workflow_data = workflow_data, session','      paths = paths, spec = spec, root = rootSession, workflow_data = workflow_data, session',1)
open(p,'w').write(t)
