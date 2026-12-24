# A session that makes its private folder and one step folder with a file in it, and waits. $2 out file, $3 action.
a <- commandArgs(TRUE)
M <- asNamespace("MultiScholaR")
p <- M$workflowPrivateScratch()
s <- M$createWorkflowUnitScratch(list(launcher = "process"), file.path("/tmp/x y", basename(a[[1L]])), "worker")
writeLines("synthetic patient table", file.path(s, "table.tsv"))
writeLines(c(Sys.getpid(), p, s), paste0(a[[1L]], ".part")); file.rename(paste0(a[[1L]], ".part"), a[[1L]])
repeat { Sys.sleep(0.5); if (file.exists(paste0(a[[1L]], ".step"))) M$workflowPrivateScratch() }
