# macOS: the plain launcher's own functions, sourced (no installed package), start a worker process in spaced folders;
# and R's start-up with TMPDIR paths whose UTF-8 bytes are 0x85 or 0xA0 (white space to some C libraries).
E <- new.env(); for (e in parse("R/utils_workflow_execution.R", encoding = "UTF-8")) tryCatch(eval(e, E), error = function(x) cat("not defined:", conditionMessage(x), "\n"))
assign("%||%", function(a, b) if (is.null(a)) b else a, E)
say <- function(...) cat("AUDIT MACOS ", ..., "\n", sep = "")
for (label in c("Analyse-data", "d\u00e0ta \u00c5", "d\u00e0ta\u00c5", "Analyse\u00a0data", "Analyse\u3000data", "A\tb", "Analyse  my data")) tryCatch({
    folder <- file.path(normalizePath(tempdir()), label, "request"); dir.create(folder, recursive = TRUE)
    config <- list(launcher = "process", library = .libPaths()[1], root = dirname(folder)); path <- file.path(folder, "request.rds"); saveRDS(1, path)
    unit <- paste0("multischolarwfxaudit", Sys.getpid(), "-", match(label, label), ".service")
    E$workflowLaunchProcess(config, unit, "worker", "cat('WORKER', tempdir(), '|', getwd(), '\n')", path, "x", 60)
    repeat { s <- E$workflowProcessState(unit); if (!identical(s$SubState, "running")) break; Sys.sleep(0.05) }
    say(encodeString(label), ": ", s$SubState, " exit ", s$ExitStatus, " outside ", !startsWith(E$workflowUnitScratch(config, folder, "worker"), folder), " log ",
        paste(unlist(lapply(list.files(config$root, "[.]log$", full.names = TRUE), readLines, warn = FALSE)), collapse = " / "))
    E$workflowProcessForget(unit)
}, error = function(e) say(encodeString(label), " ERROR ", conditionMessage(e)))
say("tempdir ", tempdir(), " mode ", format(file.info(tempdir())$mode))
own <- E$workflowPrivateScratch(); say("private folder ", own, " mode ", format(file.info(own)$mode))
old <- paste0("/var/tmp/", E$workflowScratchPrefix(), "old"); dir.create(old); Sys.setFileTime(old, Sys.time() - 3600)
say("swept ", E$sweepWorkflowPrivateScratch(), "; own folder there ", dir.exists(own))
