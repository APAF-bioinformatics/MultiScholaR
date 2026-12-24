say <- function(...) cat("AUDIT OUTDIR ", ..., "\n", sep = "")
show <- function(d) for (x in c(d, paste0(d, "_prev"))) say("  ", basename(x), ": ", if (!dir.exists(x)) "absent" else paste(vapply(list.files(x, full.names = TRUE), function(f) paste0(basename(f), "=", tryCatch(readLines(f, 1), error = function(e) "?")), ""), collapse = ", "))
run <- function(what, d, before = NULL, after = NULL) {
    say("--- ", what); w <- character()
    v <- tryCatch(withCallingHandlers(MultiScholaR::createOutputDir(d, FALSE), warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") }),
        error = function(e) paste("ERROR", conditionMessage(e)))
    say("  returned ", v, "; warnings: ", paste(w, collapse = " | ")); show(d) }
fill <- function(d, text) { dir.create(d, recursive = TRUE, showWarnings = FALSE); writeLines(text, file.path(d, "result.txt")) }
root <- commandArgs(TRUE)[[1L]]; dir.create(root, recursive = TRUE, showWarnings = FALSE)
d <- file.path(root, "out put"); fill(d, "new"); fill(paste0(d, "_prev"), "older"); run("ordinary, target exists", d)
if (identical(.Platform$OS.type, "windows")) {
    d <- file.path(root, "held open"); fill(d, "new"); fill(paste0(d, "_prev"), "older")
    h <- file(file.path(d, "held.txt"), "w"); run("a file in the folder is held open", d); close(h)
} else {
    d <- file.path(root, "mounted"); fill(paste0(d, "_prev"), "older"); dir.create(d); system2("sudo", c("mount", "-t", "tmpfs", "tmpfs", shQuote(d))); system2("sudo", c("chmod", "777", shQuote(d))); fill(d, "new"); run("the folder is a mount point (another disk)", d)
    t <- file.path("/dev/shm", basename(tempfile())); fill(t, "new"); d <- file.path(root, "link"); file.symlink(t, d); run("a link to another disk", d); say("  _prev is a link to ", Sys.readlink(paste0(d, "_prev")))
}
