# KIT-292: parse every R file of the harness (no evaluation), so that a syntax error is found before a long request, and X7 (static): the text of
# generate() in sim-k292.R equals sim-k188.R's lines 192 to 337. Exits 1 on any failure.
base <- "docs/qa/workflow-execution/kit"
files <- c("kit-292/sim-k292.R", "kit-292/score-k292.R", "kit-292/parse-check.R")
bad <- 0L
for (f in files) {
    result <- tryCatch({
        parse(file.path(base, f), keep.source = FALSE)
        "ok"
    }, error = function(e) conditionMessage(e))
    cat(sprintf("%s: %s\n", f, result))
    if (!identical(result, "ok")) bad <- bad + 1L
}
a <- readLines(file.path(base, "kit-188/sim-k188.R"))
b <- readLines(file.path(base, "kit-292/sim-k292.R"))
start <- which(startsWith(b, "generate <- function(cellname, scenario, r) {"))
x7 <- length(start) == 1L && identical(a[192:337], b[start:(start + 145L)])
cat(sprintf("X7 generate() byte-identical (sim-k188.R 192-337): %s\n", x7))
if (!x7) bad <- bad + 1L
quit(save = "no", status = if (bad) 1L else 0L)
