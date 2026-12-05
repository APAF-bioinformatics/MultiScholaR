# KIT-293: parse every R file of the harness (no evaluation), so that a syntax error is found before a long request; X7' (static): the text of
# generate() in sim-k293.R equals sim-k188.R's lines 192 to 337 (which sim-k292.R's generate() equals byte for byte, KIT-292 X7) except at the
# lines tagged `# D1` and `# D3` (ticket 5.1, D6): the two D1 lines replace exactly the two original effect lines, 10 D3 lines are added, and
# nothing else differs; and the scorer's self-test X6 (`score-k293.R selftest`, run as a child process). Exits 1 on any failure.
base <- "docs/qa/workflow-execution/kit"
files <- c("kit-293/sim-k293.R", "kit-293/score-k293.R", "kit-293/parse-check.R")
bad <- 0L
for (f in files) {
    result <- tryCatch({
        parse(file.path(base, f), keep.source = FALSE)
        "ok"
    }, error = function(e) conditionMessage(e))
    cat(sprintf("%s: %s\n", f, result))
    if (!identical(result, "ok")) bad <- bad + 1L
}
a <- readLines(file.path(base, "kit-188/sim-k188.R"))[192:337]
b_all <- readLines(file.path(base, "kit-293/sim-k293.R"))
start <- which(startsWith(b_all, "generate <- function(cellname, scenario, r) {"))
stopifnot(length(start) == 1L)
end <- start + which(b_all[(start + 1L):length(b_all)] == "}")[[1L]]
b <- b_all[start:end]
changed <- c("    n_eff <- round(0.2 * n_feat)", "    signs <- sample(rep(c(1, -1), c(round(n_eff / 2), n_eff - round(n_eff / 2))))")
tagged <- grepl("# D[13]$", b)
d1 <- grepl("# D1$", b)
d3 <- grepl("# D3$", b)
x7 <- length(a) == 146L && sum(a %in% changed) == 2L && sum(d1) == 2L && sum(d3) == 10L && identical(a[!(a %in% changed)], b[!tagged])
cat(sprintf("X7' generate() equals sim-k188.R 192-337 except 2 D1 lines (replacing the 2 original effect lines) and 10 D3 lines: %s (D1 %d, D3 %d, block %d lines)\n",
    x7, sum(d1), sum(d3), length(b)))
if (!x7) bad <- bad + 1L
out <- "k293-parse"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
self <- system2("Rscript", c(file.path(base, "kit-293/score-k293.R"), "selftest", out))
cat(sprintf("X6 scorer self-test exit status: %d\n", self))
if (!identical(as.integer(self), 0L)) bad <- bad + 1L
quit(save = "no", status = if (bad) 1L else 0L)
