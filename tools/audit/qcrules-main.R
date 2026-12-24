# Audit probe (not for merging)
trees <- c(v090 = system("git rev-parse v0.9.0^{commit}", intern = TRUE), v092 = system("git rev-parse v0.9.2^{commit}", intern = TRUE),
  base = "caf1066ba5155c95f93caf326a21f6daaafb5370", head = "a594ffa841ef46dec04ce4d13abf9f8cd2e946f6")
print(trees); top <- file.path(tempdir(), "trees"); dir.create(top); out <- "audit-out"; dir.create(out)
for (n in names(trees)) { d <- file.path(top, n); dir.create(d); stopifnot(system(sprintf("git archive %s | tar -x -C %s", trees[[n]], d)) == 0) }
rs <- function(script, ...) { s <- system2("Rscript", c(file.path("tools/audit", script), ...), stdout = TRUE, stderr = TRUE)
  cat(grep("^(GEN|REPLAY|RESUME)|Error|rror in", s, value = TRUE), sep = "\n"); if (!is.null(attr(s, "status"))) cat("STATUS", attr(s, "status"), tail(s, 15), sep = "\n") }
st <- file.path(tempdir(), "stores")
for (n in c("base", "head")) rs("qcrules-gen.R", file.path(top, n), file.path(out, n), "defaults")
b <- tryCatch(read.delim(file.path(out, "base/defaults.tsv")), error = function(e) NULL); h <- tryCatch(read.delim(file.path(out, "head/defaults.tsv")), error = function(e) NULL)
if (!is.null(b) && !is.null(h)) { d <- b$sha != h$sha; cat("DEFAULTS n", nrow(b), "differ", sum(d), "\n"); print(as.data.frame(table(h[d, c("method", "slot")]))); print(table(differ_non_sum = d & h$method != "sum")) }
rs("qcrules-gen.R", file.path(top, "v090"), file.path(st, "v090"), "store", "plus1")
rs("qcrules-gen.R", file.path(top, "v092"), file.path(st, "v092"), "store", "plain")
rs("qcrules-gen.R", file.path(top, "head"), file.path(st, "head"), "store", "plus1")
for (n in c("base", "head")) for (s in c("v090", "v092")) rs("qcrules-replay.R", file.path(top, n), file.path(st, s))
rs("qcrules-replay.R", file.path(top, "head"), file.path(st, "head"))
