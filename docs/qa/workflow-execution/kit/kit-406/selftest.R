# KIT-406: syntax of the scripts and the pure self-test (rules.R), run on a plain R before any package library is built.
# Rscript selftest.R   (needs base R only)
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
for (f in c("kit406.R", "rules.R", "selftest.R", "reader.R", "summary.R", "reader-test.R", file.path("k362src", "kit362.R"))) invisible(parse(file.path(here, f)))
cat("syntax ok\n")
source(file.path(here, "k362src", "common.R"))
source(file.path(here, "rules.R"))
all_other <- function(f, kinds) unlist(lapply(kinds, function(k) f(k, rep(0:50, each = 999L), rep(1:999, times = 51L))))
st <- k406_selftest(unique(all_other(k347_unit_seed, c("draw", "perm", "full", "integration_draw", "integration_perm"))),
    unique(all_other(k362_seed, c("unstrat", "sub_draw", "sub_perm"))))
print(st[, c("check", "ok", "detail")], right = FALSE)
if (!all(st$ok)) { cat("SELFTEST FAILED\n"); quit(status = 1L) }
cat("selftest ok:", nrow(st), "checks\n")
