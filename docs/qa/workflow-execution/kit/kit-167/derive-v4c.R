# KIT-167 V4 retrieval attempt (VAL-1136/VAL-1140): selftest, fetch of the 8 PRIDE files once (fetch-pride.sh), then the
# derive-v4b.sh items read from that runner-side copy (no further PRIDE contact). Only aggregates are kept.
a <- commandArgs(trailingOnly = TRUE)
out <- if (length(a)) a[[1L]] else "k167-v4c-out"
kit <- file.path("docs", "qa", "workflow-execution", "kit", "kit-167")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
st <- system2("bash", c(file.path(kit, "fetch-pride.sh"), file.path(out, "selftest"), "selftest"))
if (!identical(st, 0L)) { cat("KIT167FETCH selftest failed\n"); quit(status = 2L) }
st <- system2("bash", c(file.path(kit, "fetch-pride.sh"), file.path(out, "fetch")))
file.copy(file.path(out, "fetch", "fetch-record.tsv"), file.path(out, "fetch-record.tsv"), overwrite = TRUE)
if (!identical(st, 0L)) { cat("KIT167FETCH incomplete: V4 stays at option (a)\n"); quit(status = 1L) }
st <- system2("bash", c(file.path(kit, "derive-v4b.sh"), file.path(out, "derive")),
              env = paste0("KIT167_PRIDE_COPY=", normalizePath(file.path(out, "fetch", "copy"))))
unlink(file.path(out, "derive", "dl"), recursive = TRUE)
unlink(file.path(out, "fetch", "copy"), recursive = TRUE)
unlink(file.path(out, "fetch", "work"), recursive = TRUE)
if (!identical(st, 0L)) quit(status = 1L)
