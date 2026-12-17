# Runner entry of derive-v4b.sh: Rscript derive-v4b.R <out dir>
a <- commandArgs(trailingOnly = TRUE)
out <- if (length(a)) a[[1L]] else "k167-v4b-out"
here <- file.path("docs", "qa", "workflow-execution", "kit", "kit-167", "derive-v4b.sh")
st <- system2("bash", c(here, out, a[-1L]))
if (!identical(st, 0L)) quit(status = 1L)
unlink(file.path(out, "dl"), recursive = TRUE)
