# Runner entry of derive-v4.sh: Rscript derive-v4.R <out dir>
a <- commandArgs(trailingOnly = TRUE)
out <- if (length(a)) a[[1L]] else "k167-v4-out"
here <- file.path("docs", "qa", "workflow-execution", "kit", "kit-167", "derive-v4.sh")
st <- system2("bash", c(here, out))
if (!identical(st, 0L)) quit(status = 1L)
unlink(file.path(out, "dl"), recursive = TRUE)
