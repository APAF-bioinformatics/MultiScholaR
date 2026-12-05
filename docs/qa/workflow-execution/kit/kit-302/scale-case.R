# KIT-302 scale case wrapper (section 9.3): generates the synthetic input, optionally plants one text-numeric cell, runs scale.R
# on it in its own process and returns its status. Usage (from the package root, package installed):
#   Rscript scale-case.R <case label> <target megabytes> <plant fault: yes|no> <expect: ok|fault> <check serial: yes|no> <out dir>
arguments <- commandArgs(trailingOnly = TRUE)
case_label <- arguments[[1L]]; megabytes <- arguments[[2L]]; fault <- arguments[[3L]]
expect <- arguments[[4L]]; check_serial <- arguments[[5L]]; out_dir <- arguments[[6L]]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
folder <- file.path(tempdir(), "k302-input"); dir.create(folder)
psm <- file.path(folder, "sc_PSMs.txt"); fasta <- file.path(folder, "sc.fasta")
here <- file.path("docs", "qa", "workflow-execution", "kit", "kit-302")
status <- system2("Rscript", c("--vanilla", file.path(here, "scale-generate.R"), psm, megabytes, fasta))
if (status != 0L) quit(status = 2L)
if (identical(fault, "yes")) {
  lines <- readLines(psm)
  header <- strsplit(lines[[1L]], "\t", fixed = TRUE)[[1L]]
  column <- which(header == "\"Abundance: 126\"")
  stopifnot(length(column) == 1L)
  cells <- strsplit(lines[[2L]], "\t", fixed = TRUE)[[1L]]
  cells[[column]] <- "abc"
  lines[[2L]] <- paste(cells, collapse = "\t")
  writeLines(lines, psm)
}
status <- system2("Rscript", c("--vanilla", file.path(here, "scale.R"), case_label, psm, fasta, out_dir, expect, check_serial))
quit(status = if (status == 0L) 0L else 1L)
