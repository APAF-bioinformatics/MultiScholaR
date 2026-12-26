# Audit probe only: run the same test process again with every temporary folder below oddly named folders.
if (identical(Sys.getenv("AUDN"), "1") && !nzchar(Sys.getenv("AUDN_IN")) && length(commandArgs(TRUE)) == 3L) {
  audnDir <- file.path("/tmp", paste0("n", Sys.getpid()), "Run=2", "group=x", "Protein.Ids=7", "S[1]", "A*", "a?b")
  dir.create(audnDir, recursive = TRUE)
  Sys.setenv(TMPDIR = audnDir, AUDN_IN = "1")
  audnScript <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])
  quit("no", status = system2(file.path(R.home("bin"), "Rscript"), shQuote(c("--vanilla", audnScript, commandArgs(TRUE)))))
}
if (nzchar(Sys.getenv("AUDN_IN"))) cat("AUDN tempdir", tempdir(), "\n")
