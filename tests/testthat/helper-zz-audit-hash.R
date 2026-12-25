# Audit only: every table under the test's project folders, by content, before the app stops.
audit_dump_hashes <- function() {
  root <- tempdir()
  files <- sort(list.files(root, pattern = "[.](tsv|tab|csv|xlsx)$", recursive = TRUE))
  files <- files[grepl("/results/|/results_summary/|/scripts/|/integration/", files)]
  mask <- function(x) gsub("[0-9]{8}_[0-9]{6}", "<T>", gsub("(native-export|dia-native-import|request)-[A-Za-z0-9]+", "<ID>",
    gsub(paste0("-", Sys.getpid()), "", x)))
  for (file in files) {
    full <- file.path(root, file)
    hash <- tryCatch(if (grepl("xlsx$", file)) digest::digest(lapply(openxlsx::getSheetNames(full), function(s)
      openxlsx::read.xlsx(full, sheet = s))) else unname(tools::md5sum(full)), error = function(e) "unreadable")
    cat("AUDHASH", mask(file), hash, "\n")
  }
}
