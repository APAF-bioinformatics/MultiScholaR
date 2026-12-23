audOut <- Sys.getenv("AUDIT_OUT")
audSha <- function(x) digest::digest(x, algo = "sha256", serialize = is.object(x) || is.list(x))
audClean <- function(x) gsub("[\t\r\n]+", " ", paste(as.character(x), collapse = " "))
audLine <- function(file, ...) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  cat(paste(vapply(list(...), audClean, ""), collapse = "\t"), "\n", sep = "", file = file, append = TRUE)
}
audBlob <- function(dir, text) {
  id <- substr(digest::digest(text, algo = "sha256", serialize = FALSE), 1L, 16L)
  path <- file.path(dir, "raw", paste0(id, ".txt"))
  if (!file.exists(path)) { dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE); writeLines(text, path, useBytes = TRUE) }
  id
}

test_that("audit dump", {
  env <- environment(guiEntryRunLane)
  state <- env$guiEntryCompareState
  lane_dir <- function() file.path(audOut, state$lane)
  value0 <- env$guiEntryOutputValue
  env$guiEntryOutputValue <- function(value, roots, name = NULL) {
    recorded <- value0(value, roots, name)
    try({
      dir <- lane_dir()
      image <- ""
      text <- NULL
      if (is.character(value)) text <- paste(value, collapse = "\n")
      else if (is.list(value) && !is.null(value$src)) {
        src <- as.character(value$src)
        image <- if (startsWith(src, "data:")) paste0("data:", digest::digest(src, algo = "md5", serialize = FALSE)) else
          if (file.exists(src)) paste0("file:", basename(src), ":", tools::md5sum(src)) else paste0("missing:", basename(src))
        text <- paste("alt:", value$alt)
      } else if (is.list(value) && !is.null(value$html)) text <- paste(as.character(value$html), collapse = "\n")
      else if (is.list(value)) text <- paste(utils::capture.output(utils::str(value, vec.len = 50L, nchar.max = 2000L)), collapse = "\n")
      audLine(file.path(dir, "index.tsv"), state$step, name, recorded, image, if (is.null(text)) "" else audBlob(dir, text))
    })
    recorded
  }
  artifacts0 <- env$guiEntryArtifacts
  seen <- new.env(parent = emptyenv())
  env$guiEntryArtifacts <- function(base_dir, roots) {
    recorded <- artifacts0(base_dir, roots)
    try({
      dir <- lane_dir()
      files <- sort(list.files(base_dir, recursive = TRUE, all.files = TRUE, no.. = TRUE))
      files <- files[!grepl("(^|/)\\.multischolar(/|$)|(^|/)\\.workflow|\\.duckdb|\\.wal$", files)]
      for (file in files) {
        path <- file.path(base_dir, file)
        md5 <- unname(tools::md5sum(path))
        key <- paste(state$lane, file)
        if (identical(seen[[key]], md5)) next
        seen[[key]] <- md5
        audLine(file.path(dir, "files.tsv"), state$step, file, file.size(path), md5)
        target <- file.path(dir, "files", state$step, gsub("[^A-Za-z0-9._/-]", "_", file))
        if (grepl("\\.(tsv|tab|csv|txt|json|ya?ml|ini)$", file, ignore.case = TRUE) && file.size(path) < 3e6) {
          dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE); file.copy(path, target)
        }
        if (grepl("\\.msdia\\.tar$", file)) {
          box <- tempfile("tarbox"); dir.create(box); utils::untar(path, exdir = box)
          for (entry in sort(list.files(box, recursive = TRUE, all.files = TRUE)))
            audLine(file.path(dir, "tar-entries.tsv"), state$step, file, entry, file.size(file.path(box, entry)), unname(tools::md5sum(file.path(box, entry))))
          unlink(box, recursive = TRUE)
        }
        if (grepl("\\.(docx|xlsx)$", file, ignore.case = TRUE)) {
          box <- tempfile("box"); utils::unzip(path, exdir = box)
          for (entry in sort(list.files(box, recursive = TRUE, all.files = TRUE))) {
            audLine(file.path(dir, "zip-entries.tsv"), state$step, file, entry, file.size(file.path(box, entry)), unname(tools::md5sum(file.path(box, entry))))
            if (grepl("(word/document|sharedStrings|worksheets/sheet[0-9]+)\\.xml$", entry) && file.size(file.path(box, entry)) < 3e6) {
              to <- file.path(paste0(target, ".unz"), entry)
              dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE); file.copy(file.path(box, entry), to)
            }
          }
          unlink(box, recursive = TRUE)
        }
      }
    })
    recorded
  }
  # The states without the 10-digit rounding, for the last step only (the digest of every committed state at full precision).
  exact_env <- new.env(parent = env)
  exact <- env$guiEntryCanonical
  body(exact) <- do.call(substitute, list(body(exact), list(signif = quote(audNoRound))))
  environment(exact) <- exact_env
  exact_env$guiEntryCanonical <- exact
  exact_env$audNoRound <- function(x, digits) x
  digests0 <- env$guiEntryStateDigests
  env$guiEntryStateDigests <- function(manager, cache) {
    recorded <- digests0(manager, cache)
    if (state$step %in% c("da", "enrichment", "summary_export")) try(for (name in names(recorded)) {
      value <- tryCatch(digest::digest(exact(withWorkflowStateScope(manager, function() manager$getState(name))), algo = "sha256"),
        error = function(e) paste("error", conditionMessage(e)))
      audLine(file.path(lane_dir(), "states-exact.tsv"), state$step, name, recorded[[name]], value)
    })
    recorded
  }
  # DT with server-side processing: the rows are registered with the session, not in the rendered text.
  session0 <- get("sessionDataURL", asNamespace("DT"))
  testthat::local_mocked_bindings(sessionDataURL = function(session, data, id, ...) {
    try({
      dir <- lane_dir()
      plain <- as.data.frame(lapply(as.data.frame(data, stringsAsFactors = FALSE), function(col) if (is.numeric(col)) sprintf("%.17g", col) else as.character(col)),
        check.names = FALSE, stringsAsFactors = FALSE)
      names(plain) <- colnames(data)
      text <- paste(c(paste(names(plain), collapse = "\t"), do.call(paste, c(unname(as.list(plain)), sep = "\t"))), collapse = "\n")
      audLine(file.path(dir, "dt.tsv"), state$step, id, nrow(plain), ncol(plain), audBlob(dir, text))
    })
    session0(session, data, id, ...)
  }, .package = "DT")
  for (lane in strsplit(Sys.getenv("AUDIT_LANES"), ",", fixed = TRUE)[[1L]]) {
    if (identical(lane, "qcui")) {
      html <- function(x) {
        text <- gsub("data-tabsetid=\"[0-9]+\"", "data-tabsetid=\"<ID>\"", as.character(htmltools::renderTags(x)$html))
        gsub("tab-[0-9]+-([0-9]+)", "tab-<ID>-\\1", text)
      }
      ui <- list(prot_peptide_DIA = mod_prot_qc_peptide_ui("x", workflowType = "DIA"),
        prot_peptide_DIA_LIMPA = mod_prot_qc_peptide_ui("x", workflowType = "DIA_LIMPA"),
        prot_protein_DIA = mod_prot_qc_protein_ui("x", workflow_type = "DIA"),
        prot_protein_DIA_LIMPA = mod_prot_qc_protein_ui("x", workflow_type = "DIA_LIMPA"),
        prot_protein_TMT = mod_prot_qc_protein_ui("x", workflow_type = "TMT"),
        prot_protein_LFQ = mod_prot_qc_protein_ui("x", workflow_type = "LFQ"))
      for (name in names(ui)) {
        text <- html(ui[[name]])
        dir.create(file.path(audOut, "qcui"), showWarnings = FALSE)
        writeLines(text, file.path(audOut, "qcui", paste0(name, ".html")), useBytes = TRUE)
        audLine(file.path(audOut, "qcui", "digests.tsv"), name, digest::digest(text, algo = "sha256", serialize = FALSE))
      }
      next
    }
    record <- guiEntryRunLane(lane)
    cat("lane", lane, "steps", length(record$steps), "seconds", record$seconds, "\n")
  }
  succeed()
})
