source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)
.audl_family <- function(omic, env = parent.frame()) if (omic == "transcriptomics") .uxn_rna(env) else .uxn_wide(omic)
.audl_prefix <- c(lipidomics = "lipid", metabolomics = "metab", transcriptomics = "trx")
.audl_tools <- function(driver, omic) {
  text_of <- function(selector) as.character(driver$get_js(sprintf(
    "Array.from(document.querySelectorAll(%s)).map(function(e){return e.innerText;}).join('\\n')",
    jsonlite::toJSON(selector, auto_unbox = TRUE))))
  settle <- function() { Sys.sleep(3); e2e_wait_for_idle(driver, timeout = 600000L); Sys.sleep(2) }
  list(text_of = text_of, settle = settle,
    page = function(x) text_of(sprintf("[id='%s']", e2e_input_id(omic, "da", x))),
    press = function(part) { e2e_click_testid(driver, paste0(.audl_prefix[[omic]], "-summary-", part), timeout = 300000L); settle() },
    answer = function(part) { driver$get_js(sprintf("var b=document.querySelector('[id$=%s]'); if (b) b.click(); true", part)); settle() })
}
.audl_docx <- function(root) {
  files <- list.files(root, "[.]docx$", recursive = TRUE, full.names = TRUE)
  files <- files[grepl("report", basename(files), fixed = TRUE) & !grepl("_backup_", files, fixed = TRUE)]
  if (!length(files)) return(NA_character_)
  folder <- tempfile("docx")
  utils::unzip(files[[length(files)]], exdir = folder)
  text <- paste(readLines(file.path(folder, "word", "document.xml"), warn = FALSE), collapse = "")
  gsub("<[^>]+>", "", gsub("</w:p>", "\n", text))
}
.audl_contrasts <- function(paths) {
  file <- list.files(paths$results_summary_dir, "^contrasts_tbl[.]tab$", recursive = TRUE, full.names = TRUE)
  if (length(file)) readLines(file) else "no contrasts table in the copy"
}
