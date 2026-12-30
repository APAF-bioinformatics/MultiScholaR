# Probe (not for merge): after a changed-design folder import, which design do the report and the project's files hold?

probeSay <- function(...) cat("\nPROBE", PROBE_CASE, ..., "\n")

probeDriver <- function(case_id, tile, env = parent.frame()) {
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver), envir = env)
  e2e_wait_for_selector(driver, tile, timeout = 60000L)
  list(driver = driver, root = root, base = e2e_project_base_dir(root, case_id))
}

probeShow <- function(title, path) {
  if (!file.exists(path)) return(probeSay(title, "(no file)"))
  probeSay(title, path)
  cat(paste0("PROBE   ", head(readLines(path, warn = FALSE), 30L)), sep = "\n")
}

# Folder B: the saved folder with one group renamed to Zed and one sample of the other group moved into it.
probeFolderB <- function(source_dir) {
  folder <- tempfile("probe-folder-b-")
  dir.create(folder)
  files <- list.files(source_dir, full.names = TRUE)
  file.copy(files[!dir.exists(files)], folder)
  path <- file.path(folder, "design_matrix.tab")
  design <- utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  first <- design
  groups <- unique(design$group[!is.na(design$group) & design$group != ""])
  from <- groups[[1L]]
  other <- groups[[2L]]
  design$group[design$group == from] <- "Zed"
  moved <- tail(which(design$group == other), 1L)
  design$group[[moved]] <- "Zed"
  if ("replicates" %in% names(design)) design$replicates[[moved]] <- max(design$replicates[design$group == "Zed"], na.rm = TRUE) + 1L
  if ("tech_rep_group" %in% names(design)) design$tech_rep_group <- paste(design$group, design$replicates, sep = "_")
  utils::write.table(design, path, sep = "\t", row.names = FALSE, quote = FALSE)
  contrasts <- file.path(folder, "contrast_strings.tab")
  lines <- readLines(contrasts, warn = FALSE)
  lines <- gsub(paste0("group", from), "groupZed", lines, fixed = TRUE)
  lines <- vapply(lines, function(line) if (grepl("=", line, fixed = TRUE))
    paste0(gsub(from, "Zed", sub("=.*$", "", line), fixed = TRUE), sub("^[^=]*", "", line)) else line, "", USE.NAMES = FALSE)
  writeLines(lines, contrasts)
  probeSay("design A:", paste(paste(first[[1L]], first$group, sep = "="), collapse = " "))
  probeSay("design B:", paste(paste(design[[1L]], design$group, sep = "="), collapse = " "))
  probeSay("comparisons B:", paste(lines, collapse = " ; "))
  list(folder = folder, a = first, b = design, from = from, other = other, moved = design[[1L]][[moved]])
}

probeImport <- function(driver, omic, folder) {
  e2e_switch_workflow_tab(driver, omic, if (identical(omic, "proteomics")) "design_matrix" else "design", timeout = 180000L)
  e2e_click_input_id(driver, e2e_input_id(omic, "design", "show_import_modal"), timeout = 120000L)
  field <- e2e_input_id(omic, "design", if (identical(omic, "proteomics")) "import_dir_text" else "import_dir")
  e2e_wait_for_input_id(driver, field, timeout = 120000L)
  e2e_set_input_and_idle(driver, field, folder, timeout = 60000L)
  driver$get_js(paste0("window.__seen=[]; new MutationObserver(function(){",
    "document.querySelectorAll('.shiny-notification-content-text').forEach(function(e){var t=e.innerText.trim(); ",
    "if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});}).observe(document.body,",
    "{childList:true,subtree:true,characterData:true}); true"))
  e2e_click_input_id(driver, e2e_input_id(omic, "design", "confirm_import"), timeout = 120000L)
  e2e_wait_for_idle(driver, timeout = 300000L)
  for (question in c("foreign_design_confirm", "confirm_design_resave")) {
    e2e_click_optional_input_id(driver, e2e_input_id(omic, "design", question), timeout = 10000L)
    e2e_wait_for_idle(driver, timeout = 300000L)
  }
  Sys.sleep(5)
  probeSay("the import said:", substr(gsub("[[:space:]]+", " ", paste(unlist(driver$get_js("window.__seen")),
    collapse = " | ")), 1L, 900L))
}

# Every table row of the report (docx or html) that names a sample, a group or a comparison.
probeReport <- function(path, info) {
  probeSay("report file:", basename(path), file.size(path))
  if (identical(readBin(path, "raw", 2L), charToRaw("PK"))) {
    doc <- xml2::read_xml(unz(path, "word/document.xml"))
    ns <- xml2::xml_ns(doc)
    rows <- vapply(xml2::xml_find_all(doc, ".//w:tr", ns), function(row) paste(vapply(xml2::xml_find_all(row, "./w:tc", ns),
      xml2::xml_text, ""), collapse = " | "), "")
    text <- vapply(xml2::xml_find_all(doc, ".//w:p[not(ancestor::w:tbl)]", ns), xml2::xml_text, "")
  } else {
    doc <- xml2::read_html(path)
    rows <- vapply(xml2::xml_find_all(doc, "//tr"), function(row) paste(trimws(xml2::xml_text(xml2::xml_find_all(row,
      "./td|./th"))), collapse = " | "), "")
    text <- xml2::xml_text(xml2::xml_find_all(doc, "//p|//li|//pre|//code|//h1|//h2|//h3"))
  }
  samples <- info$b[[1L]]
  wanted <- rows[grepl(paste(samples, collapse = "|"), rows) | grepl("Zed|_vs_|group", rows)]
  probeSay("report rows:", length(rows), "of them naming samples/groups/comparisons:", length(wanted))
  cat(paste0("PROBE   row ", substr(head(wanted, 80L), 1L, 220L)), sep = "\n")
  words <- c(rows, text)
  old <- paste0("(^|[^A-Za-z0-9_])", info$from, "($|[^A-Za-z0-9_])|group", info$from, "|(^|[^A-Za-z])", info$from, "_vs_|_vs_", info$from, "($|[^A-Za-z])")
  probeSay("report mentions of Zed:", sum(grepl("Zed", words)), " of the old group", info$from, "as a word:", sum(grepl(old, words)))
  cat(paste0("PROBE   old ", substr(head(words[grepl(old, words)], 15L), 1L, 220L)), sep = "\n")
  told <- words[grepl("[Ss]ample|[Gg]roup|[Rr]eplicate|[Cc]omparison|Zed", words)]
  probeSay("report sentences on samples and groups:", length(told))
  cat(paste0("PROBE   text ", substr(head(told, 60L), 1L, 300L)), sep = "\n")
}

# The files a reader takes away: the project's design files, Copy to Publication's tables, and the statistics.
probeFiles <- function(base, omic, info) {
  source_dir <- file.path(base, "scripts", omic)
  probeShow("PROJECT design_matrix.tab", file.path(source_dir, "design_matrix.tab"))
  probeShow("PROJECT contrast_strings.tab", file.path(source_dir, "contrast_strings.tab"))
  everything <- list.files(base, recursive = TRUE, full.names = TRUE)
  copied <- everything[grepl("results_summary", everything) & grepl("design_matrix|contrast", basename(everything))]
  probeSay("copied design/comparison files:", paste(basename(copied), collapse = " "))
  for (path in copied[grepl("[.](tab|tsv|csv|txt)$", copied)]) probeShow("COPY", path)
  results <- everything[grepl("results/", everything) & grepl("^de_.*[.](tsv|csv)$|long_annot[.]tsv$|^de_proteins.*[.]tsv$", basename(everything))]
  probeSay("DA result files:", paste(head(basename(results), 8L), collapse = " "))
  for (path in head(results[grepl("[.]tsv$", results)], 4L)) {
    table <- utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
    if (!"logFC" %in% names(table)) next
    comparisons <- if ("comparison" %in% names(table)) unique(table$comparison) else NA
    probeSay(basename(path), "rows", nrow(table), "comparisons", paste(comparisons, collapse = " ; "))
    probeSay(basename(path), "columns", paste(head(names(table), 40L), collapse = " "))
    for (design_name in c("a", "b")) {
      design <- info[[design_name]]
      for (sample in design[[1L]]) names(table)[startsWith(names(table), paste0("intensity.", sample, "."))] <- sample
      samples <- intersect(design[[1L]], names(table))
      if (length(samples) < nrow(design)) next
      for (comparison in comparisons) {
        sides <- sub("^group", "", strsplit(sub("^.*=", "", comparison), "-", fixed = TRUE)[[1L]])
        if (identical(design_name, "a")) sides[sides == "Zed"] <- info$from
        columns <- lapply(sides, function(side) design[[1L]][design$group == side])
        if (length(columns) != 2L || !all(lengths(columns))) next
        rows <- table$comparison == comparison
        mean_of <- function(x) rowMeans(data.matrix(table[rows, x, drop = FALSE]), na.rm = TRUE)
        gap <- abs(table$logFC[rows] - (mean_of(columns[[1L]]) - mean_of(columns[[2L]])))
        probeSay("STATS", comparison, "logFC against group means under design", toupper(design_name), ": median gap",
          signif(stats::median(gap, na.rm = TRUE), 3), "max gap", signif(max(gap, na.rm = TRUE), 3), "rows", sum(rows))
      }
    }
  }
}

probeSummary <- function(driver, omic, info, case_id) {
  prefix <- switch(omic, proteomics = "prot", lipidomics = "lipid")
  tab <- if (identical(omic, "proteomics")) "session_summary" else "summary"
  e2e_switch_workflow_tab(driver, omic, tab, timeout = 180000L)
  e2e_set_input_and_idle(driver, e2e_input_id(omic, "summary", "experiment_label"), case_id, timeout = 180000L)
  e2e_set_input_and_idle(driver, e2e_input_id(omic, "summary", "description"), "probe", timeout = 180000L)
  # no stub is seeded: the package's own report template is rendered
  for (action in c("save_workflow_args", "copy_publication", "generate_report")) {
    e2e_click_summary_action(driver, omic, action)
    e2e_wait_for_idle(driver, timeout = 600000L)
  }
  e2e_wait_for_selector(driver, paste0(prefix, "-summary-download-report"), timeout = 600000L)
  e2e_get_download(driver, e2e_input_id(omic, "summary", "download_report"), artifact_dir = e2e_case_artifact_dir(case_id),
    filename = if (identical(omic, "lipidomics")) "report.docx" else "report.docx")
}
