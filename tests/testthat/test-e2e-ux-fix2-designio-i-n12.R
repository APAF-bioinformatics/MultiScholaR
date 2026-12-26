library(testthat)

# Sessions saved by v0.9.2 itself, opened by this version (N4, N12). Beside a project that holds the session's design
# they open: ordinary sample names, names 01, 02, ..., letters outside ASCII, an unchanged design folder imported over
# the saved one. Beside another design they are refused with nothing written, and open in a new, empty project with the
# old values and a report: another design folder imported (v0.9.2 leaves the older file), names exchanged, renamed or
# removed on v0.9.2's Design page after the session, a changed batch column.
source(testthat::test_path("uxb1-lanes.R"), local = TRUE)
# the helpers' formula reader, which this build does not have
if (!exists("readOmicsDesignFolderFormula")) assign("readOmicsDesignFolderFormula", function(folder) {
  path <- file.path(folder, "config.ini")
  if (file.exists(path)) trimws(ini::read.ini(path)$deAnalysisParameters$formula_string)
}, globalenv())
Sys.setenv(UXB1_VERSION = tempfile("uxb1-version"))

.uxf_groups <- function(file) {
  table <- utils::read.delim(file, colClasses = "character", check.names = FALSE, encoding = "UTF-8")
  value <- stats::setNames(enc2utf8(table$group), enc2utf8(table$Run))
  value[order(names(value), method = "radix")]
}

.uxf_save_design <- function(app) {
  .uxd_click(app, "save_results")
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  e2e_click_optional_input_id(app$driver, e2e_input_id("proteomics", "design", "confirm_design_resave"), timeout = 20000L)
  e2e_wait_for_idle(app$driver, timeout = 240000L)
  Sys.sleep(5)
  e2e_wait_for_idle(app$driver, timeout = 240000L)
}

.uxf_step <- function(project, case) function(app) {
  file <- file.path(app$source_dir, "design_matrix.tab")
  if (case %in% c("numbers", "letters")) {
    runs <- utils::read.delim(file, colClasses = "character")$Run
    .uxd_tab(app)
    for (i in seq_along(runs)) .uxd_rename(app, runs[[i]],
      if (case == "numbers") sprintf("%02d", i) else paste0("Pr\u00e9_\u00b5", i))
    .uxf_save_design(app)
  }
  if (case %in% c("imported", "reimported")) {
    folder <- file.path(project$root, "uxf-import")
    .uxd_copy(app, folder)
    design <- utils::read.delim(file.path(folder, "design_matrix.tab"), colClasses = "character", check.names = FALSE)
    if (case == "imported") {
      a <- which(design$group == unique(design$group)[1L])[1L]
      b <- which(design$group == unique(design$group)[2L])[1L]
      rest <- setdiff(names(design), "Run")
      design[c(a, b), rest] <- design[c(b, a), rest]
    }
    utils::write.table(design, file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
    .uxd_import(app, folder)
    project$fitted <- .uxf_groups(file.path(folder, "design_matrix.tab"))
    cat("UXB1", app$label, "folder holds the imported design after import:",
      identical(.uxf_groups(file), project$fitted), "\n")
  } else {
    project$fitted <- .uxf_groups(file)
  }
  cat("UXB1", app$label, "fitted design:", paste(names(project$fitted), project$fitted, sep = "=", collapse = " "), "\n")
}

.uxf_cases <- c(control = "none", plain = "", numbers = "", letters = "", reimported = "", imported = "groups", swapped = "groups",
  renamed = "sample names", removed = "sample names", batch = "column 'batch'")
.uxf_wanted <- Sys.getenv("UXB1_CASES", paste(names(.uxf_cases), collapse = ","))

# Every file of the project's scripts folder with its digest.
.uxf_folder <- function(app) {
  files <- list.files(app$source_dir, recursive = TRUE)
  stats::setNames(unname(tools::md5sum(file.path(app$source_dir, files))), files)
}

# The design changed in the old app, after its session.
.uxf_change <- function(project, app, case) {
  runs <- names(project$fitted)
  first <- runs[project$fitted == unique(project$fitted)[1L]][1L]
  second <- runs[project$fitted == unique(project$fitted)[2L]][1L]
  if (case == "batch") {
    file <- file.path(app$source_dir, "design_matrix.tab")
    design <- utils::read.delim(file, colClasses = "character", check.names = FALSE, encoding = "UTF-8")
    design$batch <- rep_len(c("b1", "b2"), nrow(design))
    utils::write.table(design, file, sep = "\t", row.names = FALSE, quote = FALSE, fileEncoding = "UTF-8")
    return(invisible(NULL))
  }
  .uxd_tab(app)
  if (case == "swapped") {
    .uxd_rename(app, first, "uxf_hold")
    .uxd_rename(app, second, first)
    .uxd_rename(app, "uxf_hold", second)
  } else if (case == "renamed") {
    .uxd_rename(app, first, paste0(first, "_new"))
    .uxd_rename(app, second, paste0(second, "_new"))
  } else {
    .uxd_set(app, "main_tabs", "Remove Samples")
    e2e_set_selectize_values(app$driver, .uxd_builder(app, "samples_to_remove"), first, timeout = 60000L)
    .uxd_click(app, "remove_samples")
    e2e_wait_for_idle(app$driver, timeout = 120000L)
  }
  .uxf_save_design(app)
}

# A new, empty project takes the session file: the old values again, and a report.
.uxf_new_project <- function(project, files) {
  other <- .uxb_project(project$lane_id, paste0(project$name, "-new"))
  other$results <- project$results
  .uxb_session(other, function(app) {
    dir.create(app$source_dir, recursive = TRUE, showWarnings = FALSE)
    stopifnot(length(files) > 0L, all(file.copy(files, app$source_dir, copy.date = TRUE)))
    .uxb_check(other, app, .uxb_last)
    report <- e2e_run_prot_summary_report
    environment(report) <- list2env(list(e2e_seed_report_template = function(...) invisible(NULL)),
      parent = environment(report))
    .uxb_summary(other, app)
    report(app$driver, lane = read_e2e_manifest()[[other$lane_id]],
      project_base_dir = e2e_project_base_dir(other$root, "uxb"), experiment_label = "uxb",
      case_id = paste0(other$name, "-report"), description = "new project", timeout = 600000L)
    found <- list.files(file.path(e2e_project_base_dir(other$root, "uxb"), "results_summary"), "[.]docx$",
      recursive = TRUE)
    cat("UXB1", app$label, "report files:", paste(basename(found), collapse = " "), "\n")
    expect_gte(length(found), 1L)
  })
}

# The project's own folder imported in a new window: the analysis runs. The `control` case does this without ever
# loading the session; where the folder holds the same samples under other names, the statistics are the control's.
.uxf_control <- new.env(parent = emptyenv())
# Probe only: every table the two builds wrote, compared value by value, in the order the new build wrote them.
.uxf_tables <- function(root) list.files(root, "[.](tsv|tab|csv|parquet|RDS|rds|ini|txt|json)$", recursive = TRUE)
.uxf_read <- function(file) {
  ext <- tolower(tools::file_ext(file))
  x <- tryCatch(switch(ext, parquet = as.data.frame(arrow::read_parquet(file)), rds = readRDS(file),
    csv = utils::read.csv(file, check.names = FALSE), ini = , txt = , json = data.frame(line = readLines(file, warn = FALSE)),
    utils::read.delim(file, check.names = FALSE)), error = function(e) NULL)
  if (isS4(x)) {
    slots <- methods::slotNames(x)
    tables <- Filter(function(n) is.data.frame(methods::slot(x, n)) || is.matrix(methods::slot(x, n)), slots)
    return(stats::setNames(lapply(tables, function(n) as.data.frame(methods::slot(x, n))), paste0("@", tables)))
  }
  if (is.matrix(x)) x <- data.frame(row = rownames(x), x, check.names = FALSE)
  if (is.data.frame(x)) list(" " = as.data.frame(x))
}
.uxf_compare <- function(label, before, root) {
  now <- .uxf_tables(root)
  then <- .uxf_tables(before)
  now <- now[order(file.mtime(file.path(root, now)))]
  cat("TRACE", label, "only v0.9.2 wrote:", paste(setdiff(then, now), collapse = " "), "\n")
  cat("TRACE", label, "only this build wrote:", paste(setdiff(now, then), collapse = " "), "\n")
  for (file in intersect(now, then)) {
    if (identical(unname(tools::md5sum(file.path(before, file))), unname(tools::md5sum(file.path(root, file))))) next
    a <- .uxf_read(file.path(before, file))
    b <- .uxf_read(file.path(root, file))
    if (is.null(a) || is.null(b)) {
      cat("TRACE", label, file, "| differs, not a table\n")
      next
    }
    for (part in intersect(names(a), names(b))) {
      x <- a[[part]]
      y <- b[[part]]
      if (identical(x, y)) next
      key <- names(x)[!vapply(x, is.double, logical(1))]
      key <- intersect(key, names(y))
      if (length(key) && nrow(x) && nrow(y)) {
        x <- x[do.call(order, unname(lapply(x[key], as.character))), , drop = FALSE]
        y <- y[do.call(order, unname(lapply(y[key], as.character))), , drop = FALSE]
      }
      columns <- intersect(names(x), names(y))
      gaps <- character()
      if (nrow(x) == nrow(y)) for (column in columns) {
        u <- x[[column]]
        v <- y[[column]]
        if (is.numeric(u) && is.numeric(v)) {
          gap <- suppressWarnings(max(abs(u - v), na.rm = TRUE))
          if (is.finite(gap) && gap > 1e-8 || !identical(is.na(u), is.na(v))) gaps <- c(gaps, paste0(column, "=", signif(gap, 3)))
        } else if (!identical(as.character(u), as.character(v))) gaps <- c(gaps, paste0(column, "(text)"))
      }
      if (nrow(x) == nrow(y) && !length(gaps) && setequal(names(x), names(y))) next
      cat("TRACE", label, file, part, "| rows", nrow(x), "->", nrow(y), "| columns", ncol(x), "->", ncol(y),
        "| only old:", paste(utils::head(setdiff(names(x), names(y)), 6), collapse = ","),
        "| only new:", paste(utils::head(setdiff(names(y), names(x)), 6), collapse = ","),
        "| differing:", length(gaps), paste(utils::head(gaps, 6), collapse = " "), "\n")
    }
  }
}
.uxf_import_own <- function(project, app, case) {
  before <- tempfile("v092-tables-")
  for (file in .uxf_tables(project$root)) {
    dir.create(dirname(file.path(before, file)), recursive = TRUE, showWarnings = FALSE)
    file.copy(file.path(project$root, file), file.path(before, file), copy.date = TRUE)
  }
  on.exit(.uxf_compare(app$label, before, project$root))
  .uxd_import(app, app$source_dir)
  .uxr_qc_norm(app, project$lane_id)
  .uxr_go_da(app)
  cat("UXB1", app$label, "own folder: the formula box holds", .uxr_box(app), "| config.ini holds", .uxr_recorded(app), "\n")
  e2e_set_input_and_idle(app$driver, e2e_input_id("proteomics", "da", "formula_string"), .uxb_last, timeout = 60000L)
  withCallingHandlers(.uxr_run(app, .uxb_last),
    error = function(e) {
      js <- function(code) tryCatch(paste(unlist(app$driver$get_js(code)), collapse = " | "), error = conditionMessage)
      say <- function(what, value) cat("UXB1", app$label, "at time-out,", what, ":", substr(gsub("[[:space:]]+", " ", value), 1L, 1200L), "\n")
      say("page says", .uxr_said(app))
      say("open dialog", js("Array.from(document.querySelectorAll('.modal, .shiny-modal, .sweet-alert.visible, .swal2-container')).filter(function(e){return e.offsetParent!==null || getComputedStyle(e).display!=='none';}).map(function(e){return e.innerText;})"))
      say("run button", js("Array.from(document.querySelectorAll('button')).filter(function(b){return /run|analys/i.test(b.id) && b.offsetParent!==null;}).map(function(b){return b.id+' disabled='+b.disabled+' text='+b.innerText;})"))
      say("shiny busy", js("String(document.documentElement.classList.contains('shiny-busy'))"))
      say("notifications", js("Array.from(document.querySelectorAll('.shiny-notification, .toast')).map(function(e){return e.innerText;})"))
      say("visible text of the page", js("(document.querySelector('.tab-pane.active .tab-pane.active')||document.querySelector('.tab-pane.active')||document.body).innerText"))
      logs <- tryCatch(app$driver$get_logs(), error = function(e) NULL)
      lines <- if (!is.null(logs)) grep("(?i)error|warn|differential|listening|design|not |fail", logs$message, value = TRUE, perl = TRUE)
      cat(paste("UXB1 LOG", utils::tail(substr(lines, 1L, 300L), 40L)), sep = "\n")
    })
  cat("UXB1", app$label, "own folder: ran with", .uxr_box(app), "\n")
  now <- .uxm_results(app, paste0("own", project$sessions))
  .uxb_summary(project, app)
  old <- project$results[[.uxb_last]]
  seen <- if (case == "control") old else .uxf_control[[project$lane_id]]
  numbers <- c("log2FC", "raw_pvalue", "fdr_qvalue")
  key <- intersect(c("comparison", "Protein.Ids", "uniprot_acc"), names(now))
  sorted <- function(x) if (length(key)) x[do.call(order, x[key]), , drop = FALSE] else x
  gap <- function(a, b) vapply(numbers, function(column)
    max(abs(sorted(a)[[column]] - sorted(b)[[column]]), na.rm = TRUE), numeric(1))
  say <- function(what, value) cat("UXB1", app$label, "own folder:", what, paste(names(value), signif(value, 3),
    sep = "=", collapse = " "), "\n")
  cat("UXB1", app$label, "own folder imported: rows", nrow(now), "; v0.9.2 gave", nrow(old), "\n")
  if (nrow(now) == nrow(old)) say("largest differences from v0.9.2's results:", gap(now, old))
  if (case == "control") .uxf_control[[project$lane_id]] <- now
  if (case %in% c("control", "removed")) return(nrow(now) > 0L)
  if (is.null(seen) || nrow(now) != nrow(seen)) return(FALSE)
  say("largest differences from the control:", gap(now, seen))
  all(gap(now, seen) < 1e-6)
}

for (lane_id in strsplit(Sys.getenv("UXB1_LANES"), ",", fixed = TRUE)[[1L]]) {
  for (case in strsplit(.uxf_wanted, ",", fixed = TRUE)[[1L]]) local({
    lane_id <- lane_id
    case <- case
    differs <- .uxf_cases[[case]]
    test_that(sprintf("UXB1 %s %s: a v0.9.2 session beside this project's design", lane_id, case), {
      skip_if(!nzchar(Sys.getenv("UXB1_OLD_LIB")), "no earlier version installed")
      project <- .uxb_project(lane_id, paste0("f-", case), old = Sys.getenv("UXB1_OLD_LIB"))
      project$design_step <- .uxf_step(project, case)
      file.create(Sys.getenv("UXB1_VERSION"))
      stash <- withr::local_tempdir()
      files <- character()
      .uxb_session(project, function(app) {
        .uxb_prepare(project, app)
        .uxb_run(project, app, .uxb_last)
        .uxb_summary(project, app)
        if (case %in% c("swapped", "renamed", "removed", "batch")) .uxf_change(project, app, case)
        # the session files as the old app left them, before anything later is exported beside them
        kept <- list.files(app$source_dir, "^(filtered_session|native_export).*([.]msdia[.]tar|[.]json)$",
          full.names = TRUE)
        stopifnot(all(file.copy(kept, stash, copy.date = TRUE)))
        files <<- file.path(stash, basename(kept))
      }, old = TRUE)
      version <- readLines(Sys.getenv("UXB1_VERSION"))
      cat("UXB1", lane_id, case, "old app was", version, "\n")
      expect_true(any(grepl("^0[.]9[.]2.*has this change: FALSE", version)))
      if (case == "control") {
        return(.uxb_session(project, function(app) {
          expect_true(.uxf_import_own(project, app, case))
        }, old = nzchar(Sys.getenv("UXB1_OWN_OLD"))))
      }
      seen <- new.env(parent = emptyenv())
      .uxb_session(project, function(app) {
        before <- .uxf_folder(app)
        said <- .uxb_load(app)
        if (!nzchar(differs)) {
          # the lasting notice comes only with a load that succeeded; the success message goes away by itself
          expect_false(grepl("Error loading session", said, fixed = TRUE))
          expect_match(said, "saved by an earlier version", fixed = TRUE)
          published <- .uxf_groups(.uxb_copy(project, app))
          cat("UXB1", app$label, "published design equals fitted:", identical(published, project$fitted), "\n")
          expect_identical(published, project$fitted)
          .uxb_check(project, app, .uxb_last)
          return(invisible(NULL))
        }
        seen$said <- said
        seen$unchanged <- identical(before, .uxf_folder(app))
        cat("UXB1", app$label, "refused, project files unchanged:", seen$unchanged, "| files:", length(before), "\n")
      })
      if (!nzchar(differs)) return(invisible(NULL))
      # everything is looked at before anything fails, so that a build without the refusal is measured by value too
      own <- TRUE
      if (case %in% c("swapped", "renamed", "removed")) .uxb_session(project, function(app) {
        own <<- .uxf_import_own(project, app, case)
      })
      expect_match(seen$said, "Error loading session", fixed = TRUE)
      expect_match(seen$said, paste0("differs from the session's design in its ", differs), fixed = TRUE)
      expect_match(seen$said, "new, empty project", fixed = TRUE)
      expect_true(seen$unchanged)
      expect_true(own)
      if (nzchar(differs)) .uxf_new_project(project, files)
    })
  })
}
