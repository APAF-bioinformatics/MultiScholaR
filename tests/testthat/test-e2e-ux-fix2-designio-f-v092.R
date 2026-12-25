library(testthat)

# Sessions saved by v0.9.2 itself, opened by this version (N4): ordinary sample names, names 01, 02, ..., names with
# letters outside ASCII, a design folder imported over a saved design (v0.9.2 leaves the older one in the folder), and
# the design changed on v0.9.2's own Design page after the session (groups exchanged; two samples renamed).
source(testthat::test_path("uxb1-lanes.R"), local = TRUE)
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
  if (case == "imported") {
    folder <- file.path(project$root, "uxf-import")
    .uxd_copy(app, folder)
    design <- utils::read.delim(file.path(folder, "design_matrix.tab"), colClasses = "character", check.names = FALSE)
    a <- which(design$group == unique(design$group)[1L])[1L]
    b <- which(design$group == unique(design$group)[2L])[1L]
    rest <- setdiff(names(design), "Run")
    design[c(a, b), rest] <- design[c(b, a), rest]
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

for (lane_id in strsplit(Sys.getenv("UXB1_LANES"), ",", fixed = TRUE)[[1L]]) for (case in c("plain", "numbers",
    "letters", "imported",
    "swapped", "renamed")) local({
  lane_id <- lane_id
  case <- case
  test_that(sprintf("UXB1 %s %s: a v0.9.2 session opens with its own design", lane_id, case), {
    skip_if(!nzchar(Sys.getenv("UXB1_OLD_LIB")), "no earlier version installed")
    project <- .uxb_project(lane_id, paste0("f-", case), old = Sys.getenv("UXB1_OLD_LIB"))
    project$design_step <- .uxf_step(project, case)
    file.create(Sys.getenv("UXB1_VERSION"))
    .uxb_session(project, function(app) {
      .uxb_prepare(project, app)
      .uxb_run(project, app, .uxb_last)
      # what v0.9.2 itself gave for the two formulas
      cat("UXB1", app$label, "old app's values of the two formulas equal:",
        isTRUE(all.equal(project$results[[.uxb_first]], project$results[[.uxb_last]], check.attributes = FALSE)), "\n")
      .uxb_summary(project, app)
      if (case %in% c("swapped", "renamed")) {
        runs <- names(project$fitted)
        first <- runs[project$fitted == unique(project$fitted)[1L]][1L]
        second <- runs[project$fitted == unique(project$fitted)[2L]][1L]
        .uxd_tab(app)
        if (case == "swapped") {
          .uxd_rename(app, first, "uxf_hold")
          .uxd_rename(app, second, first)
          .uxd_rename(app, "uxf_hold", second)
        } else {
          .uxd_rename(app, first, paste0(first, "_new"))
          .uxd_rename(app, second, paste0(second, "_new"))
        }
        .uxf_save_design(app)
        now <- .uxf_groups(file.path(app$source_dir, "design_matrix.tab"))
        cat("UXB1", app$label, "old app's design after its save:", paste(names(now), now, sep = "=", collapse = " "), "\n")
        expect_false(identical(now, project$fitted))
      }
    }, old = TRUE)
    version <- readLines(Sys.getenv("UXB1_VERSION"))
    cat("UXB1", lane_id, case, "old app was", version, "\n")
    expect_true(any(grepl("^0[.]9[.]2.*has this change: FALSE", version)))
    .uxb_session(project, function(app) {
      said <- .uxb_load(app)
      expect_match(said, "Session loaded successfully", fixed = TRUE)
      expect_match(said, "saved by an earlier version", fixed = TRUE)
      expect_identical(grepl("differs from the session's design in its groups", said, fixed = TRUE),
        case %in% c("imported", "swapped"))
      expect_identical(grepl("still holds the newer sample names", said, fixed = TRUE), case == "renamed")
      published <- .uxf_groups(.uxb_copy(project, app))
      cat("UXB1", app$label, "published design equals fitted:", identical(published, project$fitted), "|",
        paste(names(published), published, sep = "=", collapse = " "), "\n")
      expect_identical(published, project$fitted)
      .uxb_check(project, app, .uxb_last)
      if (case == "plain") {
        # after a run here the old results are not shown, and the message says how that ends: follow it
        said <- .uxb_load(app)
        expect_match(said, "To end this", fixed = TRUE)
        .uxr_qc_norm(app, project$lane_id)
        .uxr_go_da(app)
        .uxb_run(project, app, .uxb_last)
        .uxb_summary(project, app)
      }
    })
    if (case == "plain") .uxb_session(project, function(app) {
      said <- .uxb_load(app)
      expect_match(said, "Session loaded successfully", fixed = TRUE)
      expect_false(grepl("opened without differential analysis results", said, fixed = TRUE))
    })
  })
})
