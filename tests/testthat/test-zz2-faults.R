library(testthat)
# Audit probe (not for merge): a load that fails halfway, at each point, by each route.
for (e in parse(testthat::test_path("test-ux-fix2-session-h2.R"))) if (is.call(e) && (identical(e[[1L]], as.name("<-")) || identical(e[[1L]], as.name("local")))) eval(e, environment())
zzRoot <- identical(as.integer(system2("id", "-u", stdout = TRUE)), 0L); cat("root user:", zzRoot, "\n")
zzTree <- function(root) { f <- list.files(root, recursive = TRUE, all.files = TRUE, full.names = TRUE); f <- f[!grepl("[.]log$|/[.]dia|duckdb|workflow-entities", f)]; stats::setNames(unname(tools::md5sum(f)), sub(paste0(root, "/"), "", f, fixed = TRUE)) }
zzFault <- function(case, route, name, before = function(paths, file) file, after = function(paths) NULL, mocks = NULL, replace = TRUE) {
  root <- normalizePath(withr::local_tempdir(tmpdir = getOption("zz.base", tempdir()))); paths <- h2Project(case, root); session <- omicsOwnerSession(); workflow <- omicsSessionWorkflow(case, paths$source_dir, session); omicsSessionExport(case, workflow, paths$source_dir)
  latest <- file.path(paths$source_dir, paste0(case$prefix, "_filtered_session_data_latest.rds")); file <- if (route == "rds") latest
  extra <- h2Figures(paths); dir.create(file.path(paths$integration_dir, case$omic), showWarnings = FALSE); own <- c(file.path(paths$integration_dir, case$omic, "input.tsv"), file.path(paths$integration_dir, paste0(case$omic, "_x.tsv"))); for (f in own) { writeLines("later", f); Sys.setFileTime(f, Sys.time() + 3600) }
  file <- before(paths, file); wf <- workflow; wf$ruv_control_list <- "mine"; wf$contrasts_tbl$friendly_names <- "MINE"; owner <- wf$state_manager; t0 <- zzTree(root); fields <- ls(wf); b0 <- lapply(stats::setNames(fields, fields), function(f) tryCatch(digest::digest(wf[[f]]), error = function(e) "?"))
  if (!is.null(mocks)) do.call(testthat::local_mocked_bindings, c(mocks, list(.package = "MultiScholaR")))
  r <- tryCatch(h2Load(case, paths, file, replace = replace, workflow = wf), error = function(e) list(result = list(status = paste("THROWN", conditionMessage(e))), notes = "")); after(paths)
  t1 <- zzTree(root); b1 <- lapply(stats::setNames(fields, fields), function(f) tryCatch(digest::digest(wf[[f]]), error = function(e) "?")); ch <- setdiff(fields[unlist(b0) != unlist(b1)], c("tab_status", "state_manager"))
  both <- intersect(names(t0), names(t1)); usable <- tryCatch({ s <- wf$state_manager$getState(); !is.null(s) }, error = function(e) conditionMessage(e))
  cat(sprintf("\n[%s %s] %s\n   status %s; said: %s\n   files gone [%s] new [%s] changed [%s]\n   state manager the same %s; usable %s; fields changed [%s]\n", case$omic, route, name, r$result$status, gsub("\n", " ", r$notes), paste(utils::head(setdiff(names(t0), names(t1)), 12), collapse = " "), paste(utils::head(setdiff(names(t1), names(t0)), 12), collapse = " "), paste(both[t0[both] != t1[both]], collapse = " "),
    identical(owner, wf$state_manager), usable, paste(ch, collapse = " ")))
}
ro <- function(what) list(b = function(paths, file) { Sys.chmod(paths[[what]], "0555"); file }, a = function(paths) Sys.chmod(paths[[what]], "0755"))
edit <- function(how) function(paths, file) { s <- readRDS(file); s <- how(s); out <- file.path(paths$source_dir, "edited.rds"); saveRDS(s, out); out }
stopping <- function(text) function(...) stop(text, call. = FALSE)
for (omic in c("lipidomics", "metabolomics")) test_that(paste("faults", omic), {
  skip_if_not(workflowOwnerCapable()); case <- omicsSessionCase(omic); qc <- if (omic == "lipidomics") "lipid_qc_dir" else "metabolite_qc_dir"
  for (route in c("archive", "rds")) { zzFault(case, route, "no fault"); zzFault(case, route, "no fault, question only", replace = FALSE)
    for (w in c("integration_dir", "results_summary_dir", qc, "da_output_dir", "publication_graphs_dir", "source_dir")) { k <- ro(w); zzFault(case, route, paste("read-only", w), k$b, k$a) }
    zzFault(case, route, "read-only integration input folder", function(paths, file) { Sys.chmod(file.path(paths$integration_dir, omic), "0555"); file }, function(paths) Sys.chmod(file.path(paths$integration_dir, omic), "0755"))
    zzFault(case, route, "step bar fails", mocks = list(tickOmicsSessionSteps = stopping("tick")))
    zzFault(case, route, "attach fails", mocks = list(attachDIAStateSession = stopping("attach")))
    zzFault(case, route, "project line cannot be written", mocks = list(recordOmicsSessionLoaded = stopping("no space left")))
  }
  bad <- list(wrong_class = function(s) { s$current_s4_object <- mtcars; s }, other_class = function(s) { s$current_s4_object <- case$other; s }, invalid_object = function(s) { attr(s$current_s4_object, case$slot) <- list(1); s }, no_state_name = function(s) { s$r6_current_state_name <- NULL; s }, contrasts_text = function(s) { s$contrasts_tbl <- "KO-WT"; s }, contrasts_list = function(s) { s$contrasts_tbl <- list(a = 1); s },
    contrasts_na = function(s) { s$contrasts_tbl <- 7; s }, no_design = function(s) { s$design_matrix <- NULL; s }, wrong_design = function(s) { s$design_matrix <- mtcars; s }, no_assays = function(s) { s$assay_names <- NULL; s }, no_stamp = function(s) { s$export_timestamp <- NULL; s }, no_omic = function(s) { s$omic_type <- NULL; s }, no_label = function(s) { s$experiment_label <- NULL; s }, bad_ruv = function(s) { s$ruv_optimization_results <- "x"; s }, settings_gone = function(s) { s[c("normalization_method", "correlation_threshold", "ruv_mode", "itsd_applied", "itsd_selections")] <- NULL; s })
  for (b in names(bad)) zzFault(case, "rds", paste("file with", b), edit(bad[[b]]))
  expect_true(TRUE)
})
# A full disk in the project itself: the files set aside stay on the same disk, the new ones do not fit.
test_that("full disk in the own project", { skip_if_not(workflowOwnerCapable()); mnt <- file.path("/tmp", paste0("zzown-", Sys.getpid())); dir.create(mnt); ok <- system2(if (zzRoot) "mount" else "sudo", c(if (!zzRoot) "mount", "-t", "tmpfs", "-o", "size=120m,mode=1777", "tmpfs", mnt)); if (ok != 0) skip("no tmpfs"); withr::defer(system2(if (zzRoot) "umount" else "sudo", c(if (!zzRoot) "umount", "-l", mnt)))
  for (omic in c("lipidomics", "metabolomics")) for (route in c("archive", "rds")) for (left in c(0, 100, 1500, 4000, 9000)) { withr::local_options(zz.base = mnt); case <- omicsSessionCase(omic); { zzFault(case, route, paste("free kB", left), function(paths, file) { free <- as.numeric(trimws(system2("df", c("-k", "--output=avail", mnt), stdout = TRUE)[2])); if (free > left) system2("dd", c("if=/dev/zero", paste0("of=", file.path(mnt, "fill")), "bs=1024", paste0("count=", free - left)), stdout = FALSE, stderr = FALSE); file }, function(paths) unlink(file.path(mnt, "fill"))) } }
  expect_true(TRUE) })
