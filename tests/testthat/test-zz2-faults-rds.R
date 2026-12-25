library(testthat)
# Audit probe (not for merge): a load that fails halfway, at each point, by each route.
for (e in parse(testthat::test_path("test-ux-fix2-session-h2.R"))) if (is.call(e) && (identical(e[[1L]], as.name("<-")) || identical(e[[1L]], as.name("local")))) eval(e, environment())
zzRoot <- identical(as.integer(system2("id", "-u", stdout = TRUE)), 0L); cat("root user:", zzRoot, "\n")
zzTree <- function(root) { f <- list.files(root, recursive = TRUE, all.files = TRUE, full.names = TRUE); f <- f[!grepl("[.]log$|/[.]dia|duckdb|workflow-entities", f)]; stats::setNames(unname(tools::md5sum(f)), sub(paste0(root, "/"), "", f, fixed = TRUE)) }
zzFault <- function(case, route, name, before = function(paths, file) file, after = function(paths) NULL, mocks = NULL, replace = TRUE) {
  root <- normalizePath(withr::local_tempdir(tmpdir = getOption("zz.base", tempdir()))); paths <- h2Project(case, root); session <- omicsOwnerSession(); workflow <- omicsSessionWorkflow(case, paths$source_dir, session); omicsSessionExport(case, workflow, paths$source_dir)
  latest <- file.path(paths$source_dir, paste0(case$prefix, "_filtered_session_data_latest.rds")); file <- if (route == "rds") latest
  extra <- h2Figures(paths); dir.create(file.path(paths$integration_dir, case$omic), showWarnings = FALSE); own <- c(file.path(paths$integration_dir, case$omic, "input.tsv"), file.path(paths$integration_dir, paste0(case$omic, "_x.tsv"))); for (f in own) { writeLines("later", f); Sys.setFileTime(f, Sys.time() + 3600) }
  file <- before(paths, file); wf <- workflow; if (is.function(getOption("zz.wf"))) getOption("zz.wf")(wf); wf$ruv_control_list <- "mine"; wf$contrasts_tbl$friendly_names <- "MINE"; owner <- wf$state_manager; t0 <- zzTree(root); fields <- ls(wf); b0 <- lapply(stats::setNames(fields, fields), function(f) tryCatch(digest::digest(wf[[f]]), error = function(e) "?"))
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
same <- edit(function(s) s)
for (omic in c("lipidomics", "metabolomics")) test_that(paste("faults of an .rds read from disk", omic), {
  skip_if_not(workflowOwnerCapable()); case <- omicsSessionCase(omic); qc <- if (omic == "lipidomics") "lipid_qc_dir" else "metabolite_qc_dir"
  zzFault(case, "rds", "no fault", same); zzFault(case, "rds", "no fault, question only", same, replace = FALSE)
  for (w in c("integration_dir", "results_summary_dir", qc, "da_output_dir", "publication_graphs_dir")) { k <- ro(w); zzFault(case, "rds", paste("read-only", w), function(paths, file) { f <- same(paths, file); k$b(paths, f) }, k$a) }
  zzFault(case, "rds", "read-only source folder", function(paths, file) { f <- same(paths, file); Sys.chmod(paths$source_dir, "0555"); f }, function(paths) Sys.chmod(paths$source_dir, "0755"))
  zzFault(case, "rds", "read-only integration input folder", function(paths, file) { f <- same(paths, file); Sys.chmod(file.path(paths$integration_dir, omic), "0555"); f }, function(paths) Sys.chmod(file.path(paths$integration_dir, omic), "0755"))
  zzFault(case, "rds", "step bar fails", same, mocks = list(tickOmicsSessionSteps = stopping("tick"))); zzFault(case, "rds", "attach fails", same, mocks = list(attachDIAStateSession = stopping("attach")))
  # Same window: exported, then worked on, then the own files loaded.
  more <- function(state) function(wf) { o <- case$object; x <- methods::slot(o, case$slot); x[[1]][, 3:4] <- lapply(x[[1]][, 3:4], function(v) if (is.numeric(v)) v + 1 else v); methods::slot(o, case$slot) <- x; wf$state_manager$saveState(state, o, wf$config_list, "more work") }
  for (route in c("archive", "rds")) for (replace in c(FALSE, TRUE)) for (state in case$data_states[1:2]) withr::with_options(list(zz.wf = more(state)), zzFault(case, route, paste("same window, more work after the export as", state, "replace", replace), replace = replace))
  expect_true(TRUE)
})
# A full disk in the project itself: the files set aside stay on the same disk, the new ones do not fit.
test_that("full disk in the own project", { skip_if_not(workflowOwnerCapable()); mnt <- file.path("/tmp", paste0("zzown-", Sys.getpid())); dir.create(mnt); ok <- system2(if (zzRoot) "mount" else "sudo", c(if (!zzRoot) "mount", "-t", "tmpfs", "-o", "size=120m,mode=1777", "tmpfs", mnt)); if (ok != 0) skip("no tmpfs"); withr::defer(system2(if (zzRoot) "umount" else "sudo", c(if (!zzRoot) "umount", "-l", mnt)))
  for (omic in c("lipidomics", "metabolomics")) for (route in "rds") for (left in c(0, 40, 100, 300, 600, 1000, 1500, 3000)) { withr::local_options(zz.base = mnt); case <- omicsSessionCase(omic); { zzFault(case, route, paste("free kB", left), function(paths, file) { file <- same(paths, file); free <- as.numeric(trimws(system2("df", c("-k", "--output=avail", mnt), stdout = TRUE)[2])); if (free > left) system2("dd", c("if=/dev/zero", paste0("of=", file.path(mnt, "fill")), "bs=1024", paste0("count=", free - left)), stdout = FALSE, stderr = FALSE); file }, function(paths) unlink(file.path(mnt, "fill"))) } }
  expect_true(TRUE) })
