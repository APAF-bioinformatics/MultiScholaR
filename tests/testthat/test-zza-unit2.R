library(testthat)
# Audit probe (not for merge): the move helper and the dialog, with the builder's fixtures.
for (e in as.list(parse(testthat::test_path("test-kit212-da-current.R")))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e)
for (e in as.list(parse(testthat::test_path("test-ux-fix2-push-kept.R")))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e)
zuFile <- tempfile("zu"); zuSay <- function(...) cat(..., "\n", sep = "", file = zuFile, append = TRUE); zuShow <- function() { cat(readLines(zuFile), sep = "\n"); unlink(zuFile) }
zuNotes <- function(seen) { zuSay("   said: ", paste(substr(seen$notes, 1, 900), collapse = "\n         ")); seen$notes <- character() }
zuDialog <- function(seen) { x <- if (length(seen$modals)) gsub("\\s+", " ", gsub("<[^>]*>", " ", utils::tail(seen$modals, 1))) else "none"; zuSay("   dialogs ", length(seen$modals), "; last: ", substr(x, 1, 900)) }
zuTree <- function(left) { f <- uxAsideFolders(left$source_dir); zuSay("   folders set aside ", length(f), if (length(f)) paste0(" {", paste(unlist(lapply(f, function(x) file.path(basename(x), list.files(x, recursive = TRUE, all.files = TRUE)))), collapse = " | "), "}")) }
zuCase <- function(tag, omic, press) test_that(tag, { skip_if_not(workflowOwnerCapable()); root <- withr::local_tempdir(); zuSay("\nZR ", tag); tryCatch(uxAsideTab(omic, root, press), error = function(e) zuSay("!! ", conditionMessage(e))); zuShow(); expect_true(TRUE) })

for (omic in c("lipidomics", "metabolomics", "transcriptomics", "proteomics")) local({ omic <- omic
  zuCase(paste("odd names", omic), omic, function(session, left, calls, seen) {
    da <- dirname(left$own); fig <- dirname(left$files[[2L]]); base <- basename(left$files[[1L]])
    more <- c(file.path(da, if (omic == "transcriptomics") c("de_results_100% {x} 'o\"n <b>&.csv", "de_results_%s %d.csv") else c("da_100% {x} 'o\"n <b>&_long_annot.xlsx", "~$da_open_long_annot.xlsx", "da_%s %d_long_annot.xlsx")),
      file.path(fig, if (omic == "transcriptomics") "volcano_plot_{cli::col_red('x')} & <i>.png" else if (omic == "proteomics") "{cli::col_red('x')} & <i>.png" else "{cli::col_red('x')} & <i>_heatmap.png"))
    if (omic == "proteomics") { h <- file.path(dirname(fig), "Heatmap"); dir.create(h, FALSE, TRUE); more <- c(more, file.path(fig, "same_heatmap.png"), file.path(h, "same_heatmap.png")) }
    if (omic %in% c("lipidomics")) { h <- file.path(dirname(fig), "NumSigDeMolecules"); dir.create(h, FALSE, TRUE) }
    for (f in more) writeLines(paste("content of", f), f); all <- c(left$files, more); h <- tools::md5sum(all)
    others <- function() { f <- list.files(dirname(dirname(left$source_dir)), recursive = TRUE, all.files = TRUE, full.names = TRUE); f <- f[!grepl("set_aside_before_copy|duckdb|[.]log$", f)]; tools::md5sum(setdiff(f, all)) }; before <- others()
    session$setInputs(copy_to_publication = 1L); zuNotes(seen); zuDialog(seen); listed <- copied <- NULL
    session$setInputs(set_aside_unmade = 1L); zuNotes(seen); zuTree(left)
    f <- uxAsideFolders(left$source_dir); inside <- setdiff(list.files(f, recursive = TRUE, all.files = TRUE), "moved_files.txt")
    zuSay("** moved all by content ", identical(sort(unname(h)), sort(unname(tools::md5sum(file.path(f, inside))))), "; left behind ", sum(file.exists(all)), " of ", length(all), "; list equals ", setequal(readLines(file.path(f, "moved_files.txt")), all), "; other files unchanged ", identical(before, others()[names(before)]), "; copies ", calls$copy)
    session$setInputs(set_aside_unmade = 2L); zuSay("   pressed again:"); zuNotes(seen); zuTree(left); zuSay("   copies ", calls$copy)
  })
  zuCase(paste("a move that fails at the last file, and one that cannot be put back", omic), omic, function(session, left, calls, seen) {
    real <- setAsideOmicsSessionFiles; n <- 0L; mode <- "fail"
    fake <- real; environment(fake) <- list2env(list(file.rename = function(from, to) { n <<- n + 1L; if (mode == "fail" && n == 2L) return(FALSE); if (mode == "stuck" && n >= 2L) return(FALSE); base::file.rename(from, to) }), parent = environment(real))
    testthat::local_mocked_bindings(setAsideOmicsSessionFiles = fake, .package = "MultiScholaR")
    h <- tools::md5sum(left$files)
    session$setInputs(copy_to_publication = 1L); seen$notes <- character(); session$setInputs(set_aside_unmade = 1L); zuNotes(seen); zuTree(left)
    zuSay("** all put back ", identical(h, tools::md5sum(left$files)), "; copies ", calls$copy, "; dialogs ", length(seen$modals))
    mode <- "stuck"; n <- 0L; session$setInputs(copy_to_publication = 2L); seen$notes <- character(); session$setInputs(set_aside_unmade = 2L); zuNotes(seen); zuTree(left); zuSay("   in place: ", paste(file.exists(left$files), collapse = " "), "; copies ", calls$copy)
    mode <- "ok"; session$setInputs(copy_to_publication = 3L); zuNotes(seen); zuDialog(seen); session$setInputs(set_aside_unmade = 3L); zuNotes(seen); zuTree(left); zuSay("   copies ", calls$copy)
  })
})
zuCase("a file deleted by hand while the dialog is open, then a failed move", "lipidomics", function(session, left, calls, seen) {
  session$setInputs(copy_to_publication = 1L); seen$notes <- character(); unlink(left$files[[1L]]); locked <- dirname(left$files[[2L]]); Sys.chmod(locked, "0555"); session$setInputs(set_aside_unmade = 1L); Sys.chmod(locked, "0755"); zuNotes(seen); zuTree(left); zuSay("   figure in place ", file.exists(left$files[[2L]])) })
zuCase("all files deleted by hand while the dialog is open", "lipidomics", function(session, left, calls, seen) { session$setInputs(copy_to_publication = 1L); seen$notes <- character(); unlink(left$files); session$setInputs(set_aside_unmade = 1L); zuNotes(seen); zuTree(left); zuSay("   copies ", calls$copy) })
zuCase("a file added while the dialog is open", "lipidomics", function(session, left, calls, seen) { session$setInputs(copy_to_publication = 1L); seen$notes <- character(); new <- file.path(dirname(left$files[[1L]]), "da_added_long_annot.xlsx"); writeLines("added", new); session$setInputs(set_aside_unmade = 1L); zuNotes(seen); zuTree(left); zuDialog(seen); zuSay("   added one in place ", file.exists(new), "; copies ", calls$copy); session$setInputs(set_aside_unmade = 2L); zuNotes(seen); zuTree(left); zuSay("   added one in place ", file.exists(new), "; copies ", calls$copy) })
zuCase("the scripts folder cannot be written", "lipidomics", function(session, left, calls, seen) { session$setInputs(copy_to_publication = 1L); seen$notes <- character(); Sys.chmod(left$source_dir, "0555"); session$setInputs(set_aside_unmade = 1L); Sys.chmod(left$source_dir, "0755"); zuNotes(seen); zuTree(left); zuSay("   in place: ", paste(file.exists(left$files), collapse = " "), "; copies ", calls$copy) })
zuCase("the list cannot be written", "lipidomics", function(session, left, calls, seen) { real <- setAsideWorkflowDaFiles; fake <- real; environment(fake) <- list2env(list(writeLines = function(...) stop("disk full")), parent = environment(real)); testthat::local_mocked_bindings(setAsideWorkflowDaFiles = fake, .package = "MultiScholaR"); session$setInputs(copy_to_publication = 1L); seen$notes <- character(); session$setInputs(set_aside_unmade = 1L); zuNotes(seen); zuTree(left); zuSay("   in place: ", paste(file.exists(left$files), collapse = " "), "; copies ", calls$copy) })
zuCase("the list half written on a full disk", "lipidomics", function(session, left, calls, seen) { real <- setAsideWorkflowDaFiles; fake <- real; environment(fake) <- list2env(list(writeLines = function(x, con) { base::writeLines(x[1L], con); stop("disk full") }), parent = environment(real)); testthat::local_mocked_bindings(setAsideWorkflowDaFiles = fake, .package = "MultiScholaR"); session$setInputs(copy_to_publication = 1L); seen$notes <- character(); session$setInputs(set_aside_unmade = 1L); zuNotes(seen); zuTree(left); zuSay("   in place: ", paste(file.exists(left$files), collapse = " "), "; copies ", calls$copy) })
zuCase("an analysis restart with the dialog open", "lipidomics", function(session, left, calls, seen) { session$setInputs(copy_to_publication = 1L); seen$notes <- character();  session$setInputs(set_aside_unmade = 1L); zuNotes(seen); zuTree(left) })
test_that("no dialog without a current analysis, every omic", {
  skip_if_not(workflowOwnerCapable())
  for (omic in c("proteomics", "transcriptomics", "metabolomics")) tryCatch({
    zuSay("\nZR no current analysis ", omic); root <- withr::local_tempdir(); seen <- k194Notes(); seen$modals <- character(); k212KeepGlobal()
    if (omic == "proteomics") { fx <- k212Prot(envir = environment()); workflow <- fx$workflow; dirs <- k212ProtDirs(fx, "s") } else if (omic == "transcriptomics") { pr <- module_ci_trx_project(module_ci_trx_corpus(), env = environment()); s2 <- new.env(); s2$notes <- character(); k194TrxRun(pr, omicNormReactiveState(), list(ruv_mode = "manual", ruv_k = 1L, ruv_percentage = 10), s2); workflow <- pr$workflow; dirs <- k212Dirs(file.path(root, "s"), omic) } else { workflow <- k207Normalised(file.path(root, "p"), "metab")$fx$workflow; dirs <- k212Dirs(file.path(root, "s"), omic) }
    left <- uxAsideLeftovers(omic, dirs[[omic]])
    testthat::local_mocked_bindings(showModal = function(ui, ...) seen$modals <- c(seen$modals, as.character(ui)), .package = "shiny"); testthat::local_mocked_bindings(workflowOmicsManagedActions = function(omic_type) NULL, .package = "MultiScholaR")
    kit172Quiet(utils::capture.output(shiny::testServer(mod_omic_summary_server, args = list(project_dirs = dirs, omic_type = omic, experiment_label = NULL, workflow_data = workflow, config = omicGuiConfig(omic)$summary), { session$setInputs(experiment_label = "aside", description = "d"); session$setInputs(copy_to_publication = 1L); session$setInputs(set_aside_unmade = 1L) })))
    zuNotes(seen); zuDialog(seen); zuSay("** files in place ", all(file.exists(left$files)), "; folders ", length(uxAsideFolders(dirs[[omic]]$source_dir)))
  }, error = function(e) zuSay("!! ", omic, ": ", conditionMessage(e)))
  zuShow(); expect_true(TRUE)
})
test_that("GitHub push", { skip_if_not_installed("git2r")
  zuSay("\nZR push"); f <- c("design_matrix.tab", "set_aside_before_copy_note.txt", "my set_aside_before_copy_x/keep.txt", "set_aside_before_copy_20261227_120000/da/da_x_long_annot.xlsx", "set_aside_before_copy_20261227_120000/publication_graphs/Heatmap/a.png", "set_aside_before_copy_20261227_120000/moved_files.txt", "set_aside_before_copy_20261227_120000_2/da/~$x.xlsx", "deep/set_aside_before_copy_20261227_120000/da/x.xlsx")
  zuSay("   sent: ", paste(uxPushSent(f), collapse = " | ")); zuShow(); expect_true(TRUE) })
